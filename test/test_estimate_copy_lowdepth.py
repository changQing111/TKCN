"""Run: python3 -m unittest discover -s test -p 'test_estimate_copy_lowdepth.py' -v"""
import csv
import importlib.util
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "src" / "estimate_copy_lowdepth.py"
spec = importlib.util.spec_from_file_location("estimate_copy_lowdepth", str(SCRIPT))
ld = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ld)


def sample_poisson(lam, rng):
    if lam <= 0:
        return 0
    # Knuth algorithm for small lambda, normal approx for large lambda
    if lam < 30.0:
        l_bound = math.exp(-lam)
        k = 0
        p = 1.0
        while p > l_bound:
            k += 1
            p *= rng.random()
        return k - 1
    return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))


def make_kmer_with_gc(n_gc, idx, k=31):
    # Deterministic 31-mer with exact n_gc G/C bases
    bases_gc = "GC"
    bases_at = "AT"
    chars = []
    x = idx * 2654435761 + n_gc * 97
    for i in range(k):
        x = (1103515245 * x + 12345) & 0x7FFFFFFF
        if i < n_gc:
            chars.append(bases_gc[(x >> 16) & 1])
        else:
            chars.append(bases_at[(x >> 16) & 1])
    # Shuffle deterministically
    rng = random.Random(idx * 31 + n_gc)
    rng.shuffle(chars)
    return "".join(chars)


class LowDepthCopyTests(unittest.TestCase):
    def test_zero_copy_tolerates_stray_errors_and_gc_correction_fixes_bias(self):
        rng = random.Random(2026)
        # Simulate 1x depth with strong GC bias:
        #   AT-rich (GC 35%) -> depth 0.55x
        #   Mid     (GC 50%) -> depth 0.80x
        #   GC-rich (GC 65%) -> depth 1.20x
        # Target panel is 12kb long, GC-rich (~65%, depth 1.20x per copy, 24 blocks of 500bp).
        # Without GC correction, a 2-copy sample looks like 2.40 / 0.85 = 2.82 (~3 copies)!
        # With GC correction, it cleanly recovers ~2.00 -> copy_call = 2!
        gc_depth_map = {11: 0.55, 16: 0.80, 20: 1.20}  # 35.5%, 51.6%, 64.5%

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            anc_dir = root / "anchors"
            tgt_dir = root / "targets"
            anc_dir.mkdir()
            tgt_dir.mkdir()

            # Build 3000 anchors across 3 GC bins (1000 each)
            anchor_kmers = []
            seen = set()
            idx = 0
            for n_gc in (11, 16, 20):
                cnt = 0
                while cnt < 1000:
                    idx += 1
                    k = make_kmer_with_gc(n_gc, idx)
                    if k not in seen:
                        seen.add(k)
                        anchor_kmers.append((k, n_gc))
                        cnt += 1

            # Build 2400 target k-mers across 24 blocks of 500 bp (100 k-mers per block, GC=64.5%)
            panel_tsv = root / "target.panel.tsv"
            target_kmers = []
            with panel_tsv.open("w", newline="") as pf:
                pf.write("kmer\tcount\tgc_percent\tmax_homopolymer\tentropy\tanchor_id\tanchor_start\tanchor_end\tstrand\n")
                for b in range(24):
                    for j in range(100):
                        pos1 = b * 500 + j * 4 + 1
                        while True:
                            idx += 1
                            k = make_kmer_with_gc(20, idx)
                            if k not in seen:
                                seen.add(k)
                                break
                        target_kmers.append((k, b, pos1))
                        pf.write(
                            "{}\t1\t{:.2f}\t3\t1.9\tunit\t{}\t{}\t+\n".format(
                                k, 100.0 * 20 / 31.0, pos1, pos1 + 30
                            )
                        )

            # Simulate samples with true copies 0, 1, 2, 3 using block-level fragments
            # (simulating real read-overlap correlation: ~1 fragment covers 300 bp inside a 500 bp block)
            truth = {"S_c0": 0, "S_c1": 1, "S_c2": 2, "S_c3": 3}
            for sample, true_c in truth.items():
                with (anc_dir / "{}.realcount.tsv".format(sample)).open("w") as af:
                    for k, n_gc in anchor_kmers:
                        c_val = sample_poisson(gc_depth_map[n_gc], rng)
                        af.write("{}\t{}\n".format(k, c_val))

                # Simulate correlated PE150 fragments along the 12kb target
                target_counts = [0] * len(target_kmers)
                # Expected fragments per copy across 12,000 bp at depth 1.20x (fragment=300bp): 48 fragments/copy
                if true_c == 0:
                    # Inject 3 stray single-kmer sequencing errors (would break old -1e300 model!)
                    target_counts[10] = 1
                    target_counts[500] = 1
                    target_counts[1200] = 1
                else:
                    n_frags = sample_poisson(true_c * 1.20 * (12000.0 / 300.0), rng)
                    for _ in range(n_frags):
                        f_start = rng.randint(0, 12000 - 300)
                        f_end = f_start + 300
                        for ti, (_, _, pos1) in enumerate(target_kmers):
                            if f_start <= pos1 <= f_end:
                                target_counts[ti] += 1

                with (tgt_dir / "{}.realcount.tsv".format(sample)).open("w") as tf:
                    for (k, _, _), cnt in zip(target_kmers, target_counts):
                        tf.write("{}\t{}\n".format(k, cnt))

            out_tsv = root / "calls.tsv"
            post_tsv = root / "post.tsv"
            gc_tsv = root / "gc.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--anchor-counts",
                    str(anc_dir),
                    "--target-counts",
                    str(tgt_dir),
                    "--target-panel",
                    str(panel_tsv),
                    "--out",
                    str(out_tsv),
                    "--posterior-out",
                    str(post_tsv),
                    "--gc-profile-out",
                    str(gc_tsv),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            with out_tsv.open() as fh:
                rows = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
            for sample, true_c in truth.items():
                self.assertEqual(int(rows[sample]["copy_call"]), true_c, msg=str(rows[sample]))
                self.assertGreater(float(rows[sample]["posterior_prob"]), 0.90)
            # Confirm GC correction fixed the raw upward bias on S_c2
            self.assertGreater(float(rows["S_c2"]["copy_estimate_raw"]), 2.4)
            self.assertLess(abs(float(rows["S_c2"]["copy_estimate_gc"]) - 2.0), 0.35)
            self.assertTrue(post_tsv.is_file() and gc_tsv.is_file())

    def test_ci2_detection_flag(self):
        # All counts 0 or >=2 (no singletons) -> ci2_suspect flag raised
        recs = [(make_kmer_with_gc(15, i), 0 if i % 2 == 0 else 2) for i in range(1, 201)]
        model = ld.fit_anchor_model(recs, bin_width=5.0, shrinkage_n0=50.0)
        self.assertTrue(model["ci2_suspect"])
        # Compound-Poisson decomposition must not run on truncated -ci2 histograms
        self.assertAlmostEqual(model["phi_overlap_est"], 1.0, places=6)

    def test_compound_poisson_vs_pure_nb_decomposition(self):
        rng = random.Random(20261208)

        def sample_nb(mu, alpha):
            if alpha <= 1e-8:
                return sample_poisson(mu, rng)
            r = 1.0 / alpha
            return sample_poisson(rng.gammavariate(r, mu / r), rng)

        # Case A: Short-insert PE R1-R2 overlap (p2=0.25 -> true phi=1.40, true alpha_nb=0.02) at ~0.85x
        p2_true = 0.25
        lam_frag = 0.85 / (1.0 + p2_true)
        recs_cp = []
        for i in range(1, 15001):
            n_frags = sample_nb(lam_frag, 0.02)
            cnt = sum(2 if rng.random() < p2_true else 1 for _ in range(n_frags))
            recs_cp.append((make_kmer_with_gc(15, i), cnt))
        m_cp = ld.fit_anchor_model(recs_cp, bin_width=5.0, shrinkage_n0=50.0)
        self.assertGreater(m_cp["alpha_resid"], 0.35)
        self.assertGreater(m_cp["phi_overlap_est"], 1.28)
        self.assertLess(m_cp["phi_overlap_est"], 1.52)
        self.assertLess(m_cp["alpha_nb"], 0.08)

        # Opt-out reverts to pure NB (phi = 1.0)
        m_no_cp = ld.fit_anchor_model(
            recs_cp, bin_width=5.0, shrinkage_n0=50.0, decompose_compound_poisson=False
        )
        self.assertAlmostEqual(m_no_cp["phi_overlap_est"], 1.0, places=6)
        self.assertAlmostEqual(m_no_cp["alpha_nb"], m_no_cp["alpha_resid"], places=6)

        # Case B: Pure NB without R1-R2 overlap (p2=0, true alpha_nb=0.25) at ~2.0x
        recs_nb = [
            (make_kmer_with_gc(15, 20000 + i), sample_nb(2.0, 0.25))
            for i in range(1, 15001)
        ]
        m_nb = ld.fit_anchor_model(recs_nb, bin_width=5.0, shrinkage_n0=50.0)
        self.assertLess(m_nb["phi_overlap_est"], 1.08)
        self.assertGreater(m_nb["alpha_nb"], 0.18)
        self.assertLess(m_nb["alpha_nb"], 0.32)

    def test_aneuploid_chrom_exclusion_and_cli(self):
        rng = random.Random(20261209)
        chroms = ["Chr{}{}".format(g, sub) for g in range(1, 8) for sub in ("A", "B", "D")]
        # Make Chr4A & Chr6A monosomic (0.5x) while the other 19 chromosomes are euploid (1.0x)
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            anc_tsv = root / "anchors.tsv"
            anc_cnt = root / "S_aneu.anchor.realcount.tsv"
            tgt_cnt = root / "S_aneu.target.realcount.tsv"
            tgt_tsv = root / "target.panel.tsv"

            seen = set()
            idx = 0
            with anc_tsv.open("w") as amf, anc_cnt.open("w") as acf:
                amf.write("kmer_id\tkmer\tchrom\tpos_1based\tgc_percent\tgc_bin\n")
                for ch in chroms:
                    depth = 0.50 if ch in ("Chr4A", "Chr6A") else 1.00
                    for j in range(200):
                        while True:
                            idx += 1
                            k = make_kmer_with_gc(15, idx)
                            if k not in seen:
                                seen.add(k)
                                break
                        amf.write("a_{}\t{}\t{}\t{}\t48.39\t45-50\n".format(idx, k, ch, (j + 1) * 100000))
                        acf.write("{}\t{}\n".format(k, sample_poisson(depth, rng)))

            # 20 blocks of 500bp for true CN=2 target
            with tgt_tsv.open("w") as tmf, tgt_cnt.open("w") as tcf:
                tmf.write("kmer\tcount\tgc_percent\tmax_homopolymer\tentropy\tanchor_id\tanchor_start\tanchor_end\tstrand\n")
                for b in range(20):
                    blk_c = sample_poisson(2.0 * (400.0 / 300.0), rng)
                    for j in range(40):
                        idx += 1
                        k = make_kmer_with_gc(15, idx)
                        pos1 = b * 500 + j * 10 + 1
                        tmf.write("{}\t1\t48.39\t3\t1.9\tu\t{}\t{}\t+\n".format(k, pos1, pos1 + 30))
                        tcf.write("{}\t{}\n".format(k, blk_c))

            # Rename so sample_from_path matches cleanly ("S_aneu")
            anc_dir = root / "anc"
            tgt_dir = root / "tgt"
            anc_dir.mkdir()
            tgt_dir.mkdir()
            anc_cnt.rename(anc_dir / "S_aneu.realcount.tsv")
            tgt_cnt.rename(tgt_dir / "S_aneu.realcount.tsv")

            out_tsv = root / "out.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--anchor-counts",
                    str(anc_dir),
                    "--target-counts",
                    str(tgt_dir),
                    "--target-panel",
                    str(tgt_tsv),
                    "--anchor-panel",
                    str(anc_tsv),
                    "-o",
                    str(out_tsv),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            with out_tsv.open() as fh:
                row = list(csv.DictReader(fh, delimiter="\t"))[0]
            self.assertEqual(int(row["anchor_kmers"]), 4200)
            self.assertEqual(int(row["anchor_kmers_used"]), 3800)
            self.assertIn("aneuploid_chroms=", row["qc_flags"])
            self.assertIn("Chr4A:", row["qc_flags"])
            self.assertIn("Chr6A:", row["qc_flags"])
            # Euploid global depth restored near 1.00 (unfiltered would be ~0.95)
            self.assertGreater(float(row["global_single_copy_depth"]), 0.97)
            self.assertLess(float(row["global_single_copy_depth"]), 1.03)
            self.assertLess(float(row["alpha_anchor_nb"]), 0.05)


if __name__ == "__main__":
    unittest.main()
