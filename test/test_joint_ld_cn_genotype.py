"""Run: python3 -m unittest discover -s test -p 'test_joint_ld_cn_genotype.py' -v"""
import csv
import gzip
import importlib.util
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "src" / "joint_ld_cn_genotype.py"
spec = importlib.util.spec_from_file_location("joint_ld_cn_genotype", str(SCRIPT))
jmod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(jmod)


def simulate_1x_pl(true_gt, depth, rng, err=0.01):
    """Simulate realistic ~1x low-depth PL string (Phred-scaled GLs) for true_gt in {0,1,2}."""
    # Draw Poisson(depth) reads
    l_bound = math.exp(-depth)
    n_reads, p = 0, 1.0
    while p > l_bound:
        n_reads += 1
        p *= rng.random()
    n_reads -= 1
    if n_reads == 0:
        return "./.:0,0,0"

    n_alt = 0
    for _ in range(n_reads):
        if true_gt == 0:
            is_alt = rng.random() < err
        elif true_gt == 2:
            is_alt = rng.random() < (1.0 - err)
        else:
            is_alt = rng.random() < 0.5
        n_alt += int(is_alt)
    n_ref = n_reads - n_alt

    # Compute exact log10 genotype likelihoods for g in {0, 1, 2}
    gl = [
        n_ref * math.log10(1.0 - err) + n_alt * math.log10(err),
        n_reads * math.log10(0.5),
        n_ref * math.log10(err) + n_alt * math.log10(1.0 - err),
    ]
    m = max(gl)
    pls = [int(round(-10.0 * (g - m))) for g in gl]
    # Hard GT is unreliable at 1 read, so mark ./. when n_reads == 1 to prove PL works even without GT!
    gt = "./." if n_reads == 1 else ("0/0" if n_alt == 0 else ("1/1" if n_ref == 0 else "0/1"))
    return "{}:{},{},{}".format(gt, pls[0], pls[1], pls[2])


class JointLDCNTests(unittest.TestCase):
    def test_inbred_1x_pl_rescues_ambiguous_cn_and_protects_recurrent_cnv(self):
        rng = random.Random(20261207)
        # 5 founder haplotypes carrying CN = 0, 1, 2, 3, 4 across 80 flanking SNPs
        # (+/- 400 kb around target_pos = 10,000,000; exclude [9,990,000..10,040,000])
        target_pos = 10000000
        left_positions = [target_pos - 400000 + i * 9500 for i in range(40)]
        right_positions = [target_pos + 50000 + i * 9500 for i in range(40)]
        # Also inject 3 PSV SNPs strictly inside the excluded CNV span to verify exclusion!
        psv_positions = [10005000, 10015000, 10025000]
        all_positions = left_positions + psv_positions + right_positions

        founder_cns = [0, 1, 2, 3, 4]
        founder_haps = [[0] * len(all_positions) for _ in founder_cns]
        for si in range(len(all_positions)):
            while True:
                col = [rng.randint(0, 1) for _ in founder_cns]
                if 1 <= sum(col) <= len(founder_cns) - 1:
                    for fi, v in enumerate(col):
                        founder_haps[fi][si] = v
                    break

        # Build 25 reference inbred lines (5 per founder haplotype, with 1% SNP noise)
        ref_names = []
        ref_cn_map = {}
        ref_haps = {}
        for fi, cn in enumerate(founder_cns):
            for rep in range(5):
                sname = "Ref_C{}_{}".format(cn, rep + 1)
                ref_names.append(sname)
                ref_cn_map[sname] = cn
                ref_haps[sname] = [
                    (1 - a if rng.random() < 0.01 else a) for a in founder_haps[fi]
                ]

        # Target test samples:
        # 1) T_ambig_3: true CN=3, ambiguous 1x k-mer likelihood slightly favoring 2 (ll(2)=-10.0, ll(3)=-10.4)
        #    -> flanking ~1x PLs cleanly rescue it to copy 3!
        # 2) T_recomb_2: recombinant matching CN=4 on far left (>200kb away) but CN=2 near target (+/-150kb)
        #    -> distance-aware two-sided HMM picks CN=2, NOT CN=4!
        # 3) T_denovo_0: recurrent deletion (true CN=0) on a CN=3 flanking haplotype background,
        #    with strong k-mer evidence (ll(0)=-2.0, ll(3)=-30.0)
        #    -> k-mer likelihood overrides LD (via cnv_mut_rate floor) AND emits `ld_kmer_discordant`!
        tgt_names = ["T_ambig_3", "T_recomb_2", "T_denovo_0"]
        tgt_true_haps = {
            "T_ambig_3": list(founder_haps[3]),
            "T_recomb_2": [
                founder_haps[4][i] if p < target_pos - 200000 else founder_haps[2][i]
                for i, p in enumerate(all_positions)
            ],
            "T_denovo_0": list(founder_haps[3]),
        }

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            vcf_gz = root / "flanking.vcf.gz"
            with gzip.open(str(vcf_gz), "wt") as vf:
                vf.write("##fileformat=VCFv4.2\n")
                vf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ref_names + tgt_names) + "\n")
                for si, pos in enumerate(all_positions):
                    cells = []
                    for r in ref_names:
                        a = ref_haps[r][si]
                        cells.append("0/0:0,60,120" if a == 0 else "1/1:120,60,0")
                    for t in tgt_names:
                        if pos in psv_positions:
                            # Adversarial opposite genotype inside CNV span (must be excluded!)
                            cells.append("0/1:90,0,90")
                        else:
                            true_gt = 2 * tgt_true_haps[t][si]
                            cells.append(simulate_1x_pl(true_gt, depth=1.0, rng=rng))
                    vf.write("Chr7B\t{}\t.\tA\tG\t.\tPASS\t.\tGT:PL\t{}\n".format(pos, "\t".join(cells)))

            ref_cn_tsv = root / "ref_cn.tsv"
            with ref_cn_tsv.open("w", newline="") as fh:
                fh.write("sample\tcopy_call\tposterior_prob\n")
                for r in ref_names:
                    fh.write("{}\t{}\t0.999\n".format(r, ref_cn_map[r]))

            kmer_post_tsv = root / "kmer_post.tsv"
            kmer_specs = {
                "T_ambig_3": {0: -40.0, 1: -20.0, 2: -10.0, 3: -10.4, 4: -13.0},
                "T_recomb_2": {0: -40.0, 1: -14.0, 2: -10.2, 3: -10.0, 4: -10.1},
                "T_denovo_0": {0: -2.0, 1: -16.0, 2: -24.0, 3: -30.0, 4: -38.0},
            }
            with kmer_post_tsv.open("w", newline="") as fh:
                fh.write("sample\tcopy\tloglik\tposterior\n")
                for t, lls in kmer_specs.items():
                    for c, ll in lls.items():
                        fh.write("{}\t{}\t{}\t0.2\n".format(t, c, ll))

            out_tsv = root / "joint.tsv"
            post_tsv = root / "joint_post.tsv"
            loo_tsv = root / "loo.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--vcf",
                    str(vcf_gz),
                    "--ref-cn",
                    str(ref_cn_tsv),
                    "--min-ref-posterior",
                    "0.95",
                    "--kmer-posteriors",
                    str(kmer_post_tsv),
                    "--chrom",
                    "Chr7B",
                    "--target-pos",
                    str(target_pos),
                    "--flank-bp",
                    "450000",
                    "--exclude-start",
                    "9990000",
                    "--exclude-end",
                    "10040000",
                    "--out",
                    str(out_tsv),
                    "--posterior-out",
                    str(post_tsv),
                    "--loo-cv-out",
                    str(loo_tsv),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            with out_tsv.open() as fh:
                rows = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}

            # All 3 PSVs excluded -> exactly 80 flanking SNPs
            self.assertEqual(int(rows["T_ambig_3"]["flanking_snps_total"]), 80)

            # 1) Ambiguous 2 vs 3 rescued to 3 with HIGH posterior!
            self.assertEqual(int(rows["T_ambig_3"]["kmer_copy_call"]), 2)
            self.assertEqual(int(rows["T_ambig_3"]["ld_copy_call"]), 3)
            self.assertEqual(int(rows["T_ambig_3"]["joint_copy_call"]), 3)
            self.assertGreater(float(rows["T_ambig_3"]["joint_posterior_prob"]), 0.95)

            # 2) Recombinant picks local CN=2 instead of distant CN=4!
            self.assertEqual(int(rows["T_recomb_2"]["ld_copy_call"]), 2)
            self.assertEqual(int(rows["T_recomb_2"]["joint_copy_call"]), 2)
            self.assertGreater(float(rows["T_recomb_2"]["joint_posterior_prob"]), 0.90)

            # 3) Recurrent deletion overrides LD and emits ld_kmer_discordant!
            self.assertEqual(int(rows["T_denovo_0"]["ld_copy_call"]), 3)
            self.assertEqual(int(rows["T_denovo_0"]["joint_copy_call"]), 0)
            self.assertIn("ld_kmer_discordant", rows["T_denovo_0"]["qc_flags"])

            # 4) Reference LOO-CV accuracy should be 100% (25/25)
            with loo_tsv.open() as fh:
                loo_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(loo_rows), 25)
            self.assertEqual(sum(int(r["correct"]) for r in loo_rows), 25)

    def test_diploid_mode_heterozygous_f1_and_tsv_input(self):
        rng = random.Random(99)
        target_pos = 500000
        positions = [target_pos - 100000 + i * 5000 for i in range(15)] + [
            target_pos + 30000 + i * 5000 for i in range(15)
        ]
        # Two homozygous parents: P1 (CN=1) and P2 (CN=3), plus F1 hybrid (het -> haploid mean CN = 2)
        p1 = [0 if i % 2 == 0 else 1 for i in range(len(positions))]
        p2 = [1 - a for a in p1]

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            geno_tsv = root / "geno.tsv"
            with geno_tsv.open("w") as fh:
                fh.write("chrom\tpos\tP1a\tP1b\tP2a\tP2b\tF1_het\n")
                for pos, a1, a2 in zip(positions, p1, p2):
                    g1 = "0|0" if a1 == 0 else "1|1"
                    g2 = "0|0" if a2 == 0 else "1|1"
                    fh.write("Chr7B\t{}\t{}\t{}\t{}\t{}\t0/1\n".format(pos, g1, g1, g2, g2))

            ref_tsv = root / "ref.tsv"
            ref_tsv.write_text("sample\tcn\nP1a\t1\nP1b\t1\nP2a\t3\nP2b\t3\n")
            kmer_tsv = root / "kmer.tsv"
            kmer_tsv.write_text(
                "sample\tcopy\tloglik\tposterior\n"
                "F1_het\t1\t-10.2\t0.33\n"
                "F1_het\t2\t-10.3\t0.33\n"
                "F1_het\t3\t-10.2\t0.33\n"
            )
            out_tsv = root / "out.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--geno-tsv",
                    str(geno_tsv),
                    "--ref-cn",
                    str(ref_tsv),
                    "--kmer-posteriors",
                    str(kmer_tsv),
                    "--target-pos",
                    str(target_pos),
                    "--mode",
                    "diploid",
                    "--diploid-cn-scale",
                    "mean",
                    "--out",
                    str(out_tsv),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            with out_tsv.open() as fh:
                row = next(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(int(row["ld_copy_call"]), 2)
            self.assertEqual(int(row["joint_copy_call"]), 2)
            self.assertGreater(float(row["joint_posterior_prob"]), 0.90)


if __name__ == "__main__":
    unittest.main()
