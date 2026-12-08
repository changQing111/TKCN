"""Run: python3 -m unittest discover -s test -p 'test_call_flanking_snps_kmc.py' -v"""
import csv
import importlib.util
import os
from pathlib import Path
import random
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[1]
CALL_SCRIPT = REPO_ROOT / "src" / "call_flanking_snps_kmc.py"
JOINT_SCRIPT = REPO_ROOT / "src" / "joint_ld_cn_genotype.py"

spec = importlib.util.spec_from_file_location("call_flanking_snps_kmc", str(CALL_SCRIPT))
cf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cf)


def write_mock_query_mmap(path, db_counts_json_path):
    """Create a tiny executable script mimicking `query_mmap DB_PREFIX markers.fa`."""
    code = """#!{py}
import json, sys
db_prefix, fa_path = sys.argv[1], sys.argv[2]
with open({jpath!r}) as fh:
    all_dbs = json.load(fh)
counts = all_dbs.get(db_prefix, {{}})
rc_t = str.maketrans("ACGTacgt", "TGCAtgca")
def canon(s):
    s = s.upper()
    r = s.translate(rc_t)[::-1]
    return s if s <= r else r
print("kmer_id\\tsequence\\tstored_count\\tstored_min_count\\tcounter_bytes")
name = None
seq_parts = []
def emit(nm, sq):
    ck = canon(sq)
    c = int(counts.get(ck, 0))
    print("{{}}\\t{{}}\\t{{}}\\t1\\t2".format(nm, sq, c))
with open(fa_path) as fh:
    for line in fh:
        line = line.strip()
        if not line: continue
        if line.startswith(">"):
            if name is not None:
                emit(name, "".join(seq_parts))
            name = line[1:].split()[0]
            seq_parts = []
        else:
            seq_parts.append(line)
    if name is not None:
        emit(name, "".join(seq_parts))
""".format(py=sys.executable, jpath=str(db_counts_json_path))
    p = Path(path)
    p.write_text(code)
    p.chmod(p.stat().st_mode | stat.S_IEXEC)
    return p


class CallFlankingSnpsKmcTests(unittest.TestCase):
    def test_counts_to_vcf_field_low_high_and_masked(self):
        # Missing
        self.assertEqual(cf.counts_to_vcf_field(0, 0), "./.:0,0:0,0,0")
        # Low-depth (1x): GT stays ./., PL favors 0/0 cleanly
        f1 = cf.counts_to_vcf_field(1, 0, seq_error=0.015, min_gt_depth=3)
        gt, ad, pl = f1.split(":")
        self.assertEqual(gt, "./.")
        self.assertEqual(ad, "1,0")
        p0, p1, p2 = [int(x) for x in pl.split(",")]
        self.assertEqual(p0, 0)
        self.assertGreater(p1, 0)
        self.assertGreater(p2, p1)
        # Depth >= min_gt_depth emits MAP hard GT
        f2 = cf.counts_to_vcf_field(0, 4, seq_error=0.015, min_gt_depth=3)
        self.assertTrue(f2.startswith("1/1:0,4:"))
        # Repeat-outlier masked site returns neutral PL=0,0,0
        fm = cf.counts_to_vcf_field(500, 0, masked=True)
        self.assertEqual(fm, "./.:500,0:0,0,0")

    def test_end_to_end_alignment_free_pl_and_joint_ld_rescue(self):
        rng = random.Random(20261208)
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            # 1. Build 80 kb synthetic chromosome + .fai (60 bp/line)
            bases = [rng.choice("ACGT") for _ in range(80000)]
            # Keep GC well-behaved and avoid long homopolymers
            for i in range(4, len(bases)):
                if bases[i] == bases[i - 1] == bases[i - 2] == bases[i - 3]:
                    bases[i] = "A" if bases[i] != "A" else "C"
            seq = "".join(bases)
            fa_path = root / "ref.fa"
            with fa_path.open("w") as fh:
                fh.write(">chr7B\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i : i + 60] + "\n")
            fai_path = root / "ref.fa.fai"
            # offset = len(">chr7B\n") = 7
            fai_path.write_text("chr7B\t80000\t7\t60\t61\n")

            # Verify .fai slice matches streaming slice identically
            s_fai, st1 = cf.fetch_fasta_slice(fa_path, "chr7B", 1001, 1050)
            self.assertEqual(st1, 1001)
            self.assertEqual(s_fai, seq[1000:1050])

            # 2. Construct flanking SNPs around target_pos=40000, CNV span [38000, 42000]:
            #    - 12 left clean SNPs (10000..32000, step 2000)
            #    - 12 right clean SNPs (48000..70000, step 2000)
            #    - 2 CNV-interior PSVs (39000, 40500) -> MUST be excluded
            #    - 1 SNP with a neighbor 8 bp away (20008 next to 20000) -> 20000 MUST be excluded
            #    - 1 repetitive TE SNP at 12000 (given 20x depth in ref KMC!) -> MUST be excluded by ref KMC QC
            left_pos = [10000 + i * 2000 for i in range(12)]
            right_pos = [48000 + i * 2000 for i in range(12)]
            psv_pos = [39000, 40500]
            neighbor_pos = [20008]
            repeat_pos = 12000
            all_pos = sorted(left_pos + right_pos + psv_pos + neighbor_pos)

            # 6 inbred reference lines: R0,R1,R2 (CN=1 -> allele 0), R3,R4,R5 (CN=3 -> allele 1)
            ref_samples = ["R0", "R1", "R2", "R3", "R4", "R5"]
            ref_cns = {"R0": 1, "R1": 1, "R2": 1, "R3": 3, "R4": 3, "R5": 3}

            def alt_for(b):
                return {"A": "G", "G": "A", "C": "T", "T": "C"}[b]

            ref_vcf = root / "ref.vcf"
            site_info = {}
            with ref_vcf.open("w") as vh:
                vh.write("##fileformat=VCFv4.2\n")
                vh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
                vh.write(
                    "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + ref_samples)
                    + "\n"
                )
                for idx, pos in enumerate(all_pos):
                    r_b = seq[pos - 1]
                    a_b = alt_for(r_b)
                    # Alternate polarization across SNPs
                    if idx % 2 == 0:
                        gts = ["0/0", "0/0", "0/0", "1/1", "1/1", "1/1"]
                    else:
                        gts = ["1/1", "1/1", "1/1", "0/0", "0/0", "0/0"]
                    site_info[pos] = (r_b, a_b, gts)
                    vh.write(
                        "\t".join(["chr7B", str(pos), "s{}".format(pos), r_b, a_b, "100", "PASS", ".", "GT"] + gts)
                        + "\n"
                    )

            # 3. Simulate KMC counts for:
            #    - 6 reference 5x KMC DBs (for empirical single-copy QC)
            #    - 1 target ~1x KMC DB ("T_cn3_1x") carrying the CN=3 haplotype (identical to R3..R5)
            #      with ~55% of sites observed at depth 1..2 (0 on the remaining ~45%)
            db_dir = root / "kmc_dbs"
            db_dir.mkdir()
            db_counts = {}

            def register_db(name):
                pref = str(db_dir / name)
                Path(pref + ".kmc_pre").write_bytes(b"mock")
                Path(pref + ".kmc_suf").write_bytes(b"mock")
                db_counts[pref] = {}
                return pref

            ref_db_list = root / "ref_dbs.tsv"
            with ref_db_list.open("w") as fl:
                for si, rs in enumerate(ref_samples):
                    pref = register_db(rs + ".5x")
                    fl.write("{}\t{}\n".format(rs, pref))
                    for pos, (r_b, a_b, gts) in site_info.items():
                        k_ref = seq[pos - 16 : pos + 15]
                        k_alt = k_ref[:15] + a_b + k_ref[16:]
                        ck_r = cf.canonical_kmer(k_ref)
                        ck_a = cf.canonical_kmer(k_alt)
                        if pos == repeat_pos:
                            # Repetitive TE: 25x count & paralogous het leakage!
                            db_counts[pref][ck_r] = 20
                            db_counts[pref][ck_a] = 15
                        elif gts[si] == "0/0":
                            db_counts[pref][ck_r] = 5
                            db_counts[pref][ck_a] = 0
                        else:
                            db_counts[pref][ck_r] = 0
                            db_counts[pref][ck_a] = 5

            tgt_pref = register_db("T_cn3_1x")
            for pos, (r_b, a_b, gts) in site_info.items():
                k_ref = seq[pos - 16 : pos + 15]
                k_alt = k_ref[:15] + a_b + k_ref[16:]
                ck_r = cf.canonical_kmer(k_ref)
                ck_a = cf.canonical_kmer(k_alt)
                true_g = gts[3]  # CN=3 founder haplotype
                # ~60% observed at 1x (depth 1 or 2), 40% missing (0)
                if rng.random() < 0.65:
                    dp = 1 if rng.random() < 0.7 else 2
                    if true_g == "0/0":
                        db_counts[tgt_pref][ck_r] = dp
                    else:
                        db_counts[tgt_pref][ck_a] = dp

            import json
            counts_json = root / "mock_counts.json"
            counts_json.write_text(json.dumps(db_counts))
            mock_qm = write_mock_query_mmap(root / "mock_query_mmap.py", counts_json)

            # 4. Run call_flanking_snps_kmc.py (Mode A: VCF+FASTA + empirical ref KMC QC + panel save)
            comb_vcf = root / "combined.vcf"
            panel_pref = root / "saved_panel"
            sum_tsv = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(CALL_SCRIPT),
                    "--ref-vcf",
                    str(ref_vcf),
                    "--ref-fasta",
                    str(fa_path),
                    "--chrom",
                    "chr7B",
                    "--target-pos",
                    "40000",
                    "--flank-bp",
                    "35000",
                    "--exclude-start",
                    "38000",
                    "--exclude-end",
                    "42000",
                    "--ref-db-list",
                    str(ref_db_list),
                    "--target-db",
                    tgt_pref,
                    "--target-sample",
                    "T_cn3_1x",
                    "--query-mmap",
                    str(mock_qm),
                    "--snp-panel-out",
                    str(panel_pref),
                    "--summary-out",
                    str(sum_tsv),
                    "-o",
                    str(comb_vcf),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            # Inspect kept SNPs: 24 clean - 1 neighbor (20000) - 1 repeat (12000) = 22 SNPs!
            kept_positions = []
            tgt_gts = []
            with comb_vcf.open() as vh:
                for line in vh:
                    if line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    kept_positions.append(int(parts[1]))
                    tgt_gts.append(parts[-1])
            self.assertEqual(len(kept_positions), 22)
            self.assertNotIn(20000, kept_positions)  # neighbor within 8 bp excluded
            self.assertNotIn(12000, kept_positions)  # repetitive TE excluded by ref KMC QC
            self.assertNotIn(39000, kept_positions)  # CNV-interior PSV excluded
            self.assertNotIn(40500, kept_positions)  # CNV-interior PSV excluded
            # Confirm all 1-2x target sites carry GT=./. while having non-zero PLs
            self.assertTrue(all(cell.startswith("./.:") for cell in tgt_gts))
            self.assertTrue(any(not cell.endswith(":0,0,0") for cell in tgt_gts))

            # 5. Feed combined VCF directly into joint_ld_cn_genotype.py to rescue an ambiguous 2 vs 3 k-mer call!
            ref_cn_tsv = root / "ref_cn.tsv"
            with ref_cn_tsv.open("w") as fh:
                fh.write("sample\tcopy_call\n")
                for rs, cn in ref_cns.items():
                    fh.write("{}\t{}\n".format(rs, cn))
            kmer_post = root / "kmer_post.tsv"
            with kmer_post.open("w") as fh:
                fh.write("sample\tcopy\tloglik\tposterior\n")
                # Slightly favors CN=2 over CN=3 on k-mer alone (e.g. 1x noise)
                lls = {0: -30.0, 1: -12.0, 2: -1.0, 3: -1.25, 4: -4.5, 5: -10.0}
                for c, ll in lls.items():
                    fh.write("T_cn3_1x\t{}\t{}\t0.0\n".format(c, ll))

            joint_out = root / "joint.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(JOINT_SCRIPT),
                    "--vcf",
                    str(comb_vcf),
                    "--ref-cn",
                    str(ref_cn_tsv),
                    "--kmer-posteriors",
                    str(kmer_post),
                    "--chrom",
                    "chr7B",
                    "--target-pos",
                    "40000",
                    "--flank-bp",
                    "35000",
                    "--exclude-start",
                    "38000",
                    "--exclude-end",
                    "42000",
                    "-o",
                    str(joint_out),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            with joint_out.open() as fh:
                jrow = list(csv.DictReader(fh, delimiter="\t"))[0]
            self.assertEqual(int(jrow["kmer_copy_call"]), 2)
            self.assertEqual(int(jrow["ld_copy_call"]), 3)
            self.assertEqual(int(jrow["joint_copy_call"]), 3)
            self.assertEqual(jrow["joint_confidence"], "HIGH")
            self.assertGreater(float(jrow["joint_posterior_prob"]), 0.95)

            # 6. Test Mode B (reusable pre-built --snp-panel) reproduces exact same VCF!
            comb_vcf_b = root / "combined_from_panel.vcf"
            subprocess.run(
                [
                    sys.executable,
                    str(CALL_SCRIPT),
                    "--snp-panel",
                    str(panel_pref) + ".tsv",
                    "--target-db",
                    tgt_pref,
                    "--target-sample",
                    "T_cn3_1x",
                    "--query-mmap",
                    str(mock_qm),
                    "-o",
                    str(comb_vcf_b),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertEqual(comb_vcf.read_text(), comb_vcf_b.read_text())

            # 7. Optional Bowtie single-copy QC test (runs whenever bowtie + bowtie-build are available)
            bt = os.environ.get("BOWTIE_BIN", shutil.which("bowtie") or "")
            btb = os.environ.get("BOWTIE_BUILD_BIN", shutil.which("bowtie-build") or "")
            if bt and btb and os.path.isfile(bt) and os.path.isfile(btb):
                idx_pref = str(root / "chr7b_idx")
                subprocess.run(
                    [btb, "-q", str(fa_path), idx_pref],
                    check=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                )
                _, cands = cf.load_snp_panel(str(panel_pref) + ".tsv")
                kept_bt = cf.filter_snps_bowtie(cands, idx_pref, bowtie_bin=bt, threads=2)
                self.assertEqual(len(kept_bt), len(cands))


if __name__ == "__main__":
    unittest.main()
