"""Run: python3 -m unittest discover -s test -p 'test_extract_repeat_units.py' -v"""
import csv
import importlib.util
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "src" / "extract_repeat_units.py"
SHARED_SCRIPT = REPO_ROOT / "src" / "shared_kmers_memory.py"

spec = importlib.util.spec_from_file_location("extract_repeat_units", str(SCRIPT))
eru = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eru)


def rand_dna(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate_snps(seq, rate, rng):
    bases = "ACGT"
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in bases if b != out[i]])
    return "".join(out)


def write_fasta_with_fai(path, records, width=80, write_fai=True):
    """Write FASTA with LF line endings and optionally an exact `.fai` index."""
    fai_lines = []
    offset = 0
    with open(str(path), "wb") as fh:
        for name, seq in records:
            hdr = (">{}\n".format(name)).encode("ascii")
            fh.write(hdr)
            offset += len(hdr)
            seq_start = offset
            for i in range(0, len(seq), width):
                chunk = (seq[i : i + width] + "\n").encode("ascii")
                fh.write(chunk)
                offset += len(chunk)
            fai_lines.append(
                "{}\t{}\t{}\t{}\t{}\n".format(name, len(seq), seq_start, width, width + 1)
            )
    if write_fai:
        Path(str(path) + ".fai").write_text("".join(fai_lines))


class ExtractRepeatUnitsTests(unittest.TestCase):
    def test_multi_period_pangenome_reverse_strand_and_single_copy_projection(self):
        rng = random.Random(20261212)
        # Ancestral 10kb locus around a 500bp gene:
        #   anc_up_outer (2500bp) + core_up (1500bp) + gene (500bp) + core_dn (3000bp) + anc_dn_outer (2500bp)
        anc_up_outer = rand_dna(2500, rng)
        core_up = rand_dna(1500, rng)
        gene = rand_dna(500, rng)
        core_dn = rand_dna(3000, rng)
        anc_dn_outer = rand_dna(2500, rng)

        short_unit = core_up + gene + core_dn  # 5000 bp (up=1500, gene=500, dn=3000)
        long_unit = anc_up_outer + core_up + gene + core_dn + anc_dn_outer  # 10000 bp

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            # G_short: 3 seamless tandem copies of 5000 bp on + strand (with .fai)
            gs_left = rand_dna(4000, rng)
            gs_right = rand_dna(4000, rng)
            u1 = short_unit
            u2 = mutate_snps(short_unit, 0.002, rng)
            u3 = mutate_snps(short_unit, 0.002, rng)
            gs_seq = gs_left + u1 + u2 + u3 + gs_right
            gs_genes = [
                (4000 + i * 5000 + 1500 + 1, 4000 + i * 5000 + 1500 + 500)
                for i in range(3)
            ]

            # G_long: 2 tandem copies of 10000 bp on + strand, with a 120bp insertion inside core_up
            gl_left = rand_dna(3000, rng)
            gl_right = rand_dna(3000, rng)
            ins120 = rand_dna(120, rng)
            core_up_ins = core_up[:700] + ins120 + core_up[700:]  # 1620 bp
            gl_unit = anc_up_outer + core_up_ins + gene + core_dn + anc_dn_outer  # 10120 bp
            gl_seq = gl_left + gl_unit + mutate_snps(gl_unit, 0.002, rng) + gl_right
            gl_genes = [
                (3000 + i * len(gl_unit) + 2500 + 1620 + 1, 3000 + i * len(gl_unit) + 2500 + 1620 + 500)
                for i in range(2)
            ]

            # G_rev: 2 seamless tandem copies of 5000 bp inverted onto - strand (test auto strand detection)
            gr_left = rand_dna(3000, rng)
            gr_right = rand_dna(3000, rng)
            rev_array = eru.revcomp(short_unit + mutate_snps(short_unit, 0.002, rng))
            gr_seq = gr_left + rev_array + gr_right
            # In revcomp(U1 + U2): first in genomic coords is rc(U2), then rc(U1);
            # within rc(U): [0..2999]=rc(core_dn), [3000..3499]=rc(gene), [3500..4999]=rc(core_up)
            gr_genes = [
                (3000 + i * 5000 + 3000 + 1, 3000 + i * 5000 + 3000 + 500)
                for i in range(2)
            ]

            # G_single: single-copy accession carrying the conserved locus (without .fai to test fallback reader)
            g1_left = rand_dna(3000, rng)
            g1_right = rand_dna(3000, rng)
            g1_seq = g1_left + mutate_snps(short_unit, 0.003, rng) + g1_right
            g1_genes = [(3000 + 1500 + 1, 3000 + 1500 + 500)]

            write_fasta_with_fai(root / "G_short.fa", [("Chr7B", gs_seq)], write_fai=True)
            write_fasta_with_fai(root / "G_long.fa", [("Chr7B", gl_seq)], write_fai=True)
            write_fasta_with_fai(root / "G_rev.fa", [("Chr7B", gr_seq)], write_fai=True)
            write_fasta_with_fai(root / "G_single.fa", [("Chr7B", g1_seq)], write_fai=False)

            ref_tsv = root / "references.tsv"
            ref_tsv.write_text(
                "genome_id\tfasta\n"
                "G_short\tG_short.fa\n"
                "G_long\tG_long.fa\n"
                "G_rev\tG_rev.fa\n"
                "G_single\tG_single.fa\n"
            )

            reg_tsv = root / "gene_regions.tsv"
            reg_lines = ["target_id\tgenome_id\treference_name\tstart\tend\tcoordinate_system"]
            for gid, glist in (
                ("G_short", gs_genes),
                ("G_long", gl_genes),
                ("G_rev", gr_genes),
                ("G_single", g1_genes),
            ):
                for s1, e1 in glist:
                    reg_lines.append("T7B\t{}\tChr7B\t{}\t{}\t1-based-closed".format(gid, s1, e1))
            reg_tsv.write_text("\n".join(reg_lines) + "\n")

            out_dir = root / "units_out"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--references",
                    str(ref_tsv),
                    "--gene-regions",
                    str(reg_tsv),
                    "--anchor-genome",
                    "G_short",
                    "--max-flank",
                    "12000",
                    "--out-dir",
                    str(out_dir),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            summary = json.loads((out_dir / "summary.json").read_text())
            self.assertEqual(summary["discovery_mode"], "pangenome_auto")
            self.assertEqual(summary["genomes_count"], 4)
            self.assertEqual(summary["copies_count"], 8)
            self.assertEqual(summary["native_multicopy_clusters"], 3)
            # Conserved core should match G_short's 5000 bp (up=1500, gene=500, dn=3000) within a few bp
            self.assertAlmostEqual(summary["template_core_upstream_bp"], 1500, delta=10)
            self.assertAlmostEqual(summary["template_core_downstream_bp"], 3000, delta=10)
            self.assertAlmostEqual(summary["anchor_unit_length_bp"], 5000, delta=15)

            # Check native unit periods recovered accurately
            with (out_dir / "native_units.tsv").open() as fh:
                nat = {r["genome_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
            self.assertAlmostEqual(int(nat["G_short"]["native_unit_len_bp"]), 5000, delta=10)
            self.assertAlmostEqual(int(nat["G_long"]["native_unit_len_bp"]), 10120, delta=15)
            self.assertAlmostEqual(int(nat["G_rev"]["native_unit_len_bp"]), 5000, delta=10)

            # Check per-copy orientation, coordinates, non-overlap, and gene-body range
            with (out_dir / "repeat_units.tsv").open() as fh:
                units = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(units), 8)
            by_g = {}
            for u in units:
                by_g.setdefault(u["genome_id"], []).append(u)
                self.assertGreater(float(u["template_cov_frac"]), 0.98)
                self.assertTrue(Path(u["fasta"]).is_file())

            # G_rev copies must be auto-detected as '-' strand
            for u in by_g["G_rev"]:
                self.assertEqual(u["strand"], "-")
            for u in by_g["G_short"] + by_g["G_long"] + by_g["G_single"]:
                self.assertEqual(u["strand"], "+")

            # Verify no overlap within any genome
            for gid, grp in by_g.items():
                grp.sort(key=lambda r: int(r["unit_start"]))
                for i in range(len(grp) - 1):
                    self.assertLess(int(grp[i]["unit_end"]), int(grp[i + 1]["unit_start"]))

            # Verify recommended_gene_body_range slices the exact gene sequence from anchor_unit.fasta
            anchor_lines = (out_dir / "anchor_unit.fasta").read_text().splitlines()
            anchor_seq = "".join(l.strip() for l in anchor_lines if not l.startswith(">"))
            g_lo, g_hi = [int(x) for x in summary["recommended_gene_body_range"].split("-")]
            self.assertEqual(anchor_seq[g_lo - 1 : g_hi], gene)

            # Verify split_fasta integrates directly into shared_kmers_memory.py
            shared_dir = root / "shared_out"
            subprocess.run(
                [
                    sys.executable,
                    str(SHARED_SCRIPT),
                    "--input-dir",
                    str(out_dir / "split_fasta"),
                    "--target-id",
                    "T7B",
                    "-k",
                    "31",
                    "--out-dir",
                    str(shared_dir),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            shared_rep = json.loads((shared_dir / "report.json").read_text())
            self.assertGreater(shared_rep["shared_kmers"], 3000)

    def test_dispersed_copies_single_copy_fallback_and_fixed_flank(self):
        rng = random.Random(20261213)
        core_up = rand_dna(1000, rng)
        gene = rand_dna(400, rng)
        core_dn = rand_dna(1200, rng)
        unit = core_up + gene + core_dn  # 2600 bp

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            # Dispersed two copies on different chromosomes in one genome
            c1 = rand_dna(2000, rng) + unit + rand_dna(2000, rng)
            c2 = rand_dna(2000, rng) + mutate_snps(unit, 0.002, rng) + rand_dna(2000, rng)
            write_fasta_with_fai(root / "G_disp.fa", [("Chr1", c1), ("Chr2", c2)], write_fai=True)
            ref_tsv = root / "ref.tsv"
            ref_tsv.write_text("genome_id\tfasta\nG_disp\tG_disp.fa\n")

            # 1) Dispersed auto discovery
            reg_disp = root / "reg_disp.tsv"
            reg_disp.write_text(
                "target_id\tgenome_id\treference_name\tstart\tend\tcoordinate_system\n"
                "TD\tG_disp\tChr1\t3001\t3400\t1-based-closed\n"
                "TD\tG_disp\tChr2\t3001\t3400\t1-based-closed\n"
            )
            out_disp = root / "out_disp"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--references",
                    str(ref_tsv),
                    "--gene-regions",
                    str(reg_disp),
                    "--max-flank",
                    "3000",
                    "--out-dir",
                    str(out_disp),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            s_disp = json.loads((out_disp / "summary.json").read_text())
            self.assertEqual(s_disp["discovery_mode"], "pangenome_auto")
            self.assertAlmostEqual(s_disp["anchor_unit_length_bp"], 2600, delta=10)

            # 2) All-single-copy safe fallback -> gene body only (400 bp)
            reg_one = root / "reg_one.tsv"
            reg_one.write_text(
                "target_id\tgenome_id\treference_name\tstart\tend\tcoordinate_system\n"
                "T1\tG_disp\tChr1\t3001\t3400\t1-based-closed\n"
            )
            out_one = root / "out_one"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--references",
                    str(ref_tsv),
                    "--gene-regions",
                    str(reg_one),
                    "--out-dir",
                    str(out_one),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            s_one = json.loads((out_one / "summary.json").read_text())
            self.assertEqual(s_one["discovery_mode"], "gene_body_fallback_no_multicopy")
            self.assertEqual(s_one["anchor_unit_length_bp"], 400)
            self.assertEqual(s_one["recommended_gene_body_range"], "1-400")

            # 3) Fixed flank extraction
            out_fix = root / "out_fix"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--references",
                    str(ref_tsv),
                    "--gene-regions",
                    str(reg_one),
                    "--fixed-flank",
                    "500,800",
                    "--out-dir",
                    str(out_fix),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            s_fix = json.loads((out_fix / "summary.json").read_text())
            self.assertEqual(s_fix["discovery_mode"], "fixed_flank")
            self.assertEqual(s_fix["anchor_unit_length_bp"], 1700)
            self.assertEqual(s_fix["recommended_gene_body_range"], "501-900")


if __name__ == "__main__":
    unittest.main()
