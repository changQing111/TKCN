"""Run: python3 -m unittest discover -s test -p 'test_shared_kmers_memory.py' -v"""
import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "src" / "shared_kmers_memory.py"
spec = importlib.util.spec_from_file_location("shared_kmers_memory", str(SCRIPT))
smod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(smod)


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class SharedKmersMemoryTests(unittest.TestCase):
    def test_kmers_detects_direct_and_inverted_within_copy_repeats(self):
        # k=5:
        # "ACGTA" appears twice on forward strand (tandem)
        # "GGCCA" appears once on forward and once as RC ("TGGCC") (inverted)
        # "TTTAA" appears once
        seq = "ACGTA" + "N" + "ACGTA" + "N" + "GGCCA" + "N" + rc("GGCCA") + "N" + "TTTAA"
        unique_set, repeated_set, skipped = smod.kmers(seq, 5)
        c_direct = min("ACGTA", rc("ACGTA"))
        c_inv = min("GGCCA", rc("GGCCA"))
        c_uniq = min("TTTAA", rc("TTTAA"))
        self.assertEqual(unique_set, {c_direct, c_inv, c_uniq})
        self.assertEqual(repeated_set, {c_direct, c_inv})
        self.assertEqual(unique_set - repeated_set, {c_uniq})
        self.assertGreater(skipped, 0)

    def test_cli_excludes_within_copy_duplicates_by_default_and_allows_opt_in(self):
        # Three copies sharing:
        # - k_ok ("AACGT"): occurs exactly once in all 3 copies
        # - k_rep_all ("CCGGT"): tandemly duplicated in all 3 copies
        # - k_rep_one ("TTAGC"): occurs once in copy1 & copy2, twice (via RC) in copy3
        k_ok = "AACGT"
        k_rep_all = "CCGGT"
        k_rep_one = "TTAGC"
        copies = {
            "copy1.fasta": k_ok + "N" + k_rep_all + "N" + k_rep_all + "N" + k_rep_one,
            "copy2.fasta": rc(k_ok) + "N" + k_rep_all + "N" + k_rep_all + "N" + k_rep_one,
            "copy3.fasta": k_ok + "N" + k_rep_all + "N" + k_rep_all + "N" + k_rep_one + "N" + rc(k_rep_one),
        }
        c_ok = min(k_ok, rc(k_ok))
        c_rep_all = min(k_rep_all, rc(k_rep_all))
        c_rep_one = min(k_rep_one, rc(k_rep_one))

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            in_dir = root / "in"
            in_dir.mkdir()
            for name, seq in copies.items():
                (in_dir / name).write_text(">{}\n{}\n".format(name, seq))

            # Default mode: strictly once per copy
            out_strict = root / "out_strict"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--input-dir",
                    str(in_dir),
                    "--target-id",
                    "T",
                    "-k",
                    "5",
                    "--out-dir",
                    str(out_strict),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            strict_tsv = (out_strict / "T_shared.k5.tsv").read_text().splitlines()
            self.assertEqual(strict_tsv, ["{}\t1".format(c_ok)])
            report = json.loads((out_strict / "report.json").read_text())
            self.assertTrue(report["within_copy_uniqueness_filter"])
            self.assertEqual(report["shared_kmers"], 1)
            self.assertEqual(report["presence_shared_kmers"], 3)
            self.assertEqual(report["within_copy_duplicates_excluded"], 2)
            with (out_strict / "per_copy.tsv").open() as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows), 3)
            self.assertEqual(int(rows[0]["within_copy_repeated_kmers"]), 1)
            self.assertEqual(int(rows[2]["within_copy_repeated_kmers"]), 2)

            # Opt-in legacy mode: --allow-within-copy-duplicates
            out_legacy = root / "out_legacy"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--input-dir",
                    str(in_dir),
                    "--target-id",
                    "T",
                    "-k",
                    "5",
                    "--allow-within-copy-duplicates",
                    "--out-dir",
                    str(out_legacy),
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            legacy_kmers = [l.split("\t")[0] for l in (out_legacy / "T_shared.k5.tsv").read_text().splitlines()]
            self.assertEqual(legacy_kmers, sorted([c_ok, c_rep_all, c_rep_one]))
            legacy_report = json.loads((out_legacy / "report.json").read_text())
            self.assertFalse(legacy_report["within_copy_uniqueness_filter"])
            self.assertEqual(legacy_report["within_copy_duplicates_excluded"], 0)


if __name__ == "__main__":
    unittest.main()
