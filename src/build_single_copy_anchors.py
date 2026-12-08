#!/usr/bin/env python3
"""Build a genome-wide, spatially spaced, GC-balanced single-copy anchor panel.

Samples clean canonical k-mers evenly across chromosomes of a primary reference
genome, verifies strict single-copy uniqueness (`bowtie -f -v 0 -m 1`) across
every reference genome in a pan-genome manifest (plus optional `-v 1 -m 1`
1-mismatch uniqueness on the primary reference), and outputs a FASTA + TSV
anchor panel suitable for GC-corrected ~1x low-depth copy-number estimation.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def canonical_kmer(seq):
    rc = seq.translate(COMPLEMENT)[::-1]
    return seq if seq <= rc else rc


def gc_percent(seq):
    gc = seq.count("G") + seq.count("C")
    return 100.0 * gc / len(seq)


def gc_bin_label(gc_pct, bin_width):
    low = int(math.floor(gc_pct / bin_width) * bin_width)
    high = low + int(bin_width)
    return "{}-{}".format(low, high)


def max_homopolymer(seq):
    best = 1
    run = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            run += 1
            if run > best:
                best = run
        else:
            run = 1
    return best


def shannon_entropy(seq):
    n = float(len(seq))
    ent = 0.0
    for base in "ACGT":
        c = seq.count(base)
        if c:
            p = c / n
            ent -= p * math.log(p, 2)
    return ent


def has_simple_repeat(seq, max_period=3, min_repeats=4):
    n = len(seq)
    for period in range(1, max_period + 1):
        span = period * min_repeats
        if span > n:
            continue
        for i in range(n - span + 1):
            unit = seq[i : i + period]
            if seq[i : i + span] == unit * min_repeats:
                return True
    return False


def passes_qc(seq, min_gc, max_gc, max_homo, min_ent):
    if set(seq) - set("ACGT"):
        return False
    gc = gc_percent(seq)
    if gc < min_gc or gc > max_gc:
        return False
    if max_homopolymer(seq) > max_homo:
        return False
    if shannon_entropy(seq) < min_ent:
        return False
    if has_simple_repeat(seq, max_period=3, min_repeats=4):
        return False
    return True


def iter_fasta(path, min_contig_len=0):
    """Stream FASTA sequences quickly; uses .fai binary slice reads when available."""
    path = Path(path)
    fai = Path(str(path) + ".fai")
    if fai.is_file():
        entries = []
        with fai.open() as fh:
            for line in fh:
                p = line.strip().split("\t")
                if len(p) >= 5:
                    name = p[0]
                    length = int(p[1])
                    if length < min_contig_len:
                        continue
                    offset = int(p[2])
                    line_bases = int(p[3])
                    line_width = int(p[4])
                    entries.append((name, length, offset, line_bases, line_width))
        with path.open("rb") as bfh:
            for name, length, offset, line_bases, line_width in entries:
                end_line = (length - 1) // line_bases
                end_col = (length - 1) % line_bases
                nbytes = end_line * line_width + end_col + 1
                bfh.seek(offset)
                raw = bfh.read(nbytes)
                seq = raw.replace(b"\n", b"").replace(b"\r", b"").upper().decode("ascii")
                yield name, seq
        return

    name = None
    chunks = []
    with path.open("rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    seq_b = b"".join(chunks)
                    if len(seq_b) >= min_contig_len:
                        yield name, seq_b.upper().decode("ascii")
                name = line[1:].split()[0].decode("ascii")
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seq_b = b"".join(chunks)
        if len(seq_b) >= min_contig_len:
            yield name, seq_b.upper().decode("ascii")


def read_references(path):
    path = Path(path).resolve()
    refs = []
    with path.open() as handle:
        reader = csv.DictReader(
            (s for s in handle if s.strip() and not s.startswith("#")), delimiter="\t"
        )
        req = {"genome_id", "fasta", "index_prefix"}
        if not req.issubset(set(reader.fieldnames or [])):
            raise ValueError("References TSV must have columns: genome_id, fasta, index_prefix")
        for row in reader:
            gid = row["genome_id"].strip()
            fasta = Path(row["fasta"].strip())
            if not fasta.is_absolute():
                fasta = (path.parent / fasta).resolve()
            idx = Path(row["index_prefix"].strip())
            if not idx.is_absolute():
                idx = (path.parent / idx).resolve()
            refs.append({"genome_id": gid, "fasta": fasta, "index_prefix": idx})
    if not refs:
        raise ValueError("No references in {}".format(path))
    return refs


def index_exists(prefix):
    return any(
        all(
            Path(str(prefix) + suf + ext).is_file()
            for suf in (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")
        )
        for ext in (".ebwt", ".ebwtl")
    )


def sample_candidates(
    primary_fasta,
    k,
    step,
    window_scan,
    min_contig_len,
    min_gc,
    max_gc,
    max_homo,
    min_ent,
    gc_bin_width,
):
    """Sample QC-passing canonical k-mers evenly across assembled chromosomes.

    In each window of width `step`, probes up to `window_scan` bp and picks the
    QC-passing candidate whose GC bin is least populated so far, improving tail
    GC representation without losing spatial uniformity.
    """
    candidates = []
    seen_canonical = set()
    bin_counts = Counter()
    chrom_counts = Counter()

    for chrom, seq in iter_fasta(primary_fasta, min_contig_len=min_contig_len):
        clen = len(seq)
        if clen < min_contig_len:
            continue
        pos = step // 2
        while pos + k <= clen:
            scan_end = min(clen - k + 1, pos + window_scan)
            best = None
            best_bin_count = None
            # Stride by k across the local window; stop early if we hit an under-represented bin
            probes = 0
            p = pos
            while p < scan_end and probes < 16:
                word = seq[p : p + k]
                if passes_qc(word, min_gc, max_gc, max_homo, min_ent):
                    can = canonical_kmer(word)
                    if can not in seen_canonical:
                        gc = gc_percent(can)
                        gbin = gc_bin_label(gc, gc_bin_width)
                        bc = bin_counts[gbin]
                        if best is None or bc < best_bin_count:
                            best = (can, chrom, p + 1, gc, gbin)
                            best_bin_count = bc
                        probes += 1
                p += k
            if best is not None:
                can, c_name, pos1, gc, gbin = best
                seen_canonical.add(can)
                bin_counts[gbin] += 1
                chrom_counts[c_name] += 1
                kid = "anc_{:07d}".format(len(candidates) + 1)
                candidates.append(
                    {
                        "kmer_id": kid,
                        "kmer": can,
                        "chrom": c_name,
                        "pos_1based": pos1,
                        "gc_percent": round(gc, 2),
                        "gc_bin": gbin,
                    }
                )
            pos += step
    return candidates, dict(chrom_counts), dict(bin_counts)


def bowtie_unique_ids(bowtie_bin, index_prefix, fasta_path, mismatches, threads, log_path):
    """Return set of query IDs having strictly 1 alignment under `-v <mismatches> -m 1`."""
    cmd = [
        str(bowtie_bin),
        "-f",
        "-v",
        str(mismatches),
        "-m",
        "1",
        "-p",
        str(threads),
        str(index_prefix),
        str(fasta_path),
    ]
    surviving = set()
    with open(log_path, "w") as err_log:
        proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=err_log,
            universal_newlines=True,
        )
        for line in proc.stdout:
            if not line or line.startswith("@"):
                continue
            qid = line.split("\t", 1)[0]
            if qid:
                surviving.add(qid)
        ret = proc.wait()
    if ret != 0:
        raise RuntimeError(
            "bowtie failed (exit {}) on {} (see {})".format(ret, index_prefix, log_path)
        )
    return surviving


def write_candidates_fasta(candidates, path):
    with open(path, "w") as fh:
        for row in candidates:
            fh.write(">{}\n{}\n".format(row["kmer_id"], row["kmer"]))


def thin_and_balance(candidates, min_spacing, max_anchors):
    # 1. Enforce minimum spacing per chromosome
    by_chrom = defaultdict(list)
    for row in candidates:
        by_chrom[row["chrom"]].append(row)
    spaced = []
    for chrom in sorted(by_chrom):
        rows = sorted(by_chrom[chrom], key=lambda r: r["pos_1based"])
        last_pos = -10**12
        for row in rows:
            if row["pos_1based"] - last_pos >= min_spacing:
                spaced.append(row)
                last_pos = row["pos_1based"]

    if max_anchors <= 0 or len(spaced) <= max_anchors:
        return spaced

    # 2. Downsample evenly while protecting smaller GC bins
    by_bin = defaultdict(list)
    for row in spaced:
        by_bin[row["gc_bin"]].append(row)
    # Allocate quotas iteratively (water-filling) across GC bins
    bins = sorted(by_bin)
    quotas = {}
    remaining = max_anchors
    unassigned = list(bins)
    while unassigned:
        share = max(1, remaining // len(unassigned))
        small = [b for b in unassigned if len(by_bin[b]) <= share]
        if not small:
            base = remaining // len(unassigned)
            rem = remaining - base * len(unassigned)
            for idx, b in enumerate(unassigned):
                quotas[b] = base + (1 if idx < rem else 0)
            break
        for b in small:
            quotas[b] = len(by_bin[b])
            remaining -= quotas[b]
        unassigned = [b for b in unassigned if b not in quotas]

    selected = []
    for b in bins:
        rows = sorted(by_bin[b], key=lambda r: (r["chrom"], r["pos_1based"]))
        q = quotas[b]
        if len(rows) <= q:
            selected.extend(rows)
        else:
            step = len(rows) / float(q)
            for i in range(q):
                selected.append(rows[int(i * step)])
    selected.sort(key=lambda r: (r["chrom"], r["pos_1based"]))
    return selected


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--references",
        required=True,
        help="TSV (genome_id, fasta, index_prefix) of pan-genome references with Bowtie1 indexes.",
    )
    p.add_argument(
        "--primary-genome",
        help="genome_id in --references used to sample candidate positions (default: first row).",
    )
    p.add_argument("--out-dir", required=True, help="New output directory.")
    p.add_argument("-k", type=int, default=31, help="k-mer length (default: 31).")
    p.add_argument(
        "--step",
        type=int,
        default=50000,
        help="Sampling window stride in bp on primary genome (default: 50000).",
    )
    p.add_argument(
        "--window-scan",
        type=int,
        default=5000,
        help="Local scan span per window in bp to find QC-passing/GC-balancing k-mers (default: 5000).",
    )
    p.add_argument(
        "--min-contig-len",
        type=int,
        default=1000000,
        help="Minimum chromosome/contig length on primary genome (default: 1000000).",
    )
    p.add_argument(
        "--min-spacing",
        type=int,
        default=100000,
        help="Minimum spacing in bp between final selected anchors on primary genome (default: 100000).",
    )
    p.add_argument(
        "--max-anchors",
        type=int,
        default=50000,
        help="Maximum final anchors to retain after GC-balanced thinning (0 = keep all, default: 50000).",
    )
    p.add_argument("--min-gc", type=float, default=30.0)
    p.add_argument("--max-gc", type=float, default=70.0)
    p.add_argument("--max-homopolymer", type=int, default=4)
    p.add_argument("--min-entropy", type=float, default=1.6)
    p.add_argument("--gc-bin-width", type=float, default=5.0)
    p.add_argument(
        "--skip-v1-check",
        action="store_true",
        help="Skip extra `-v 1 -m 1` 1-mismatch uniqueness filter on primary genome.",
    )
    p.add_argument("-t", "--threads", type=int, default=16)
    p.add_argument("--bowtie", default=os.environ.get("BOWTIE_BIN", "bowtie"))
    return p.parse_args(argv)


def main(argv=None):
    t0 = time.monotonic()
    args = parse_args(argv)
    if not shutil.which(args.bowtie):
        raise SystemExit("ERROR: Bowtie1 not found; set --bowtie or BOWTIE_BIN")
    ver = subprocess.check_output([args.bowtie, "--version"], universal_newlines=True)
    if not re.search(r"\bversion\s+1\.", ver):
        raise SystemExit("ERROR: Bowtie1 is required (not Bowtie2)")

    refs = read_references(args.references)
    for ref in refs:
        if not index_exists(ref["index_prefix"]):
            raise SystemExit(
                "ERROR: Missing Bowtie1 index for {}: {}".format(
                    ref["genome_id"], ref["index_prefix"]
                )
            )
    if args.primary_genome:
        matches = [r for r in refs if r["genome_id"] == args.primary_genome]
        if not matches:
            raise SystemExit("ERROR: --primary-genome not found: " + args.primary_genome)
        primary = matches[0]
        ordered_refs = [primary] + [r for r in refs if r["genome_id"] != primary["genome_id"]]
    else:
        primary = refs[0]
        ordered_refs = refs

    if not primary["fasta"].is_file():
        raise SystemExit("ERROR: Primary FASTA not found: {}".format(primary["fasta"]))

    out = Path(args.out_dir).resolve()
    out.mkdir(parents=True, exist_ok=False)
    logs_dir = out / "logs"
    logs_dir.mkdir()

    sys.stderr.write(
        "Sampling candidate {}-mers from {} (step={}, min_contig_len={})...\n".format(
            args.k, primary["genome_id"], args.step, args.min_contig_len
        )
    )
    sys.stderr.flush()
    candidates, sampled_chroms, sampled_bins = sample_candidates(
        primary["fasta"],
        args.k,
        args.step,
        args.window_scan,
        args.min_contig_len,
        args.min_gc,
        args.max_gc,
        args.max_homopolymer,
        args.min_entropy,
        args.gc_bin_width,
    )
    if not candidates:
        raise SystemExit("ERROR: No candidate k-mers sampled")
    sys.stderr.write("Sampled {} candidate k-mers.\n".format(len(candidates)))
    sys.stderr.flush()

    funnel = [{"stage": "sampled", "genome": primary["genome_id"], "count": len(candidates)}]
    current = candidates

    with tempfile.TemporaryDirectory(prefix="tkcn_anchors_") as tmp_dir:
        tmp_fa = Path(tmp_dir) / "candidates.fa"
        for ref in ordered_refs:
            gid = ref["genome_id"]
            write_candidates_fasta(current, tmp_fa)
            keep_ids = bowtie_unique_ids(
                args.bowtie,
                ref["index_prefix"],
                tmp_fa,
                mismatches=0,
                threads=args.threads,
                log_path=logs_dir / "{}.v0.log".format(gid),
            )
            current = [r for r in current if r["kmer_id"] in keep_ids]
            funnel.append({"stage": "v0_m1", "genome": gid, "count": len(current)})
            sys.stderr.write(
                "  After {} (-v 0 -m 1): {} surviving single-copy k-mers\n".format(
                    gid, len(current)
                )
            )
            sys.stderr.flush()
            if not current:
                break

        if current and not args.skip_v1_check:
            write_candidates_fasta(current, tmp_fa)
            keep_ids = bowtie_unique_ids(
                args.bowtie,
                primary["index_prefix"],
                tmp_fa,
                mismatches=1,
                threads=args.threads,
                log_path=logs_dir / "{}.v1.log".format(primary["genome_id"]),
            )
            current = [r for r in current if r["kmer_id"] in keep_ids]
            funnel.append({"stage": "v1_m1", "genome": primary["genome_id"], "count": len(current)})
            sys.stderr.write(
                "  After {} (-v 1 -m 1): {} surviving 1-mismatch-unique k-mers\n".format(
                    primary["genome_id"], len(current)
                )
            )
            sys.stderr.flush()

    final_rows = thin_and_balance(current, args.min_spacing, args.max_anchors)
    funnel.append({"stage": "final_spaced_balanced", "genome": primary["genome_id"], "count": len(final_rows)})

    # Re-assign clean sequential IDs
    for idx, row in enumerate(final_rows, start=1):
        row["kmer_id"] = "sc_anchor_{:06d}".format(idx)

    fa_path = out / "single_copy_anchors.k{}.fa".format(args.k)
    tsv_path = out / "single_copy_anchors.k{}.tsv".format(args.k)
    with fa_path.open("w") as fh:
        for row in final_rows:
            fh.write(
                ">{} chrom={} pos={} gc={:.2f} gc_bin={}\n{}\n".format(
                    row["kmer_id"],
                    row["chrom"],
                    row["pos_1based"],
                    row["gc_percent"],
                    row["gc_bin"],
                    row["kmer"],
                )
            )

    fields = ["kmer_id", "kmer", "chrom", "pos_1based", "gc_percent", "gc_bin"]
    with tsv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(final_rows)

    final_chroms = Counter(r["chrom"] for r in final_rows)
    final_bins = Counter(r["gc_bin"] for r in final_rows)
    summary = {
        "k": args.k,
        "primary_genome": primary["genome_id"],
        "reference_count": len(ordered_refs),
        "step_bp": args.step,
        "min_spacing_bp": args.min_spacing,
        "max_anchors": args.max_anchors,
        "v1_check": not args.skip_v1_check,
        "final_anchor_count": len(final_rows),
        "funnel": funnel,
        "final_by_chrom": dict(sorted(final_chroms.items())),
        "final_by_gc_bin": dict(sorted(final_bins.items())),
        "elapsed_seconds": round(time.monotonic() - t0, 2),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out / "SUCCESS").write_text("Built {} single-copy anchors.\n".format(len(final_rows)))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
