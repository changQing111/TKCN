#!/usr/bin/env python3
"""Alignment-free flanking SNP genotype-likelihood (PL) caller from sample KMC databases.

Completes the fully alignment-free low-depth (~1x) TKCN pipeline (P0 + P1 + P2):
given a reference-panel flanking VCF (from high-depth/pangenome lines) and the
reference genome FASTA, this tool:
  1. Selects isolated, spaced, biallelic flanking SNPs around a target CNV locus
     (excluding the CNV interior [exclude_start, exclude_end] to avoid PSVs, and
     excluding any SNP with a neighboring variant within +/- (k//2 + 1) bp).
  2. Extracts exact centered REF and ALT k-mers from the reference FASTA (.fai
     binary seek, zero full-genome RAM).
  3. Optionally filters candidate SNPs for strict single-copy k-mer specificity
     using Bowtie (`--bowtie-index`, requiring REF=1 exact hit and ALT=0 hits)
     and/or empirical reference-panel KMC databases (`--ref-db-list/--ref-db-dir`,
     rejecting repetitive or paralogous sites with elevated depth or het leakage).
  4. Queries the verified REF/ALT allele k-mers directly against target (~1x)
     reads KMC databases via read-only mmap (`query_mmap`) in parallel — zero
     BAM/BWA alignment required.
  5. Converts target allele k-mer counts (c_ref, c_alt) into exact binomial
     Phred-scaled genotype likelihoods (GT:AD:PL, with repeat-outlier masking)
     and emits a combined reference+target VCF ready for `joint_ld_cn_genotype.py`.

Standard library only (Python 3.6+), calling bundled `query_mmap` (and optional
`bowtie` / `tabix` when requested).
"""
import argparse
import bisect
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


VALID_BASES = set("ACGT")
RC_TRANS = str.maketrans("ACGTacgt", "TGCAtgca")


def reverse_complement(seq):
    return seq.translate(RC_TRANS)[::-1]


def canonical_kmer(seq):
    s = seq.upper()
    rc = reverse_complement(s)
    return s if s <= rc else rc


def gc_percent(seq):
    s = seq.upper()
    return 100.0 * (s.count("G") + s.count("C")) / float(len(s))


def max_homopolymer(seq):
    if not seq:
        return 0
    best = 1
    cur = 1
    prev = seq[0]
    for ch in seq[1:]:
        if ch == prev:
            cur += 1
            if cur > best:
                best = cur
        else:
            prev = ch
            cur = 1
    return best


def open_text_maybe_gz(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(str(path), mode)
    return open(str(path), mode)


def resolve_query_mmap(explicit=None):
    candidates = []
    if explicit:
        candidates.append(Path(explicit))
    env_bin = os.environ.get("QUERY_MMAP_BIN")
    if env_bin:
        candidates.append(Path(env_bin))
    script_dir = Path(__file__).resolve().parent
    candidates.append(script_dir / "query_mmap" / "query_mmap")
    which_bin = shutil.which("query_mmap")
    if which_bin:
        candidates.append(Path(which_bin))
    for cand in candidates:
        if cand.is_file() and os.access(str(cand), os.X_OK):
            return str(cand)
    raise FileNotFoundError(
        "Could not locate executable `query_mmap`. Build it via `src/query_mmap/build.sh` "
        "or pass `--query-mmap /path/to/query_mmap`."
    )


def strip_kmc_prefix(path_str):
    p = str(path_str)
    for suf in (".kmc_pre", ".kmc_suf"):
        if p.endswith(suf):
            return p[: -len(suf)]
    return p


def sample_name_from_db(db_prefix):
    name = Path(db_prefix).name
    for suf in (".reads.k31", ".reads", ".k31", ".k21", ".k25", ".1x", ".5x"):
        if name.endswith(suf):
            name = name[: -len(suf)]
    return name


def load_db_map(single_db=None, db_dir=None, db_list=None, sample_override=None):
    """Return ordered list of (sample, db_prefix)."""
    entries = []
    if single_db:
        pref = strip_kmc_prefix(single_db)
        samp = sample_override if sample_override else sample_name_from_db(pref)
        entries.append((samp, pref))
    if db_dir:
        d = Path(db_dir)
        for pre in sorted(d.glob("*.kmc_pre")):
            pref = strip_kmc_prefix(pre)
            entries.append((sample_name_from_db(pref), pref))
    if db_list:
        with open(db_list) as fh:
            for raw in fh:
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) == 1:
                    pref = strip_kmc_prefix(parts[0].strip())
                    entries.append((sample_name_from_db(pref), pref))
                else:
                    samp = parts[0].strip()
                    pref = strip_kmc_prefix(parts[1].strip())
                    entries.append((samp, pref))
    seen = {}
    out = []
    for samp, pref in entries:
        if samp in seen:
            raise ValueError("Duplicate sample {!r} in KMC DB specification".format(samp))
        if not (Path(pref + ".kmc_pre").is_file() and Path(pref + ".kmc_suf").is_file()):
            raise FileNotFoundError(
                "Missing KMC database files for {!r}: {}.kmc_{{pre,suf}}".format(samp, pref)
            )
        seen[samp] = pref
        out.append((samp, pref))
    return out


def fetch_fasta_slice(fasta_path, chrom, start_1based, end_1based):
    """Fetch 1-based inclusive [start_1based, end_1based] sequence via .fai seek or streaming."""
    fa = Path(fasta_path)
    fai = Path(str(fasta_path) + ".fai")
    if fai.is_file():
        target = None
        with fai.open() as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if parts[0] == chrom:
                    target = (
                        int(parts[1]),
                        int(parts[2]),
                        int(parts[3]),
                        int(parts[4]),
                    )
                    break
        if target is None:
            raise ValueError("Chromosome {!r} not found in {}".format(chrom, fai))
        chr_len, offset, line_blen, line_bytes = target
        s0 = max(0, start_1based - 1)
        e0 = min(chr_len, end_1based)
        if s0 >= e0:
            return "", s0 + 1
        start_line = s0 // line_blen
        start_col = s0 % line_blen
        end_line = (e0 - 1) // line_blen
        byte_start = offset + start_line * line_bytes + start_col
        byte_end = offset + (end_line + 1) * line_bytes
        with fa.open("rb") as fh:
            fh.seek(byte_start)
            chunk = fh.read(byte_end - byte_start).decode("ascii")
        seq = "".join(chunk.split()).upper()[: (e0 - s0)]
        return seq, s0 + 1

    # Fallback: streaming scan if no .fai index
    s0 = max(0, start_1based - 1)
    e0 = end_1based
    in_chr = False
    pos = 0
    chunks = []
    with fa.open("rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if in_chr:
                    break
                name = line[1:].strip().split()[0]
                if name == chrom:
                    in_chr = True
                continue
            if not in_chr:
                continue
            s = line.strip().upper()
            nxt = pos + len(s)
            if nxt > s0 and pos < e0:
                lo = max(0, s0 - pos)
                hi = min(len(s), e0 - pos)
                chunks.append(s[lo:hi])
            pos = nxt
            if pos >= e0:
                break
    if not in_chr:
        raise ValueError("Chromosome {!r} not found in {}".format(chrom, fa))
    return "".join(chunks), s0 + 1


def _has_tabix_index(vcf_path):
    p = str(vcf_path)
    return p.endswith(".gz") and (
        Path(p + ".tbi").is_file() or Path(p + ".csi").is_file()
    )


def read_vcf_window(vcf_path, chrom, win_start, win_end):
    """Read header sample list, all variant positions, and biallelic SNP records in window."""
    tabix_bin = shutil.which("tabix")
    use_tabix = _has_tabix_index(vcf_path) and tabix_bin is not None
    samples = []
    all_positions = set()
    snps = {}

    if use_tabix:
        hdr_out = subprocess.check_output([tabix_bin, "-H", str(vcf_path)], universal_newlines=True)
        for line in hdr_out.splitlines():
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                break
        region = "{}:{}-{}".format(chrom, max(1, win_start), win_end)
        proc = subprocess.Popen(
            [tabix_bin, str(vcf_path), region],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        stream = proc.stdout
    else:
        proc = None
        stream = open_text_maybe_gz(vcf_path, "rt")

    try:
        for raw in stream:
            if not raw:
                continue
            if raw.startswith("#"):
                if raw.startswith("#CHROM"):
                    samples = raw.rstrip("\n").split("\t")[9:]
                continue
            parts = raw.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            c = parts[0]
            if c != chrom:
                continue
            pos = int(parts[1])
            if pos < win_start or pos > win_end:
                continue
            all_positions.add(pos)
            ref_a = parts[3].upper()
            alt_a = parts[4].upper()
            if len(ref_a) != 1 or len(alt_a) != 1:
                continue
            if ref_a not in VALID_BASES or alt_a not in VALID_BASES:
                continue
            fmt = parts[8].split(":")
            gt_i = fmt.index("GT") if "GT" in fmt else 0
            gts = []
            for cell in parts[9:]:
                toks = cell.split(":")
                gt_raw = toks[gt_i] if gt_i < len(toks) else "./."
                gt = gt_raw.replace("|", "/")
                if gt == "1/0":
                    gt = "0/1"
                if gt not in ("0/0", "0/1", "1/1"):
                    gt = "./."
                gts.append(gt)
            snps[pos] = (ref_a, alt_a, gts)
    finally:
        if proc is not None:
            _, err = proc.communicate()
            if proc.returncode != 0:
                raise RuntimeError("tabix failed on {}: {}".format(vcf_path, err.strip()))
        else:
            stream.close()

    if not samples:
        raise ValueError("No #CHROM sample header found in {}".format(vcf_path))
    return samples, all_positions, snps


def load_candidate_snps(
    vcf_paths,
    fasta_path,
    chrom,
    target_pos,
    flank_bp,
    exclude_start,
    exclude_end,
    kmer_len,
    neighbor_pad,
    min_spacing,
    min_gc,
    max_gc,
    max_hp,
    min_ref_call_rate,
    min_maf,
    max_ref_het_rate,
    max_snps_per_side,
    assume_absent_ref,
):
    """Select isolated, spaced flanking biallelic SNPs and extract REF/ALT k-mers."""
    win_start = max(1, target_pos - flank_bp)
    win_end = target_pos + flank_bp
    half_k = kmer_len // 2

    all_ref_samples = []
    per_vcf = []
    all_var_positions = set()
    for vp in vcf_paths:
        samps, vpos, snp_map = read_vcf_window(
            vp, chrom, max(1, win_start - neighbor_pad - 5), win_end + neighbor_pad + 5
        )
        for s in samps:
            if s in all_ref_samples:
                raise ValueError("Duplicate reference sample {!r} across --ref-vcf files".format(s))
        all_ref_samples.extend(samps)
        all_var_positions.update(vpos)
        per_vcf.append((samps, snp_map))

    n_ref = len(all_ref_samples)
    sorted_var_pos = sorted(all_var_positions)

    def has_neighbor_variant(p):
        lo = bisect.bisect_left(sorted_var_pos, p - neighbor_pad)
        hi = bisect.bisect_right(sorted_var_pos, p + neighbor_pad)
        for idx in range(lo, hi):
            if sorted_var_pos[idx] != p:
                return True
        return False

    # Collect union of candidate SNP positions across VCFs
    cand_positions = sorted(set().union(*(set(m.keys()) for _, m in per_vcf)))
    seq, seq_start1 = fetch_fasta_slice(
        fasta_path, chrom, max(1, win_start - half_k - 5), win_end + half_k + 5
    )

    left_snps = []
    right_snps = []
    last_left = -10 ** 12
    last_right = -10 ** 12

    for pos in cand_positions:
        if pos < win_start or pos > win_end:
            continue
        if exclude_start is not None and exclude_start <= pos <= exclude_end:
            continue
        if pos == target_pos:
            continue
        is_left = pos < target_pos
        if is_left and (pos - last_left < min_spacing):
            continue
        if (not is_left) and (pos - last_right < min_spacing):
            continue
        if has_neighbor_variant(pos):
            continue

        # Merge alleles and GTs across VCFs
        ref_a = None
        alt_a = None
        merged_gts = []
        conflict = False
        for samps, snp_map in per_vcf:
            if pos in snp_map:
                r, a, gts = snp_map[pos]
                if ref_a is None:
                    ref_a, alt_a = r, a
                elif ref_a != r or alt_a != a:
                    conflict = True
                    break
                merged_gts.extend(gts)
            else:
                if len(per_vcf) > 1 and not assume_absent_ref:
                    merged_gts.extend(["./."] * len(samps))
                else:
                    merged_gts.extend(["0/0"] * len(samps))
        if conflict or ref_a is None:
            continue

        # Reference panel call-rate, het-rate, and MAF QC
        called = [g for g in merged_gts if g != "./."]
        if len(called) / float(n_ref) < min_ref_call_rate:
            continue
        n_het = sum(1 for g in called if g == "0/1")
        if n_het / float(len(called)) > max_ref_het_rate:
            continue
        ac = sum(2 if g == "1/1" else (1 if g == "0/1" else 0) for g in called)
        af = ac / float(2 * len(called))
        maf = min(af, 1.0 - af)
        if maf < min_maf:
            continue

        # Extract exact centered REF/ALT k-mers from reference FASTA
        idx = pos - seq_start1
        if idx - half_k < 0 or idx + (kmer_len - half_k) > len(seq):
            continue
        if seq[idx] != ref_a:
            continue
        k_ref = seq[idx - half_k : idx + (kmer_len - half_k)]
        if len(k_ref) != kmer_len or any(ch not in VALID_BASES for ch in k_ref):
            continue
        k_alt = k_ref[:half_k] + alt_a + k_ref[half_k + 1 :]

        # Sequence complexity QC on both REF and ALT k-mers
        if not (min_gc <= gc_percent(k_ref) <= max_gc and min_gc <= gc_percent(k_alt) <= max_gc):
            continue
        if max_homopolymer(k_ref) > max_hp or max_homopolymer(k_alt) > max_hp:
            continue

        rec = {
            "chrom": chrom,
            "pos": pos,
            "ref": ref_a,
            "alt": alt_a,
            "ref_kmer": k_ref,
            "alt_kmer": k_alt,
            "ref_gts": merged_gts,
        }
        if is_left:
            left_snps.append(rec)
            last_left = pos
        else:
            right_snps.append(rec)
            last_right = pos

    # Keep closest SNPs to target if capping per side
    if max_snps_per_side and len(left_snps) > max_snps_per_side:
        left_snps = left_snps[-max_snps_per_side:]
    if max_snps_per_side and len(right_snps) > max_snps_per_side:
        right_snps = right_snps[:max_snps_per_side]

    return all_ref_samples, left_snps + right_snps


def filter_snps_bowtie(snps, bowtie_index, bowtie_bin="bowtie", threads=4):
    """Keep SNPs where REF k-mer has exactly 1 genome hit (-v 0 -m 1) and ALT has 0 hits."""
    if not snps:
        return []
    b_exec = shutil.which(bowtie_bin) if not os.path.isfile(bowtie_bin) else bowtie_bin
    if not b_exec:
        raise FileNotFoundError("Bowtie executable not found: {}".format(bowtie_bin))

    with tempfile.TemporaryDirectory(prefix="tkcn_flank_bt_") as tmpdir:
        fa_path = Path(tmpdir) / "alleles.fa"
        with fa_path.open("w") as fh:
            for i, rec in enumerate(snps):
                fh.write(">r_{}\n{}\n>a_{}\n{}\n".format(i, rec["ref_kmer"], i, rec["alt_kmer"]))
        cmd = [
            b_exec,
            "-f",
            "-v",
            "0",
            "-k",
            "2",
            "-p",
            str(max(1, threads)),
            bowtie_index,
            str(fa_path),
        ]
        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True
        )
        hit_counts = {}
        for line in proc.stdout:
            if not line.strip():
                continue
            qname = line.split("\t", 1)[0]
            hit_counts[qname] = hit_counts.get(qname, 0) + 1
        _, err = proc.communicate()
        if proc.returncode != 0:
            raise RuntimeError("Bowtie failed: {}".format(err.strip()))

    kept = []
    for i, rec in enumerate(snps):
        r_hits = hit_counts.get("r_{}".format(i), 0)
        a_hits = hit_counts.get("a_{}".format(i), 0)
        if r_hits == 1 and a_hits == 0:
            kept.append(rec)
    return kept


def query_kmc_alleles(db_entries, kmers, query_mmap_bin, workers=4):
    """Query a deduplicated list of k-mers across KMC DBs via `query_mmap` in parallel."""
    if not db_entries or not kmers:
        return {}
    uniq = {}
    for k in kmers:
        ck = canonical_kmer(k)
        if ck not in uniq:
            uniq[ck] = k.upper()

    with tempfile.TemporaryDirectory(prefix="tkcn_flank_kmc_") as tmpdir:
        fa_path = Path(tmpdir) / "query_alleles.fa"
        with fa_path.open("w") as fh:
            for idx, (_, seq) in enumerate(uniq.items(), start=1):
                fh.write(">k{}\n{}\n".format(idx, seq))

        def run_one(item):
            samp, pref = item
            out = subprocess.check_output(
                [query_mmap_bin, pref, str(fa_path)],
                universal_newlines=True,
                stderr=subprocess.PIPE,
            )
            counts = {}
            for line in out.splitlines():
                if not line or line.startswith("kmer_id\t"):
                    continue
                parts = line.split("\t")
                # query_mmap output: kmer_id, sequence, stored_count, stored_min_count, counter_bytes
                if len(parts) >= 3:
                    counts[canonical_kmer(parts[1])] = int(parts[2])
            return samp, counts

        results = {}
        max_w = max(1, min(workers, len(db_entries)))
        with ThreadPoolExecutor(max_workers=max_w) as ex:
            futs = [ex.submit(run_one, item) for item in db_entries]
            for fut in as_completed(futs):
                samp, cnts = fut.result()
                results[samp] = cnts
    return results


def load_ref_depths_tsv(path):
    """Load sample -> single-copy k-mer depth from TSV (e.g. estimate_copy_lowdepth.py output)."""
    depths = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames or [])
        s_col = "sample" if "sample" in fields else fields[0]
        d_col = None
        for cand in (
            "global_single_copy_depth",
            "single_copy_depth",
            "gc_matched_single_copy_depth",
            "depth",
            "kmer_depth",
        ):
            if cand in fields:
                d_col = cand
                break
        if d_col is None:
            if len(fields) >= 2:
                d_col = fields[1]
            else:
                raise ValueError(
                    "Could not locate depth column in --ref-depths TSV {}".format(path)
                )
        for row in reader:
            s = row[s_col].strip()
            v_raw = row[d_col].strip()
            if not s or v_raw in ("", "NA", "."):
                continue
            val = float(v_raw)
            if val > 0:
                depths[s] = val
    if not depths:
        raise ValueError("No positive sample depths loaded from {}".format(path))
    return depths


def filter_snps_ref_kmc(
    snps,
    ref_samples,
    ref_db_entries,
    query_mmap_bin,
    workers=4,
    ref_depths_map=None,
    min_rel_depth=0.55,
    max_rel_depth=1.55,
    max_single_rel_depth=2.5,
    max_het_leak_frac=0.0,
    min_ref_kmc_call_rate=0.8,
):
    """Empirical single-copy QC on flanking SNP alleles using reference KMC databases."""
    if not snps or not ref_db_entries:
        return snps
    ref_idx_map = {s: i for i, s in enumerate(ref_samples)}
    matched_dbs = [(s, p) for s, p in ref_db_entries if s in ref_idx_map]
    if not matched_dbs:
        # Still usable for depth/paralog screening even if sample names differ
        matched_dbs = list(ref_db_entries)

    all_kmers = []
    for rec in snps:
        all_kmers.append(rec["ref_kmer"])
        all_kmers.append(rec["alt_kmer"])
    ref_counts = query_kmc_alleles(matched_dbs, all_kmers, query_mmap_bin, workers=workers)

    # Determine each reference DB's single-copy depth:
    # prefer explicit --ref-depths (e.g. from estimate_copy_lowdepth.py), else estimate
    # robustly from strictly homozygous allele-count sites (resistant to repetitive/paralogous SNPs).
    ref_depths = {}
    for samp, _ in matched_dbs:
        if ref_depths_map and samp in ref_depths_map:
            ref_depths[samp] = float(ref_depths_map[samp])
            continue
        cdict = ref_counts[samp]
        hom_tots = []
        all_tots = []
        for rec in snps:
            cr = cdict.get(canonical_kmer(rec["ref_kmer"]), 0)
            ca = cdict.get(canonical_kmer(rec["alt_kmer"]), 0)
            t = cr + ca
            if t > 0:
                all_tots.append(t)
                if cr == 0 or ca == 0:
                    hom_tots.append(t)
        pool = hom_tots if len(hom_tots) >= 5 else all_tots
        if not pool:
            raise ValueError("Reference KMC DB {!r} returned zero counts for all candidate SNPs".format(samp))
        pool.sort()
        ref_depths[samp] = float(pool[len(pool) // 2])

    kept = []
    for rec in snps:
        ck_r = canonical_kmer(rec["ref_kmer"])
        ck_a = canonical_kmer(rec["alt_kmer"])
        ratios = []
        het_leaks = 0
        called = 0
        kmc_gts = {}
        for samp, _ in matched_dbs:
            cdict = ref_counts[samp]
            cr = cdict.get(ck_r, 0)
            ca = cdict.get(ck_a, 0)
            tot = cr + ca
            ratios.append(tot / ref_depths[samp])
            if tot > 0:
                called += 1
            # Paralogous/repetitive heterozygous leakage check
            if cr > 0 and ca > 0 and min(cr, ca) >= 2:
                het_leaks += 1
            if tot == 0:
                kmc_gts[samp] = "./."
            elif cr > 0 and ca == 0:
                kmc_gts[samp] = "0/0"
            elif ca > 0 and cr == 0:
                kmc_gts[samp] = "1/1"
            elif cr >= 3 * ca:
                kmc_gts[samp] = "0/0"
            elif ca >= 3 * cr:
                kmc_gts[samp] = "1/1"
            else:
                kmc_gts[samp] = "0/1"

        mean_r = sum(ratios) / float(len(ratios))
        if not (min_rel_depth <= mean_r <= max_rel_depth):
            continue
        if max(ratios) > max_single_rel_depth:
            continue
        if het_leaks / float(len(matched_dbs)) > max_het_leak_frac:
            continue
        if called / float(len(matched_dbs)) < min_ref_kmc_call_rate:
            continue

        # Refine missing reference GTs with clean KMC-confirmed homozygous calls if present
        if any(s in ref_idx_map for s, _ in matched_dbs):
            new_gts = list(rec["ref_gts"])
            for samp, _ in matched_dbs:
                if samp in ref_idx_map and new_gts[ref_idx_map[samp]] == "./.":
                    if kmc_gts[samp] in ("0/0", "1/1"):
                        new_gts[ref_idx_map[samp]] = kmc_gts[samp]
            rec = dict(rec)
            rec["ref_gts"] = new_gts
        kept.append(rec)
    return kept


def counts_to_vcf_field(cr, ca, seq_error=0.015, min_gt_depth=3, max_pl_depth=50, masked=False):
    """Convert raw allele k-mer counts (cr, ca) to VCF GT:AD:PL."""
    tot = cr + ca
    if tot <= 0 or masked:
        return "./.:{},{}:0,0,0".format(cr, ca)

    # Cap total depth proportionally to avoid extreme PL saturation while preserving ratio
    if tot > max_pl_depth:
        scale = float(max_pl_depth) / float(tot)
        cr_e = cr * scale
        ca_e = ca * scale
    else:
        cr_e = float(cr)
        ca_e = float(ca)

    err = max(1e-6, min(0.25, seq_error))
    ll0 = cr_e * math.log10(1.0 - err) + ca_e * math.log10(err)
    ll1 = (cr_e + ca_e) * math.log10(0.5)
    ll2 = cr_e * math.log10(err) + ca_e * math.log10(1.0 - err)
    mx = max(ll0, ll1, ll2)
    p0 = min(999, int(round(-10.0 * (ll0 - mx))))
    p1 = min(999, int(round(-10.0 * (ll1 - mx))))
    p2 = min(999, int(round(-10.0 * (ll2 - mx))))

    if tot < min_gt_depth:
        gt = "./."
    else:
        best_g = min((p0, "0/0"), (p1, "0/1"), (p2, "1/1"), key=lambda x: x[0])[1]
        gt = best_g
    return "{}:{},{}:{},{},{}".format(gt, cr, ca, p0, p1, p2)


def save_snp_panel(prefix, ref_samples, snps):
    pref = Path(prefix)
    pref.parent.mkdir(parents=True, exist_ok=True)
    tsv_path = Path(str(pref) + ".tsv")
    fa_path = Path(str(pref) + ".alleles.fa")
    with tsv_path.open("w", newline="") as tf, fa_path.open("w") as ff:
        header = ["chrom", "pos", "ref", "alt", "ref_kmer", "alt_kmer"] + list(ref_samples)
        tf.write("\t".join(header) + "\n")
        for rec in snps:
            row = [
                rec["chrom"],
                str(rec["pos"]),
                rec["ref"],
                rec["alt"],
                rec["ref_kmer"],
                rec["alt_kmer"],
            ] + list(rec["ref_gts"])
            tf.write("\t".join(row) + "\n")
            ff.write(">snp_{}_{}_REF\n{}\n".format(rec["chrom"], rec["pos"], rec["ref_kmer"]))
            ff.write(">snp_{}_{}_ALT\n{}\n".format(rec["chrom"], rec["pos"], rec["alt_kmer"]))
    return tsv_path, fa_path


def load_snp_panel(panel_tsv):
    with open(panel_tsv, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames or [])
        fixed = ["chrom", "pos", "ref", "alt", "ref_kmer", "alt_kmer"]
        if fields[:6] != fixed:
            raise ValueError(
                "Pre-built SNP panel TSV {} must begin with columns: {}".format(
                    panel_tsv, ", ".join(fixed)
                )
            )
        ref_samples = fields[6:]
        snps = []
        for row in reader:
            snps.append(
                {
                    "chrom": row["chrom"],
                    "pos": int(row["pos"]),
                    "ref": row["ref"].upper(),
                    "alt": row["alt"].upper(),
                    "ref_kmer": row["ref_kmer"].upper(),
                    "alt_kmer": row["alt_kmer"].upper(),
                    "ref_gts": [row[s] for s in ref_samples],
                }
            )
    if not snps:
        raise ValueError("Empty SNP panel TSV: {}".format(panel_tsv))
    return ref_samples, snps


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_argument_group("SNP panel source (provide --snp-panel OR --ref-vcf + --ref-fasta)")
    src.add_argument(
        "--snp-panel",
        help="Pre-built flanking SNP allele panel TSV from `--snp-panel-out` (skips VCF/FASTA/QC).",
    )
    src.add_argument(
        "--ref-vcf",
        nargs="+",
        help="Reference panel VCF/VCF.GZ file(s) containing flanking SNPs.",
    )
    src.add_argument(
        "--ref-fasta",
        help="Reference genome FASTA (matching --ref-vcf coordinates; .fai used if present).",
    )
    src.add_argument("--chrom", help="Target chromosome name in --ref-vcf and --ref-fasta.")
    src.add_argument(
        "--target-pos",
        type=int,
        help="Center coordinate (1-based bp) of the target CNV locus.",
    )
    src.add_argument(
        "--flank-bp",
        type=int,
        default=500000,
        help="Flanking window radius on each side of --target-pos (default: 500000).",
    )
    src.add_argument("--exclude-start", type=int, default=None)
    src.add_argument("--exclude-end", type=int, default=None)
    src.add_argument(
        "--assume-absent-ref",
        action="store_true",
        help="When multiple --ref-vcf files are provided, treat sites absent in a VCF as 0/0 instead of ./..",
    )

    qc = p.add_argument_group("Flanking SNP & k-mer QC options")
    qc.add_argument("-k", "--kmer-len", type=int, default=31, help="k-mer length (odd, default: 31).")
    qc.add_argument(
        "--neighbor-pad",
        type=int,
        default=None,
        help="Skip SNPs with another variant within +/- bp (default: k//2 + 1).",
    )
    qc.add_argument("--min-spacing", type=int, default=1000, help="Min bp between selected SNPs (default: 1000).")
    qc.add_argument("--max-snps-per-side", type=int, default=500)
    qc.add_argument("--min-gc", type=float, default=20.0)
    qc.add_argument("--max-gc", type=float, default=80.0)
    qc.add_argument("--max-homopolymer", type=int, default=6)
    qc.add_argument("--min-ref-call-rate", type=float, default=0.8)
    qc.add_argument("--min-maf", type=float, default=0.02)
    qc.add_argument("--max-ref-het-rate", type=float, default=0.15)
    qc.add_argument(
        "--bowtie-index",
        help="Optional Bowtie1 reference index prefix for strict single-copy REF(=1)/ALT(=0) QC.",
    )
    qc.add_argument("--bowtie-bin", default="bowtie")
    qc.add_argument("--ref-db-dir", help="Optional directory of reference KMC DBs for empirical single-copy QC.")
    qc.add_argument("--ref-db-list", help="Optional list/TSV of reference KMC DBs for empirical single-copy QC.")
    qc.add_argument(
        "--ref-depths",
        help=(
            "Optional TSV mapping reference sample -> single-copy k-mer depth "
            "(accepts `estimate_copy_lowdepth.py` output directly). Recommended for "
            "repeat-rich polyploid genomes when using `--ref-db-list/--ref-db-dir`."
        ),
    )
    qc.add_argument("--ref-min-rel-depth", type=float, default=0.55)
    qc.add_argument("--ref-max-rel-depth", type=float, default=1.55)
    qc.add_argument("--ref-max-single-rel-depth", type=float, default=2.5)
    qc.add_argument("--ref-max-het-leak-frac", type=float, default=0.0)

    tgt = p.add_argument_group("Target low-depth KMC DB inputs & PL calling")
    tgt.add_argument("--target-db", help="Single target sample KMC DB prefix.")
    tgt.add_argument("--target-sample", help="Sample name override for --target-db.")
    tgt.add_argument("--target-db-dir", help="Directory of target sample KMC DBs.")
    tgt.add_argument("--target-db-list", help="List/TSV (db_prefix or sample<TAB>db_prefix) of target KMC DBs.")
    tgt.add_argument("--query-mmap", help="Path to `query_mmap` executable.")
    tgt.add_argument("-j", "--workers", type=int, default=4, help="Parallel workers for query_mmap / bowtie (default: 4).")
    tgt.add_argument(
        "--seq-error",
        type=float,
        default=0.015,
        help="Per-kmer error rate for binomial PL calculation (default: 0.015).",
    )
    tgt.add_argument(
        "--min-gt-depth",
        type=int,
        default=3,
        help="Minimum allele k-mer count to emit a hard GT; below this GT=./. while PL is still emitted (default: 3).",
    )
    tgt.add_argument("--max-pl-depth", type=int, default=50)
    tgt.add_argument(
        "--outlier-mult",
        type=float,
        default=8.0,
        help="Mask target SNP counts exceeding max(outlier-min-cap, outlier-mult * median_depth) (default: 8.0).",
    )
    tgt.add_argument("--outlier-min-cap", type=int, default=20)
    tgt.add_argument(
        "--ref-prefix",
        default="",
        help="Optional prefix added to reference sample names in output VCF (e.g. 'Ref_' when target names match reference names).",
    )
    tgt.add_argument(
        "--target-prefix",
        default="",
        help="Optional prefix added to target sample names in output VCF.",
    )

    out = p.add_argument_group("Outputs")
    out.add_argument("-o", "--out", help="Output combined reference+target VCF (or .vcf.gz if ending in .gz).")
    out.add_argument(
        "--snp-panel-out",
        help="Optional output prefix to save verified flanking SNP panel (<prefix>.tsv and <prefix>.alleles.fa).",
    )
    out.add_argument("--summary-out", help="Optional per-sample genotyping summary TSV.")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.kmer_len < 11 or args.kmer_len % 2 == 0:
        raise SystemExit("ERROR: --kmer-len must be an odd integer >= 11")
    if (args.exclude_start is None) != (args.exclude_end is None):
        raise SystemExit("ERROR: --exclude-start and --exclude-end must be specified together")

    target_dbs = load_db_map(
        single_db=args.target_db,
        db_dir=args.target_db_dir,
        db_list=args.target_db_list,
        sample_override=args.target_sample,
    )
    ref_dbs = load_db_map(db_dir=args.ref_db_dir, db_list=args.ref_db_list)

    if not target_dbs and not args.snp_panel_out:
        raise SystemExit("ERROR: specify target KMC DBs (--target-db/--target-db-dir/--target-db-list) and/or --snp-panel-out")
    if target_dbs and not args.out:
        raise SystemExit("ERROR: specify -o/--out for the combined output VCF when calling target samples")

    query_mmap_bin = resolve_query_mmap(args.query_mmap) if (target_dbs or ref_dbs) else None

    if args.snp_panel:
        ref_samples, snps = load_snp_panel(args.snp_panel)
        sys.stderr.write(
            "Loaded pre-built panel: {} flanking SNPs across {} reference samples\n".format(
                len(snps), len(ref_samples)
            )
        )
    else:
        if not args.ref_vcf or not args.ref_fasta or not args.chrom or args.target_pos is None:
            raise SystemExit(
                "ERROR: without --snp-panel, must provide --ref-vcf, --ref-fasta, --chrom, and --target-pos"
            )
        pad = args.neighbor_pad if args.neighbor_pad is not None else (args.kmer_len // 2 + 1)
        ref_samples, snps = load_candidate_snps(
            args.ref_vcf,
            args.ref_fasta,
            args.chrom,
            args.target_pos,
            args.flank_bp,
            args.exclude_start,
            args.exclude_end,
            args.kmer_len,
            pad,
            args.min_spacing,
            args.min_gc,
            args.max_gc,
            args.max_homopolymer,
            args.min_ref_call_rate,
            args.min_maf,
            args.max_ref_het_rate,
            args.max_snps_per_side,
            args.assume_absent_ref,
        )
        sys.stderr.write(
            "Selected {} isolated candidate flanking SNPs from VCF/FASTA\n".format(len(snps))
        )
        if args.bowtie_index:
            before = len(snps)
            snps = filter_snps_bowtie(
                snps, args.bowtie_index, bowtie_bin=args.bowtie_bin, threads=args.workers
            )
            sys.stderr.write(
                "Bowtie single-copy QC (-v 0): kept {}/{} SNPs (REF=1 hit, ALT=0 hits)\n".format(
                    len(snps), before
                )
            )
        if ref_dbs:
            before = len(snps)
            ref_depths_map = load_ref_depths_tsv(args.ref_depths) if args.ref_depths else None
            snps = filter_snps_ref_kmc(
                snps,
                ref_samples,
                ref_dbs,
                query_mmap_bin,
                workers=args.workers,
                ref_depths_map=ref_depths_map,
                min_rel_depth=args.ref_min_rel_depth,
                max_rel_depth=args.ref_max_rel_depth,
                max_single_rel_depth=args.ref_max_single_rel_depth,
                max_het_leak_frac=args.ref_max_het_leak_frac,
                min_ref_kmc_call_rate=args.min_ref_call_rate,
            )
            sys.stderr.write(
                "Empirical reference KMC single-copy QC: kept {}/{} SNPs\n".format(
                    len(snps), before
                )
            )

    if not snps:
        raise SystemExit("ERROR: 0 flanking SNPs passed filters")

    if args.snp_panel_out:
        tsv_p, fa_p = save_snp_panel(args.snp_panel_out, ref_samples, snps)
        sys.stderr.write("Saved flanking SNP panel to {} and {}\n".format(tsv_p, fa_p))
        if not target_dbs:
            return

    # Check sample-name collisions between reference and target VCF columns
    ref_out_names = [args.ref_prefix + s for s in ref_samples]
    tgt_raw_names = [s for s, _ in target_dbs]
    tgt_out_names = [args.target_prefix + s for s in tgt_raw_names]
    overlap = sorted(set(ref_out_names) & set(tgt_out_names))
    if overlap:
        raise SystemExit(
            "ERROR: overlapping sample names between reference VCF and target KMC DBs ({}). "
            "Pass `--ref-prefix Ref_` (or `--target-prefix Tgt_`) to keep reference and target columns distinct.".format(
                ", ".join(overlap[:5])
            )
        )

    # Query verified allele k-mers across all target KMC DBs via query_mmap
    all_kmers = []
    for rec in snps:
        all_kmers.append(rec["ref_kmer"])
        all_kmers.append(rec["alt_kmer"])
    tgt_counts = query_kmc_alleles(target_dbs, all_kmers, query_mmap_bin, workers=args.workers)

    # Compute per-target repeat-outlier cap from median positive allele sum
    tgt_caps = {}
    summary_stats = {}
    for samp in tgt_raw_names:
        cdict = tgt_counts[samp]
        pos_tots = []
        for rec in snps:
            t = cdict.get(canonical_kmer(rec["ref_kmer"]), 0) + cdict.get(
                canonical_kmer(rec["alt_kmer"]), 0
            )
            if t > 0:
                pos_tots.append(t)
        med = float(sorted(pos_tots)[len(pos_tots) // 2]) if pos_tots else 1.0
        tgt_caps[samp] = max(args.outlier_min_cap, int(math.ceil(args.outlier_mult * med)))
        summary_stats[samp] = {
            "sample": args.target_prefix + samp,
            "snps_total": len(snps),
            "snps_called": 0,
            "snps_masked_outlier": 0,
            "sum_allele_depth": 0,
            "outlier_cap": tgt_caps[samp],
            "ref_overlap_checked": 0,
            "ref_overlap_concordant": 0,
        }

    ref_idx_by_raw = {s: i for i, s in enumerate(ref_samples)}

    # Write combined VCF (reference GTs + target alignment-free GT:AD:PL)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open_text_maybe_gz(out_path, "wt") as vh:
        vh.write("##fileformat=VCFv4.2\n")
        vh.write("##source=TKCN_call_flanking_snps_kmc\n")
        vh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        vh.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic k-mer counts (REF,ALT)">\n')
        vh.write('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods (0/0,0/1,1/1)">\n')
        hdr = (
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
            + ref_out_names
            + tgt_out_names
        )
        vh.write("\t".join(hdr) + "\n")

        for rec in snps:
            ck_r = canonical_kmer(rec["ref_kmer"])
            ck_a = canonical_kmer(rec["alt_kmer"])
            ref_cells = []
            for g in rec["ref_gts"]:
                if g == "0/0":
                    ref_cells.append("0/0:10,0:0,30,300")
                elif g == "1/1":
                    ref_cells.append("1/1:0,10:300,30,0")
                elif g == "0/1":
                    ref_cells.append("0/1:5,5:150,0,150")
                else:
                    ref_cells.append("./.:0,0:0,0,0")

            tgt_cells = []
            for samp in tgt_raw_names:
                cdict = tgt_counts[samp]
                cr = cdict.get(ck_r, 0)
                ca = cdict.get(ck_a, 0)
                tot = cr + ca
                st = summary_stats[samp]
                masked = tot > tgt_caps[samp]
                if masked:
                    st["snps_masked_outlier"] += 1
                elif tot > 0:
                    st["snps_called"] += 1
                    st["sum_allele_depth"] += tot
                    if samp in ref_idx_by_raw:
                        rg = rec["ref_gts"][ref_idx_by_raw[samp]]
                        if rg in ("0/0", "1/1"):
                            st["ref_overlap_checked"] += 1
                            pred = "0/0" if cr > ca else ("1/1" if ca > cr else "0/1")
                            if pred == rg:
                                st["ref_overlap_concordant"] += 1
                tgt_cells.append(
                    counts_to_vcf_field(
                        cr,
                        ca,
                        seq_error=args.seq_error,
                        min_gt_depth=args.min_gt_depth,
                        max_pl_depth=args.max_pl_depth,
                        masked=masked,
                    )
                )

            row = (
                [
                    rec["chrom"],
                    str(rec["pos"]),
                    "snp_{}_{}".format(rec["chrom"], rec["pos"]),
                    rec["ref"],
                    rec["alt"],
                    "100",
                    "PASS",
                    ".",
                    "GT:AD:PL",
                ]
                + ref_cells
                + tgt_cells
            )
            vh.write("\t".join(row) + "\n")

    sys.stderr.write(
        "Wrote combined flanking SNP VCF ({} SNPs, {} ref + {} target samples) to {}\n".format(
            len(snps), len(ref_out_names), len(tgt_out_names), out_path
        )
    )

    if args.summary_out:
        sp = Path(args.summary_out)
        sp.parent.mkdir(parents=True, exist_ok=True)
        fields = [
            "sample",
            "snps_total",
            "snps_called",
            "call_rate",
            "mean_allele_depth_called",
            "snps_masked_outlier",
            "outlier_cap",
            "ref_overlap_checked",
            "ref_overlap_concordance",
        ]
        with sp.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for samp in tgt_raw_names:
                st = summary_stats[samp]
                cr_rate = st["snps_called"] / float(st["snps_total"]) if st["snps_total"] else 0.0
                mean_dp = (
                    st["sum_allele_depth"] / float(st["snps_called"])
                    if st["snps_called"]
                    else 0.0
                )
                conc = (
                    "{:.4f}".format(st["ref_overlap_concordant"] / float(st["ref_overlap_checked"]))
                    if st["ref_overlap_checked"]
                    else "NA"
                )
                w.writerow(
                    {
                        "sample": st["sample"],
                        "snps_total": st["snps_total"],
                        "snps_called": st["snps_called"],
                        "call_rate": "{:.4f}".format(cr_rate),
                        "mean_allele_depth_called": "{:.3f}".format(mean_dp),
                        "snps_masked_outlier": st["snps_masked_outlier"],
                        "outlier_cap": st["outlier_cap"],
                        "ref_overlap_checked": st["ref_overlap_checked"],
                        "ref_overlap_concordance": conc,
                    }
                )
        sys.stderr.write("Wrote flanking SNP calling summary to {}\n".format(sp))


if __name__ == "__main__":
    main()
