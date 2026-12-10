#!/usr/bin/env python3
"""Joint copy-number genotyping combining TKCN k-mer likelihoods with flanking SNP/haplotype LD.

Implements a two-sided Li & Stephens haplotype-copying HMM (Forward-Backward
with recombination distance along flanking SNPs on both sides of the target CNV
locus) to compute an LD-based copy-number prior P_LD(C = c | flanking SNPs)
with a recurrent-CNV mutation floor, then combines it via Bayes' rule with
direct k-mer log-likelihoods from `src/estimate_copy_lowdepth.py --posterior-out`.

Supports:
  - VCF / VCF.GZ (PL, GL, GP, DS, and GT fields — ideal for ~1x low-depth reads)
    or simple TSV genotype matrices (chrom, pos, <sample1>, ...).
  - `--mode inbred` (default, O(M*K), ideal for inbred wheat lines/RILs/NAM)
    and `--mode diploid` (O(M*K^2) exact pair-haplotype copying for heterozygotes).
  - Automatic self-exclusion (prevents leakage if target samples appear in ref)
    and `--loo-cv-out` leave-one-out LD predictability audit on the reference panel.

Standard library only (Python 3.6+).
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import math
from pathlib import Path
import sys


def open_text_maybe_gz(path):
    path = Path(path)
    if str(path).endswith(".gz"):
        return gzip.open(str(path), "rt")
    return path.open("r")


def load_ref_cn(path, min_posterior=0.0):
    """Load reference sample integer copy numbers from TSV.

    Accepts `estimate_copy_lowdepth.py` output (`sample`, `copy_call`,
    `posterior_prob`), `estimate_copy_from_realcount_depth.sh` output
    (`sample`, `copy_call`), or a simple TSV (`sample`, `copy_number`/`cn`).
    """
    ref_cn = {}
    skipped_low_post = 0
    with open(path, newline="") as handle:
        reader = csv.DictReader(
            (s for s in handle if s.strip() and not s.startswith("#")), delimiter="\t"
        )
        fields = set(reader.fieldnames or [])
        if "sample" not in fields:
            raise ValueError("Reference CN TSV {} must contain 'sample' column".format(path))
        cn_col = None
        for cand in ("copy_call", "copy_number", "cn", "true_cn", "copy"):
            if cand in fields:
                cn_col = cand
                break
        if cn_col is None:
            raise ValueError(
                "Reference CN TSV {} must contain copy_call, copy_number, or cn column".format(
                    path
                )
            )
        has_post = "posterior_prob" in fields
        for row in reader:
            sample = row["sample"].strip()
            raw_cn = row[cn_col].strip()
            if not sample or raw_cn in ("", "NA", "."):
                continue
            if has_post and min_posterior > 0:
                p_raw = row["posterior_prob"].strip()
                if p_raw in ("", "NA") or float(p_raw) < min_posterior:
                    skipped_low_post += 1
                    continue
            ref_cn[sample] = int(round(float(raw_cn)))
    if not ref_cn:
        raise ValueError("No valid reference CN entries loaded from {}".format(path))
    if skipped_low_post:
        sys.stderr.write(
            "Filtered out {} reference samples with posterior_prob < {}\n".format(
                skipped_low_post, min_posterior
            )
        )
    return ref_cn


def load_kmer_posteriors(path):
    """Load per-sample k-mer log-likelihoods from estimate_copy_lowdepth.py --posterior-out."""
    by_sample = defaultdict(dict)
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        req = {"sample", "copy", "loglik"}
        if not req.issubset(set(reader.fieldnames or [])):
            raise ValueError(
                "K-mer posterior TSV {} must contain columns: sample, copy, loglik".format(
                    path
                )
            )
        for row in reader:
            sample = row["sample"].strip()
            c = int(row["copy"])
            ll = float(row["loglik"])
            by_sample[sample][c] = ll
    if not by_sample:
        raise ValueError("No k-mer likelihood rows found in {}".format(path))
    return dict(by_sample)


def parse_gt_alleles(gt_str):
    """Return (a0, a1) as ints in {0, 1} or None if missing/multiallelic."""
    if not gt_str or gt_str in (".", "./.", ".|."):
        return None
    sep = "|" if "|" in gt_str else "/"
    parts = gt_str.split(sep)
    if len(parts) == 1:
        if parts[0] in ("0", "1"):
            a = int(parts[0])
            return (a, a)
        return None
    if len(parts) != 2 or parts[0] not in ("0", "1") or parts[1] not in ("0", "1"):
        return None
    return (int(parts[0]), int(parts[1]))


def gt_to_likelihoods(gt_str, geno_error):
    """Convert hard GT to (L00, L01, L11) genotype likelihoods, or None if missing."""
    alleles = parse_gt_alleles(gt_str)
    if alleles is None:
        return None
    dosage = alleles[0] + alleles[1]
    e = max(1e-6, min(0.49, geno_error))
    if dosage == 0:
        return (1.0 - e, e * 0.5, e * 0.5)
    if dosage == 1:
        return (e * 0.5, 1.0 - e, e * 0.5)
    return (e * 0.5, e * 0.5, 1.0 - e)


def parse_vcf_sample_gl(cell, fmt_index, geno_field, geno_error):
    """Extract normalized (L00, L01, L11) likelihoods for one sample at one biallelic site.

    Returns None when data are completely missing or uninformative.
    """
    parts = cell.split(":")
    order = (
        ("PL", "GL", "GP", "DS", "GT")
        if geno_field == "auto"
        else (geno_field,)
    )
    for tag in order:
        idx = fmt_index.get(tag)
        if idx is None or idx >= len(parts):
            continue
        val = parts[idx]
        if not val or val in (".", "./.", ".|.", ".,.,."):
            continue
        if tag == "PL":
            xs = val.split(",")
            if len(xs) != 3 or any(x == "." for x in xs):
                continue
            pls = [float(x) for x in xs]
            if pls[0] == pls[1] == pls[2]:
                continue
            m = min(pls)
            ls = [10.0 ** (-(p - m) / 10.0) for p in pls]
            s = sum(ls)
            return (ls[0] / s, ls[1] / s, ls[2] / s)
        if tag == "GL":
            xs = val.split(",")
            if len(xs) != 3 or any(x == "." for x in xs):
                continue
            gls = [float(x) for x in xs]
            if gls[0] == gls[1] == gls[2]:
                continue
            m = max(gls)
            ls = [10.0 ** (g - m) for g in gls]
            s = sum(ls)
            return (ls[0] / s, ls[1] / s, ls[2] / s)
        if tag == "GP":
            xs = val.split(",")
            if len(xs) != 3 or any(x == "." for x in xs):
                continue
            gps = [max(0.0, float(x)) for x in xs]
            s = sum(gps)
            if s <= 0:
                continue
            return (gps[0] / s, gps[1] / s, gps[2] / s)
        if tag == "DS":
            try:
                ds = float(val)
            except ValueError:
                continue
            ds = max(0.0, min(2.0, ds))
            # Convert dosage in [0, 2] to smooth genotype probabilities
            p1 = ds / 2.0
            p0 = 1.0 - p1
            return (p0 * p0, 2.0 * p0 * p1, p1 * p1)
        if tag == "GT":
            res = gt_to_likelihoods(val, geno_error)
            if res is not None:
                return res
    return None


def parse_vcf_ref_alleles(cell, fmt_index, mode):
    """Extract reference haplotype allele(s) for one sample at one site.

    In `inbred` mode returns a 1-tuple `(a,)` where `a in {0, 1, None}`.
    In `diploid` mode returns a 2-tuple `(a0, a1)` (phased or homozygous).
    """
    parts = cell.split(":")
    gt_idx = fmt_index.get("GT")
    if gt_idx is not None and gt_idx < len(parts):
        gt_raw = parts[gt_idx]
        alleles = parse_gt_alleles(gt_raw)
        if alleles is not None:
            if mode == "inbred":
                if alleles[0] == alleles[1]:
                    return (alleles[0],)
                return (None,)
            if "|" in gt_raw or alleles[0] == alleles[1]:
                return alleles
            # Unphased het in diploid ref: treat as missing for haplotype phase safety
            return (None, None)
    # Fallback to DS if GT missing
    ds_idx = fmt_index.get("DS")
    if ds_idx is not None and ds_idx < len(parts) and parts[ds_idx] not in ("", "."):
        ds = float(parts[ds_idx])
        if ds <= 0.15:
            return (0,) if mode == "inbred" else (0, 0)
        if ds >= 1.85:
            return (1,) if mode == "inbred" else (1, 1)
    return (None,) if mode == "inbred" else (None, None)


def load_markers_from_vcf(
    vcf_path,
    chrom_filter,
    target_pos,
    flank_bp,
    exclude_start,
    exclude_end,
    ref_samples_set,
    target_samples_set,
    mode,
    geno_field,
    geno_error,
    min_ref_call_rate,
    min_maf,
):
    """Read biallelic flanking SNPs from VCF/VCF.GZ."""
    markers = []
    sample_names = None
    ref_indices = []
    tgt_indices = []

    win_lo = target_pos - flank_bp
    win_hi = target_pos + flank_bp

    with open_text_maybe_gz(vcf_path) as fh:
        for line in fh:
            if not line or line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) < 10:
                    raise ValueError("VCF {} has no sample columns".format(vcf_path))
                sample_names = cols[9:]
                ref_indices = [
                    (i, s) for i, s in enumerate(sample_names) if s in ref_samples_set
                ]
                tgt_indices = [
                    (i, s) for i, s in enumerate(sample_names) if s in target_samples_set
                ]
                continue
            if sample_names is None:
                raise ValueError("VCF {} missing #CHROM header line".format(vcf_path))

            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 10:
                continue
            chrom = cols[0]
            if chrom_filter and chrom != chrom_filter:
                continue
            pos = int(cols[1])
            if pos < win_lo or pos > win_hi:
                continue
            if exclude_start is not None and exclude_end is not None:
                if exclude_start <= pos <= exclude_end:
                    continue
            ref_base = cols[3].upper()
            alt_base = cols[4].upper()
            # Keep clean biallelic SNPs
            if len(ref_base) != 1 or len(alt_base) != 1 or ref_base not in "ACGT" or alt_base not in "ACGT":
                continue

            fmt_tags = cols[8].split(":")
            fmt_index = {t: idx for idx, t in enumerate(fmt_tags)}
            cells = cols[9:]

            ref_alleles = {}
            called_alleles = []
            for idx, sname in ref_indices:
                al = parse_vcf_ref_alleles(cells[idx], fmt_index, mode)
                ref_alleles[sname] = al
                for a in al:
                    if a is not None:
                        called_alleles.append(a)

            total_ref_haps = len(ref_indices) * (1 if mode == "inbred" else 2)
            if total_ref_haps == 0:
                continue
            call_rate = len(called_alleles) / float(total_ref_haps)
            if call_rate < min_ref_call_rate:
                continue
            af = sum(called_alleles) / float(len(called_alleles))
            maf = min(af, 1.0 - af)
            if maf < min_maf:
                continue

            tgt_gls = {}
            for idx, sname in tgt_indices:
                gl = parse_vcf_sample_gl(cells[idx], fmt_index, geno_field, geno_error)
                if gl is not None:
                    tgt_gls[sname] = gl

            markers.append(
                {
                    "chrom": chrom,
                    "pos": pos,
                    "ref_alleles": ref_alleles,
                    "tgt_gls": tgt_gls,
                }
            )

    if sample_names is None:
        raise ValueError("Empty VCF: {}".format(vcf_path))
    markers.sort(key=lambda m: m["pos"])
    return markers, [s for _, s in ref_indices], [s for _, s in tgt_indices]


def load_markers_from_tsv(
    tsv_path,
    chrom_filter,
    target_pos,
    flank_bp,
    exclude_start,
    exclude_end,
    ref_samples_set,
    target_samples_set,
    mode,
    geno_error,
    min_ref_call_rate,
    min_maf,
):
    """Read flanking genotypes from simple TSV (chrom, pos, <sample1>, <sample2>, ...).

    Cell values may be 0, 1, 2 (ALT dosage), 0/0, 0/1, 1/1, 0|0, 0|1, 1|0, 1|1,
    or missing (., ./., NA, blank).
    """
    markers = []
    win_lo = target_pos - flank_bp
    win_hi = target_pos + flank_bp

    with open_text_maybe_gz(tsv_path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) < 3:
            raise ValueError("Genotype TSV {} requires columns: chrom, pos, <samples...>".format(tsv_path))
        sample_names = [s.strip() for s in header[2:]]
        ref_indices = [(i, s) for i, s in enumerate(sample_names) if s in ref_samples_set]
        tgt_indices = [(i, s) for i, s in enumerate(sample_names) if s in target_samples_set]

        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            chrom = row[0].strip()
            if chrom_filter and chrom != chrom_filter:
                continue
            pos = int(row[1])
            if pos < win_lo or pos > win_hi:
                continue
            if exclude_start is not None and exclude_end is not None:
                if exclude_start <= pos <= exclude_end:
                    continue
            vals = row[2:]

            def cell_to_gt(raw):
                v = raw.strip()
                if not v or v in (".", "./.", ".|.", "NA", "N"):
                    return None
                if v == "0":
                    return "0/0"
                if v == "1":
                    return "0/1"
                if v == "2":
                    return "1/1"
                return v

            ref_alleles = {}
            called = []
            for idx, sname in ref_indices:
                gt = cell_to_gt(vals[idx]) if idx < len(vals) else None
                al_pair = parse_gt_alleles(gt) if gt else None
                if al_pair is None:
                    al = (None,) if mode == "inbred" else (None, None)
                elif mode == "inbred":
                    al = (al_pair[0],) if al_pair[0] == al_pair[1] else (None,)
                else:
                    al = al_pair if ("|" in gt or al_pair[0] == al_pair[1]) else (None, None)
                ref_alleles[sname] = al
                for a in al:
                    if a is not None:
                        called.append(a)

            total_ref_haps = len(ref_indices) * (1 if mode == "inbred" else 2)
            if total_ref_haps == 0:
                continue
            if len(called) / float(total_ref_haps) < min_ref_call_rate:
                continue
            af = sum(called) / float(len(called))
            if min(af, 1.0 - af) < min_maf:
                continue

            tgt_gls = {}
            for idx, sname in tgt_indices:
                gt = cell_to_gt(vals[idx]) if idx < len(vals) else None
                if gt is not None:
                    gl = gt_to_likelihoods(gt, geno_error)
                    if gl is not None:
                        tgt_gls[sname] = gl

            markers.append(
                {
                    "chrom": chrom,
                    "pos": pos,
                    "ref_alleles": ref_alleles,
                    "tgt_gls": tgt_gls,
                }
            )

    markers.sort(key=lambda m: m["pos"])
    return markers, [s for _, s in ref_indices], [s for _, s in tgt_indices]


def build_ref_haplotypes(ref_samples, ref_cn, markers, mode):
    """Build compact reference haplotype matrix: list of (hap_id, sample_name, copy_num, alleles_list)."""
    haps = []
    for s in ref_samples:
        if s not in ref_cn:
            continue
        cn = ref_cn[s]
        if mode == "inbred":
            alleles = [m["ref_alleles"].get(s, (None,))[0] for m in markers]
            haps.append((s, s, cn, alleles))
        else:
            a0 = [m["ref_alleles"].get(s, (None, None))[0] for m in markers]
            a1 = [m["ref_alleles"].get(s, (None, None))[1] for m in markers]
            haps.append((s + "_h1", s, cn, a0))
            haps.append((s + "_h2", s, cn, a1))
    return haps


def switch_prob(delta_bp, recomb_per_mb):
    if delta_bp <= 0:
        return 1e-9
    p = 1.0 - math.exp(-recomb_per_mb * (delta_bp / 1e6))
    return max(1e-9, min(0.9999, p))


def inbred_emission(ref_allele, gl, mut_rate, het_residual=0.01):
    """P(target GL | copying inbred reference haplotype carrying ref_allele)."""
    if gl is None or ref_allele is None:
        return 1.0
    l00, l01, l11 = gl
    m = max(1e-6, min(0.49, mut_rate))
    h = max(0.0, min(0.2, het_residual))
    if ref_allele == 0:
        p00 = (1.0 - m) * (1.0 - h)
        p01 = h
        p11 = m * (1.0 - h)
    else:
        p00 = m * (1.0 - h)
        p01 = h
        p11 = (1.0 - m) * (1.0 - h)
    return max(1e-15, p00 * l00 + p01 * l01 + p11 * l11)


def diploid_emission(a1, a2, gl, mut_rate):
    """P(target GL | copying diploid haplotype pair (a1, a2))."""
    if gl is None:
        return 1.0
    l00, l01, l11 = gl
    m = max(1e-6, min(0.49, mut_rate))
    # Per-haplotype allele probabilities
    p1_1 = 0.5 if a1 is None else (1.0 - m if a1 == 1 else m)
    p1_0 = 1.0 - p1_1
    p2_1 = 0.5 if a2 is None else (1.0 - m if a2 == 1 else m)
    p2_0 = 1.0 - p2_1
    p00 = p1_0 * p2_0
    p01 = p1_0 * p2_1 + p1_1 * p2_0
    p11 = p1_1 * p2_1
    return max(1e-15, p00 * l00 + p01 * l01 + p11 * l11)


def normalize_vec(vec):
    s = sum(vec)
    if s <= 0:
        n = len(vec)
        return [1.0 / n] * n
    inv = 1.0 / s
    return [x * inv for x in vec]


def infer_ld_prior_inbred(
    sample_gls,
    markers,
    haps,
    target_pos,
    recomb_per_mb,
    mut_rate,
    cnv_mut_rate,
    candidate_copies,
    exclude_sample=None,
):
    """Two-sided Li & Stephens Forward-Backward HMM (O(M * K)) for inbred lines."""
    active = [h for h in haps if h[1] != exclude_sample]
    K = len(active)
    if K == 0:
        raise ValueError("No reference haplotypes left after self-exclusion")

    left_idx = [i for i, m in enumerate(markers) if m["pos"] < target_pos]
    right_idx = [i for i, m in enumerate(markers) if m["pos"] > target_pos]

    # Forward pass on left flank -> propagate to target_pos
    alpha = [1.0 / K] * K
    prev_pos = None
    for mi in left_idx:
        pos = markers[mi]["pos"]
        if prev_pos is not None:
            ps = switch_prob(pos - prev_pos, recomb_per_mb)
            stay = 1.0 - ps
            jump = ps / K  # sum(alpha) == 1
            alpha = [stay * a + jump for a in alpha]
        gl = sample_gls[mi]
        if gl is not None:
            alpha = [
                alpha[h] * inbred_emission(active[h][3][mi], gl, mut_rate)
                for h in range(K)
            ]
            alpha = normalize_vec(alpha)
        prev_pos = pos
    if prev_pos is not None:
        ps = switch_prob(target_pos - prev_pos, recomb_per_mb)
        stay = 1.0 - ps
        jump = ps / K
        alpha = normalize_vec([stay * a + jump for a in alpha])

    # Backward pass on right flank -> propagate to target_pos
    beta = [1.0 / K] * K
    next_pos = None
    for mi in reversed(right_idx):
        pos = markers[mi]["pos"]
        if next_pos is not None:
            ps = switch_prob(next_pos - pos, recomb_per_mb)
            stay = 1.0 - ps
            jump = ps / K
            beta = [stay * b + jump for b in beta]
        gl = sample_gls[mi]
        if gl is not None:
            beta = [
                beta[h] * inbred_emission(active[h][3][mi], gl, mut_rate)
                for h in range(K)
            ]
            beta = normalize_vec(beta)
        next_pos = pos
    if next_pos is not None:
        ps = switch_prob(next_pos - target_pos, recomb_per_mb)
        stay = 1.0 - ps
        jump = ps / K
        beta = normalize_vec([stay * b + jump for b in beta])

    # Combine left & right flanking haplotype posteriors at target_pos
    hap_post = normalize_vec([alpha[h] * beta[h] for h in range(K)])
    best_h = max(range(K), key=lambda h: hap_post[h])

    # Project haplotype posterior onto copy numbers with recurrent-CNV mutation floor
    raw_cn_prob = defaultdict(float)
    for h in range(K):
        raw_cn_prob[active[h][2]] += hap_post[h]

    tau = max(1e-6, min(0.5, cnv_mut_rate))
    bg = 1.0 / float(len(candidate_copies))
    ld_prior = {}
    for c in candidate_copies:
        ld_prior[c] = (1.0 - tau) * raw_cn_prob.get(c, 0.0) + tau * bg
    z = sum(ld_prior.values())
    ld_prior = {c: v / z for c, v in ld_prior.items()}
    return ld_prior, active[best_h][0], hap_post[best_h]


def _diploid_transition(mat, K, ps):
    """Exact O(K^2) Kronecker transition T_1 x T_2 on K x K matrix (sum(mat) == 1)."""
    stay = 1.0 - ps
    jump = ps / K
    row_sums = [sum(mat[i]) for i in range(K)]
    col_sums = [sum(mat[i][j] for i in range(K)) for j in range(K)]
    s2 = stay * stay
    sj = stay * jump
    j2 = jump * jump
    out = [
        [
            s2 * mat[i][j] + sj * (row_sums[i] + col_sums[j]) + j2
            for j in range(K)
        ]
        for i in range(K)
    ]
    return out


def _normalize_mat(mat, K):
    total = sum(sum(row) for row in mat)
    if total <= 0:
        v = 1.0 / (K * K)
        return [[v] * K for _ in range(K)]
    inv = 1.0 / total
    return [[x * inv for x in row] for row in mat]


def infer_ld_prior_diploid(
    sample_gls,
    markers,
    haps,
    target_pos,
    recomb_per_mb,
    mut_rate,
    cnv_mut_rate,
    candidate_copies,
    diploid_cn_scale="mean",
    exclude_sample=None,
):
    """Exact two-sided O(M * K^2) diploid haplotype-pair Li & Stephens HMM."""
    active = [h for h in haps if h[1] != exclude_sample]
    K = len(active)
    if K == 0:
        raise ValueError("No reference haplotypes left after self-exclusion")

    left_idx = [i for i, m in enumerate(markers) if m["pos"] < target_pos]
    right_idx = [i for i, m in enumerate(markers) if m["pos"] > target_pos]

    v0 = 1.0 / (K * K)
    alpha = [[v0] * K for _ in range(K)]
    prev_pos = None
    for mi in left_idx:
        pos = markers[mi]["pos"]
        if prev_pos is not None:
            alpha = _diploid_transition(alpha, K, switch_prob(pos - prev_pos, recomb_per_mb))
        gl = sample_gls[mi]
        if gl is not None:
            als = [active[h][3][mi] for h in range(K)]
            for i in range(K):
                ai = als[i]
                row = alpha[i]
                for j in range(K):
                    row[j] *= diploid_emission(ai, als[j], gl, mut_rate)
            alpha = _normalize_mat(alpha, K)
        prev_pos = pos
    if prev_pos is not None:
        alpha = _normalize_mat(
            _diploid_transition(alpha, K, switch_prob(target_pos - prev_pos, recomb_per_mb)),
            K,
        )

    beta = [[v0] * K for _ in range(K)]
    next_pos = None
    for mi in reversed(right_idx):
        pos = markers[mi]["pos"]
        if next_pos is not None:
            beta = _diploid_transition(beta, K, switch_prob(next_pos - pos, recomb_per_mb))
        gl = sample_gls[mi]
        if gl is not None:
            als = [active[h][3][mi] for h in range(K)]
            for i in range(K):
                ai = als[i]
                row = beta[i]
                for j in range(K):
                    row[j] *= diploid_emission(ai, als[j], gl, mut_rate)
            beta = _normalize_mat(beta, K)
        next_pos = pos
    if next_pos is not None:
        beta = _normalize_mat(
            _diploid_transition(beta, K, switch_prob(next_pos - target_pos, recomb_per_mb)),
            K,
        )

    post = _normalize_mat(
        [[alpha[i][j] * beta[i][j] for j in range(K)] for i in range(K)], K
    )
    raw_cn_prob = defaultdict(float)
    best_pair = ("NA", "NA")
    best_p = -1.0
    for i in range(K):
        c1 = active[i][2]
        for j in range(K):
            p = post[i][j]
            if p > best_p:
                best_p = p
                best_pair = (active[i][0], active[j][0])
            c2 = active[j][2]
            if diploid_cn_scale == "sum":
                raw_cn_prob[c1 + c2] += p
            else:
                # Haploid-normalized CN (e.g. wheat): split half-integer evenly between floor & ceil
                s = c1 + c2
                if s % 2 == 0:
                    raw_cn_prob[s // 2] += p
                else:
                    raw_cn_prob[s // 2] += 0.5 * p
                    raw_cn_prob[s // 2 + 1] += 0.5 * p

    tau = max(1e-6, min(0.5, cnv_mut_rate))
    bg = 1.0 / float(len(candidate_copies))
    ld_prior = {
        c: (1.0 - tau) * raw_cn_prob.get(c, 0.0) + tau * bg for c in candidate_copies
    }
    z = sum(ld_prior.values())
    ld_prior = {c: v / z for c, v in ld_prior.items()}
    return ld_prior, "{}+{}".format(best_pair[0], best_pair[1]), best_p


def run_loo_cv(ref_samples, ref_cn, markers, haps, args):
    """Leave-one-out cross-validation of flanking-LD copy prediction on reference panel."""
    all_c = sorted(set(ref_cn.values()))
    cands = list(range(0, max(all_c + [args.max_copy]) + 1))
    rows = []
    correct = 0
    for s in ref_samples:
        if s not in ref_cn:
            continue
        # Convert reference sample's own flanking alleles into hard GLs
        s_gls = []
        called = 0
        for m in markers:
            al = m["ref_alleles"].get(s)
            if al is None or any(a is None for a in al):
                s_gls.append(None)
            else:
                called += 1
                gt = "{}/{}".format(al[0], al[-1])
                s_gls.append(gt_to_likelihoods(gt, args.geno_error))
        if args.mode == "inbred":
            ld_p, top_h, top_hp = infer_ld_prior_inbred(
                s_gls, markers, haps, args.target_pos,
                args.recomb_per_mb, args.mut_rate, args.cnv_mut_rate,
                cands, exclude_sample=s,
            )
        else:
            ld_p, top_h, top_hp = infer_ld_prior_diploid(
                s_gls, markers, haps, args.target_pos,
                args.recomb_per_mb, args.mut_rate, args.cnv_mut_rate,
                cands, diploid_cn_scale=args.diploid_cn_scale, exclude_sample=s,
            )
        pred_c = max(cands, key=lambda c: ld_p[c])
        true_c = ref_cn[s]
        ok = int(pred_c == true_c)
        correct += ok
        rows.append(
            {
                "sample": s,
                "true_cn": true_c,
                "ld_loo_call": pred_c,
                "ld_loo_posterior": "{:.6f}".format(ld_p[pred_c]),
                "correct": ok,
                "flanking_snps_called": called,
                "top_ref_hap": top_h,
                "top_ref_hap_prob": "{:.6f}".format(top_hp),
            }
        )
    acc = correct / float(len(rows)) if rows else 0.0
    sys.stderr.write(
        "Reference LOO-CV flanking LD accuracy: {}/{} ({:.1%})\n".format(
            correct, len(rows), acc
        )
    )
    return rows


def write_tsv(path_or_stdout, fieldnames, rows):
    if path_or_stdout is None:
        w = csv.DictWriter(sys.stdout, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    else:
        p = Path(path_or_stdout)
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    geno_group = p.add_mutually_exclusive_group(required=True)
    geno_group.add_argument(
        "--vcf",
        help="Flanking SNP VCF or VCF.GZ containing both reference and target samples.",
    )
    geno_group.add_argument(
        "--geno-tsv",
        help="Simple flanking genotype TSV (chrom, pos, <sample1>, <sample2>, ...).",
    )

    p.add_argument(
        "--ref-cn",
        required=True,
        help="Reference panel known integer copy-number TSV (sample + copy_call/copy_number/cn).",
    )
    p.add_argument(
        "--min-ref-posterior",
        type=float,
        default=0.0,
        help="If --ref-cn contains posterior_prob, only use reference samples >= threshold (default: 0.0).",
    )
    p.add_argument(
        "--kmer-posteriors",
        help=(
            "Target k-mer log-likelihood TSV from `estimate_copy_lowdepth.py --posterior-out` "
            "(columns: sample, copy, loglik[, posterior]). Optional if only running --loo-cv-out."
        ),
    )
    p.add_argument(
        "--chrom",
        help="Chromosome name filter in VCF/TSV (optional if file only holds target chromosome).",
    )
    p.add_argument(
        "--target-pos",
        type=int,
        required=True,
        help="Genomic center position (bp, 1-based) of the target CNV locus.",
    )
    p.add_argument(
        "--flank-bp",
        type=int,
        default=500000,
        help="Flanking window radius on each side of --target-pos in bp (default: 500000).",
    )
    p.add_argument(
        "--exclude-start",
        type=int,
        default=None,
        help="Exclude SNPs inside [exclude-start, exclude-end] (e.g. target CNV span to avoid PSVs).",
    )
    p.add_argument("--exclude-end", type=int, default=None)
    p.add_argument(
        "--mode",
        choices=("inbred", "diploid"),
        default="inbred",
        help="Haplotype copying mode: inbred (homozygous lines, O(M*K)) or diploid (O(M*K^2)). Default: inbred.",
    )
    p.add_argument(
        "--diploid-cn-scale",
        choices=("mean", "sum"),
        default="mean",
        help="In diploid mode, map haplotype pair (c1,c2) to haploid-normalized mean or diploid sum (default: mean).",
    )
    p.add_argument(
        "--geno-field",
        choices=("auto", "PL", "GL", "GP", "DS", "GT"),
        default="auto",
        help="VCF FORMAT field for target sample likelihoods (default: auto -> PL > GL > GP > DS > GT).",
    )
    p.add_argument(
        "--geno-error",
        type=float,
        default=0.01,
        help="Genotyping error rate when reading hard GT calls (default: 0.01).",
    )
    p.add_argument(
        "--recomb-per-mb",
        type=float,
        default=1.0,
        help="Effective haplotype switch rate per Mb in Li & Stephens HMM (default: 1.0).",
    )
    p.add_argument(
        "--mut-rate",
        type=float,
        default=0.01,
        help="Haplotype-copying emission mismatch rate per SNP (default: 0.01).",
    )
    p.add_argument(
        "--cnv-mut-rate",
        type=float,
        default=0.02,
        help="Recurrent-CNV smoothing floor tau preventing dogmatic LD priors from blocking strong k-mer evidence (default: 0.02).",
    )
    p.add_argument(
        "--ld-weight",
        type=float,
        default=1.0,
        help="Weight on log P_LD(C) relative to k-mer log-likelihood (default: 1.0 = exact Bayes).",
    )
    p.add_argument("--min-ref-call-rate", type=float, default=0.8)
    p.add_argument("--min-maf", type=float, default=0.02)
    p.add_argument("--max-copy", type=int, default=10)
    p.add_argument("--high-posterior", type=float, default=0.95)
    p.add_argument("--medium-posterior", type=float, default=0.80)
    p.add_argument(
        "--allow-self-copy",
        action="store_true",
        help="Do not exclude a sample from the reference haplotypes if it also appears in target.",
    )
    p.add_argument("-o", "--out", help="Output joint copy-number calls TSV (default: stdout).")
    p.add_argument(
        "--posterior-out",
        help="Optional full joint discrete posterior TSV (sample, copy, kmer_loglik, ld_prior, joint_posterior).",
    )
    p.add_argument(
        "--loo-cv-out",
        help="Optional leave-one-out flanking-LD cross-validation TSV on the reference panel.",
    )
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if (args.exclude_start is None) != (args.exclude_end is None):
        raise SystemExit("ERROR: --exclude-start and --exclude-end must be specified together")
    if not args.kmer_posteriors and not args.loo_cv_out:
        raise SystemExit("ERROR: provide --kmer-posteriors (and/or --loo-cv-out)")

    ref_cn = load_ref_cn(args.ref_cn, min_posterior=args.min_ref_posterior)
    kmer_lls = load_kmer_posteriors(args.kmer_posteriors) if args.kmer_posteriors else {}

    ref_set = set(ref_cn)
    tgt_set = set(kmer_lls)

    if args.vcf:
        markers, ref_samples, tgt_samples = load_markers_from_vcf(
            args.vcf,
            args.chrom,
            args.target_pos,
            args.flank_bp,
            args.exclude_start,
            args.exclude_end,
            ref_set,
            tgt_set,
            args.mode,
            args.geno_field,
            args.geno_error,
            args.min_ref_call_rate,
            args.min_maf,
        )
    else:
        markers, ref_samples, tgt_samples = load_markers_from_tsv(
            args.geno_tsv,
            args.chrom,
            args.target_pos,
            args.flank_bp,
            args.exclude_start,
            args.exclude_end,
            ref_set,
            tgt_set,
            args.mode,
            args.geno_error,
            args.min_ref_call_rate,
            args.min_maf,
        )

    if not ref_samples:
        raise SystemExit("ERROR: no reference samples from --ref-cn matched the genotype file")
    if not markers:
        raise SystemExit("ERROR: no informative flanking SNPs passed filters in the specified window")

    haps = build_ref_haplotypes(ref_samples, ref_cn, markers, args.mode)
    sys.stderr.write(
        "Loaded {} flanking SNPs ({} left, {} right of {}) across {} reference haplotypes ({} mode)\n".format(
            len(markers),
            sum(1 for m in markers if m["pos"] < args.target_pos),
            sum(1 for m in markers if m["pos"] > args.target_pos),
            args.target_pos,
            len(haps),
            args.mode,
        )
    )

    if args.loo_cv_out:
        loo_rows = run_loo_cv(ref_samples, ref_cn, markers, haps, args)
        write_tsv(
            args.loo_cv_out,
            [
                "sample",
                "true_cn",
                "ld_loo_call",
                "ld_loo_posterior",
                "correct",
                "flanking_snps_called",
                "top_ref_hap",
                "top_ref_hap_prob",
            ],
            loo_rows,
        )
        if not kmer_lls:
            return

    summary_rows = []
    joint_post_rows = []

    for sample in sorted(kmer_lls):
        ll_map = kmer_lls[sample]
        cands = sorted(set(ll_map.keys()) | set(range(0, max(max(ll_map), args.max_copy) + 1)))
        # Fill any missing candidate loglik smoothly with very low floor
        min_ll = min(ll_map.values())
        kmer_ll_vec = {c: ll_map.get(c, min_ll - 100.0) for c in cands}

        # Pure k-mer posterior
        km_max = max(kmer_ll_vec.values())
        km_un = {c: math.exp(kmer_ll_vec[c] - km_max) for c in cands}
        km_z = sum(km_un.values())
        km_post = {c: km_un[c] / km_z for c in cands}
        km_best_c = max(cands, key=lambda c: km_post[c])
        km_best_p = km_post[km_best_c]

        # Flanking LD prior
        s_gls = [m["tgt_gls"].get(sample) for m in markers]
        n_called = sum(1 for g in s_gls if g is not None)
        excl = None if args.allow_self_copy else (sample if sample in ref_set else None)
        if args.mode == "inbred":
            ld_prior, top_h, top_hp = infer_ld_prior_inbred(
                s_gls, markers, haps, args.target_pos,
                args.recomb_per_mb, args.mut_rate, args.cnv_mut_rate,
                cands, exclude_sample=excl,
            )
        else:
            ld_prior, top_h, top_hp = infer_ld_prior_diploid(
                s_gls, markers, haps, args.target_pos,
                args.recomb_per_mb, args.mut_rate, args.cnv_mut_rate,
                cands, diploid_cn_scale=args.diploid_cn_scale, exclude_sample=excl,
            )
        ld_best_c = max(cands, key=lambda c: ld_prior[c])
        ld_best_p = ld_prior[ld_best_c]

        # Joint Bayes combination: log P_joint(c) = loglik_kmer(c) + w_LD * log P_LD(c)
        joint_ll = {
            c: kmer_ll_vec[c] + args.ld_weight * math.log(max(1e-300, ld_prior[c]))
            for c in cands
        }
        j_max = max(joint_ll.values())
        j_un = {c: math.exp(joint_ll[c] - j_max) for c in cands}
        j_z = sum(j_un.values())
        j_post = {c: j_un[c] / j_z for c in cands}

        ranked = sorted(cands, key=lambda c: joint_ll[c], reverse=True)
        j_best_c, j_sec_c = ranked[0], ranked[1]
        j_best_p, j_sec_p = j_post[j_best_c], j_post[j_sec_c]
        j_log10_bf = (joint_ll[j_best_c] - joint_ll[j_sec_c]) / math.log(10.0)

        if j_best_p >= args.high_posterior:
            conf = "HIGH"
        elif j_best_p >= args.medium_posterior:
            conf = "MEDIUM"
        else:
            conf = "LOW"

        flags = []
        if n_called == 0:
            flags.append("no_called_flanking_snps")
        elif n_called < 5:
            flags.append("sparse_flanking_snps")
        if km_best_c != ld_best_c and km_best_p >= 0.90 and ld_best_p >= 0.80:
            flags.append("ld_kmer_discordant")
        flag_str = ",".join(flags) if flags else "ok"

        summary_rows.append(
            {
                "sample": sample,
                "flanking_snps_total": len(markers),
                "flanking_snps_called": n_called,
                "kmer_copy_call": km_best_c,
                "kmer_posterior_prob": "{:.6f}".format(km_best_p),
                "ld_copy_call": ld_best_c,
                "ld_posterior_prob": "{:.6f}".format(ld_best_p),
                "top_ref_hap": top_h,
                "top_ref_hap_prob": "{:.6f}".format(top_hp),
                "joint_copy_call": j_best_c,
                "joint_posterior_prob": "{:.6f}".format(j_best_p),
                "joint_second_copy": j_sec_c,
                "joint_second_posterior": "{:.6f}".format(j_sec_p),
                "joint_log10_bf": "{:.4f}".format(j_log10_bf),
                "joint_confidence": conf,
                "qc_flags": flag_str,
            }
        )
        for c in cands:
            joint_post_rows.append(
                {
                    "sample": sample,
                    "copy": c,
                    "kmer_loglik": "{:.6f}".format(kmer_ll_vec[c]),
                    "ld_prior": "{:.8g}".format(ld_prior[c]),
                    "joint_posterior": "{:.8g}".format(j_post[c]),
                }
            )

    summary_fields = [
        "sample",
        "flanking_snps_total",
        "flanking_snps_called",
        "kmer_copy_call",
        "kmer_posterior_prob",
        "ld_copy_call",
        "ld_posterior_prob",
        "top_ref_hap",
        "top_ref_hap_prob",
        "joint_copy_call",
        "joint_posterior_prob",
        "joint_second_copy",
        "joint_second_posterior",
        "joint_log10_bf",
        "joint_confidence",
        "qc_flags",
    ]
    write_tsv(args.out, summary_fields, summary_rows)
    if args.out:
        sys.stderr.write(
            "Wrote {} joint LD+kmer copy calls to {}\n".format(len(summary_rows), args.out)
        )
    if args.posterior_out:
        write_tsv(
            args.posterior_out,
            ["sample", "copy", "kmer_loglik", "ld_prior", "joint_posterior"],
            joint_post_rows,
        )


if __name__ == "__main__":
    main()
