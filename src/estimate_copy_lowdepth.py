#!/usr/bin/env python3
"""GC-corrected, block-level Bayesian copy-number estimation across depths (1x, 5x, 10x+).

Uses a genome-wide sparse single-copy anchor panel (e.g. from
`src/build_single_copy_anchors.py`) to estimate:
  1. A chromosome-robust, GC-stratified single-copy k-mer depth curve (when
     `--anchor-panel` is supplied, monosomic/trisomic or large-SV chromosomes
     deviating significantly from the cross-chromosome median are automatically
     flagged and excluded from the baseline).
  2. Compound-Poisson + Negative-Binomial variance decomposition separating
     constant Fano inflation `phi` (caused by short-insert PE R1-R2 overlap or
     PCR/optical read duplicates) from true multiplicative coverage dispersion
     `alpha_nb` (`Var(Y) = phi * mu + alpha_nb * mu^2`), numerically safe up to
     high-depth (>=10x-30x) libraries.
  3. High-depth robust outlier-block masking (filtering rare SNP/InDel/TE
     drop-out blocks or unannotated repeat spikes on long repeat-unit panels
     while remaining inactive at low expected block counts to avoid truncation
     bias).
  4. Optional `gene_body` vs `unit_flank` dual-region concordance checking
     (via panel `region` column or `--gene-body-range`), automatically falling
     back to `gene_body` when an uncharacterized sample carries a shorter
     tandem repeat unit or truncated/divergent flank.
  5. Block-level quasi-NB Bayesian discrete posteriors P(C = c | data) over
     c in {0, 1, ..., C_max}, including an explicit non-zero background error
     floor for C = 0. Standard library only (Python 3.6+).
"""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path
import sys


def gc_percent(seq):
    s = seq.upper()
    return 100.0 * (s.count("G") + s.count("C")) / float(len(s))


def gc_bin_index(gc_pct, bin_width):
    return int(math.floor(gc_pct / bin_width))


def gc_bin_label(bin_idx, bin_width):
    low = bin_idx * bin_width
    high = (bin_idx + 1) * bin_width
    if abs(low - round(low)) < 1e-9 and abs(high - round(high)) < 1e-9:
        return "{}-{}".format(int(round(low)), int(round(high)))
    return "{:.1f}-{:.1f}".format(low, high)


def sample_from_path(path):
    name = Path(path).name
    for suffix in (".tsv", "_inter.k31", ".inter.k31", ".realcount", ".panel"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name


def expand_realcount_inputs(paths):
    files = []
    for raw in paths:
        p = Path(raw)
        if p.is_dir():
            found = sorted(
                list(p.glob("*.realcount.tsv")) + list(p.glob("*_inter.k31.tsv"))
            )
            files.extend(found)
        elif p.is_file():
            files.append(p)
        else:
            raise FileNotFoundError("Input path not found: {}".format(p))
    if not files:
        raise ValueError("No *.realcount.tsv or *_inter.k31.tsv files found")
    by_sample = {}
    for f in files:
        sample = sample_from_path(f)
        if sample in by_sample and by_sample[sample].resolve() != f.resolve():
            raise ValueError(
                "Duplicate sample name {!r} from {} and {}".format(
                    sample, by_sample[sample], f
                )
            )
        by_sample[sample] = f
    return by_sample


def read_realcount_tsv(path):
    records = []
    with open(path, newline="") as handle:
        for line_no, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                raise ValueError(
                    "Expected at least 2 columns in {} at line {}".format(path, line_no)
                )
            kmer = fields[0].strip().upper()
            try:
                count = float(fields[1])
            except ValueError as exc:
                raise ValueError(
                    "Non-numeric count in {} at line {}".format(path, line_no)
                ) from exc
            if count < 0 or not math.isfinite(count):
                raise ValueError(
                    "Invalid negative/non-finite count in {} at line {}".format(
                        path, line_no
                    )
                )
            records.append((kmer, count))
    if not records:
        raise ValueError("Empty realcount TSV: {}".format(path))
    return records


def parse_region_ranges(range_str):
    """Parse 1-based closed ranges like '4742-6000' or '100-500,800-1200' -> list[(s0, e0)]."""
    if not range_str:
        return None
    intervals = []
    for part in range_str.split(","):
        token = part.strip()
        if not token:
            continue
        if "-" not in token:
            raise ValueError(
                "Invalid --gene-body-range token {!r}; expected START-END (1-based closed)".format(
                    token
                )
            )
        lo_s, hi_s = token.split("-", 1)
        lo = int(lo_s.strip())
        hi = int(hi_s.strip())
        if lo < 1 or hi < lo:
            raise ValueError(
                "Invalid --gene-body-range {!r}; require 1 <= START <= END".format(token)
            )
        intervals.append((lo - 1, hi))
    if not intervals:
        raise ValueError("Empty --gene-body-range specification")
    return intervals


def _normalize_region_label(raw):
    val = (raw or "").strip().lower()
    if val in ("", "na", "."):
        return "full"
    if val in ("gene_body", "gene", "cds", "exon", "genebody", "core_gene"):
        return "gene_body"
    if val in ("unit_flank", "flank", "repeat_unit", "unit", "intergenic", "flanking"):
        return "unit_flank"
    return val


def load_target_panel_coords(panel_tsv, region_col="region", gene_body_ranges=None):
    """Return dict kmer -> (anchor_start_0based, anchor_end_0based_excl, gc_percent, region, anchor_id)."""
    coords = {}
    with open(panel_tsv, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or [])
        req = {"kmer", "anchor_start", "anchor_end"}
        if not req.issubset(fields):
            raise ValueError(
                "Target panel TSV {} must contain columns: kmer, anchor_start, anchor_end".format(
                    panel_tsv
                )
            )
        has_region_col = bool(region_col and region_col in fields)
        has_anchor_id = "anchor_id" in fields
        for row in reader:
            kmer = row["kmer"].strip().upper()
            s_raw = row["anchor_start"].strip()
            e_raw = row["anchor_end"].strip()
            if s_raw in ("", "NA") or e_raw in ("", "NA"):
                continue
            s0 = int(s_raw) - 1
            e0 = int(e_raw)
            gc = (
                float(row["gc_percent"])
                if "gc_percent" in row and row["gc_percent"] not in ("", "NA")
                else gc_percent(kmer)
            )
            anchor_id = (
                row["anchor_id"].strip()
                if has_anchor_id and row["anchor_id"] not in ("", "NA")
                else "anchor"
            )
            if gene_body_ranges is not None:
                mid = 0.5 * (s0 + e0)
                in_gene = any(r_s <= mid <= r_e for r_s, r_e in gene_body_ranges)
                region = "gene_body" if in_gene else "unit_flank"
            elif has_region_col:
                region = _normalize_region_label(row.get(region_col, ""))
            else:
                region = "full"
            coords[kmer] = (s0, e0, gc, region, anchor_id)
    if not coords:
        raise ValueError("No anchored k-mers found in {}".format(panel_tsv))
    return coords


def union_span_length(intervals):
    if not intervals:
        return 0
    ordered = sorted(intervals)
    total = 0
    cur_s, cur_e = ordered[0]
    for s, e in ordered[1:]:
        if s <= cur_e:
            if e > cur_e:
                cur_e = e
        else:
            total += cur_e - cur_s
            cur_s, cur_e = s, e
    total += cur_e - cur_s
    return total


def load_anchor_panel_chroms(anchor_panel_tsv):
    """Return dict kmer -> chrom from single_copy_anchors TSV (for aneuploidy QC)."""
    k2chr = {}
    with open(anchor_panel_tsv, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or [])
        chr_col = None
        for cand in ("chrom", "chr", "chromosome", "ref_chr", "anchor_id"):
            if cand in fields:
                chr_col = cand
                break
        if "kmer" not in fields or chr_col is None:
            raise ValueError(
                "Anchor panel TSV {} must contain 'kmer' and a chromosome column (e.g. 'chrom')".format(
                    anchor_panel_tsv
                )
            )
        for row in reader:
            k = row["kmer"].strip().upper()
            ch = row[chr_col].strip()
            if k and ch and ch not in ("NA", "."):
                k2chr[k] = ch
    if not k2chr:
        raise ValueError("No kmer->chrom mappings found in {}".format(anchor_panel_tsv))
    return k2chr


def _nb_logpmf_upto(lam, alpha, kmax, lgamma_tab):
    """Return log P(N = n) for n = 0..kmax under NB(mean=lam, dispersion=alpha), safe at high depth."""
    if lam <= 0.0:
        return [0.0] + [-1e300] * kmax
    if alpha <= 1e-8:
        log_lam = math.log(lam)
        return [n * log_lam - lam - lgamma_tab[n + 1] for n in range(kmax + 1)]
    r = 1.0 / alpha
    log_q = math.log(r / (r + lam))
    log_1mq = math.log(lam / (r + lam))
    lg_r = math.lgamma(r)
    return [
        math.lgamma(r + n) - lg_r - lgamma_tab[n + 1] + r * log_q + n * log_1mq
        for n in range(kmax + 1)
    ]


def _compound_nb_pmf_upto(mu, p2, alpha, kmax, lgamma_tab):
    """Exact PMF of X = sum_{j=1..N} M_j, M_j in {1,2} (P(M=2)=p2), N~NB(mu/(1+p2), alpha)."""
    lam = mu / (1.0 + p2)
    log_pn = _nb_logpmf_upto(lam, alpha, kmax, lgamma_tab)
    if p2 <= 1e-12:
        px = [max(1e-15, math.exp(lp)) if lp > -700.0 else 1e-15 for lp in log_pn]
        tail = max(1e-15, 1.0 - sum(px))
        return px, tail
    p1 = 1.0 - p2
    log_p2 = math.log(p2)
    log_p1 = math.log(max(p1, 1e-300))
    px = [0.0] * (kmax + 1)
    for k in range(kmax + 1):
        s = 0.0
        n_lo = (k + 1) // 2
        for n in range(n_lo, k + 1):
            m2 = k - n
            m1 = n - m2
            if p1 <= 1e-12 and m1 > 0:
                continue
            log_term = (
                log_pn[n]
                + lgamma_tab[n + 1]
                - lgamma_tab[m2 + 1]
                - lgamma_tab[m1 + 1]
                + m2 * log_p2
                + (m1 * log_p1 if m1 > 0 else 0.0)
            )
            if log_term > -700.0:
                s += math.exp(log_term)
        px[k] = max(1e-15, s)
    tail = max(1e-15, 1.0 - sum(px))
    return px, tail


def _detect_aneuploid_chroms(anchor_records, anchor_chroms, tol, min_z, min_anchors):
    """Identify chromosomes deviating significantly from cross-chromosome median depth."""
    if not anchor_chroms:
        return {}, {}
    by_chr = defaultdict(list)
    for kmer, c in anchor_records:
        ch = anchor_chroms.get(kmer)
        if ch:
            by_chr[ch].append(c)
    eligible = {ch: vals for ch, vals in by_chr.items() if len(vals) >= min_anchors}
    if len(eligible) < 3:
        return {}, {}
    chr_means = {ch: sum(vals) / float(len(vals)) for ch, vals in eligible.items()}
    ordered = sorted(chr_means.values())
    mid = len(ordered) // 2
    med = (
        ordered[mid]
        if len(ordered) % 2 == 1
        else 0.5 * (ordered[mid - 1] + ordered[mid])
    )
    if med <= 0.0:
        return {}, {}
    bad = {}
    chr_rel = {}
    for ch, vals in eligible.items():
        m = chr_means[ch]
        rel = m / med
        chr_rel[ch] = rel
        var = (
            sum((x - m) ** 2 for x in vals) / float(len(vals) - 1)
            if len(vals) > 1
            else m
        )
        se = math.sqrt(max(var, 1e-12) / float(len(vals)))
        z = abs(m - med) / max(se, 1e-12)
        if abs(rel - 1.0) > tol and z >= min_z:
            bad[ch] = rel
    # Safety guard: never drop >= half of all chromosomes
    if len(bad) * 2 >= len(eligible):
        return {}, chr_rel
    return bad, chr_rel


def fit_anchor_model(
    anchor_records,
    bin_width,
    shrinkage_n0,
    anchor_chroms=None,
    aneuploid_tol=0.15,
    aneuploid_min_z=4.0,
    aneuploid_min_anchors=50,
    decompose_compound_poisson=True,
):
    aneuploid_chroms, chrom_rel_depths = _detect_aneuploid_chroms(
        anchor_records,
        anchor_chroms,
        aneuploid_tol,
        aneuploid_min_z,
        aneuploid_min_anchors,
    )
    if aneuploid_chroms and anchor_chroms:
        clean_records = [
            (k, c) for k, c in anchor_records if anchor_chroms.get(k) not in aneuploid_chroms
        ]
        if not clean_records:
            clean_records = anchor_records
            aneuploid_chroms = {}
    else:
        clean_records = anchor_records

    n_total = len(anchor_records)
    n = len(clean_records)
    counts = [c for _, c in clean_records]
    total = sum(counts)
    d_glob = total / float(n)
    if d_glob <= 0:
        raise ValueError("Single-copy anchor mean count is 0; cannot normalize depth")

    var_glob = (
        sum((c - d_glob) ** 2 for c in counts) / float(n - 1) if n > 1 else d_glob
    )
    anchor_rse = math.sqrt(var_glob / float(n)) / d_glob

    n_zero = sum(1 for c in counts if c == 0)
    n_eq1 = sum(1 for c in counts if c == 1)
    n_ge2 = sum(1 for c in counts if c >= 2)
    # Only flag -ci2 truncation when singletons are missing despite >=5 expected under Poisson(d_glob).
    # Prevents false positives on normal >=15x-30x -ci1 libraries where count==1 is naturally ~0.
    expected_n_eq1 = float(n) * d_glob * math.exp(-min(d_glob, 700.0))
    ci2_suspect = (
        n_eq1 == 0 and n_ge2 > 0 and n_zero > 0 and expected_n_eq1 >= 5.0
    )

    by_bin = defaultdict(list)
    for kmer, c in clean_records:
        b = gc_bin_index(gc_percent(kmer), bin_width)
        by_bin[b].append(c)

    bin_depth = {}
    bin_stats = []
    for b in sorted(by_bin):
        vals = by_bin[b]
        nb = len(vals)
        raw_mean = sum(vals) / float(nb)
        shrunk = (sum(vals) + shrinkage_n0 * d_glob) / float(nb + shrinkage_n0)
        bin_depth[b] = shrunk
        bin_stats.append(
            {
                "gc_bin": gc_bin_label(b, bin_width),
                "bin_index": b,
                "anchor_count": nb,
                "raw_mean_depth": raw_mean,
                "shrunk_depth": shrunk,
                "rel_to_global": shrunk / d_glob,
            }
        )

    # GC-residual moments + per-GC-bin integer count histograms (scaled for 1x through 30x+ WGS)
    kmax = max(6, min(64, int(round(d_glob + 4.0 * math.sqrt(max(d_glob, 0.5))))))
    bin_hists = {}
    sum_sq = 0.0
    sum_mu = 0.0
    sum_mu2 = 0.0
    tail_total = 0
    for b, vals in by_bin.items():
        mu = bin_depth[b]
        hist = [0] * (kmax + 2)
        for c in vals:
            sum_sq += (c - mu) ** 2
            sum_mu += mu
            sum_mu2 += mu * mu
            ci = int(round(c))
            if ci <= kmax:
                hist[ci] += 1
            else:
                hist[kmax + 1] += 1
                tail_total += 1
        bin_hists[b] = (mu, hist)

    anchor_fano = sum_sq / sum_mu if sum_mu > 0 else 1.0
    alpha_resid = max(0.0, (sum_sq - sum_mu) / sum_mu2) if sum_mu2 > 0 else 0.0
    tail_frac = tail_total / float(n)

    # Profile MLE decomposing residual variance Var(X) = phi * mu + alpha_nb * mu^2
    # where phi = (1 + 3*p2) / (1 + p2) captures R1-R2 overlap / duplicate multiplicity.
    p2_est = 0.0
    phi_est = 1.0
    alpha_nb = alpha_resid
    if (
        decompose_compound_poisson
        and (not ci2_suspect)
        and anchor_fano > 1.001
        and n >= 100
        and tail_frac <= 0.25
    ):
        phi_cap = min(1.95, anchor_fano)
        p2_max = max(0.0, (phi_cap - 1.0) / (3.0 - phi_cap))
        if p2_max > 1e-4:
            lgamma_tab = [0.0] + [math.lgamma(float(i)) for i in range(1, kmax + 2)]

            def eval_p2(p2_val):
                phi_v = (1.0 + 3.0 * p2_val) / (1.0 + p2_val)
                a_v = (
                    max(0.0, (sum_sq - phi_v * sum_mu) / sum_mu2)
                    if sum_mu2 > 0
                    else 0.0
                )
                if a_v < 1e-12:
                    a_v = 0.0
                ll = 0.0
                for mu_b, hist_b in bin_hists.values():
                    px, tail = _compound_nb_pmf_upto(mu_b, p2_val, a_v, kmax, lgamma_tab)
                    for k in range(kmax + 1):
                        if hist_b[k]:
                            ll += hist_b[k] * math.log(px[k])
                    if hist_b[kmax + 1]:
                        ll += hist_b[kmax + 1] * math.log(tail)
                return ll, phi_v, a_v

            best_ll = -1e300
            for i in range(25):
                p2_cand = p2_max * i / 24.0
                ll_v, phi_v, a_v = eval_p2(p2_cand)
                if ll_v > best_ll:
                    best_ll = ll_v
                    p2_est = p2_cand
                    phi_est = phi_v
                    alpha_nb = a_v
            lo = max(0.0, p2_est - p2_max / 20.0)
            hi = min(p2_max, p2_est + p2_max / 20.0)
            for i in range(11):
                p2_cand = lo + (hi - lo) * i / 10.0
                ll_v, phi_v, a_v = eval_p2(p2_cand)
                if ll_v > best_ll:
                    best_ll = ll_v
                    p2_est = p2_cand
                    phi_est = phi_v
                    alpha_nb = a_v

    return {
        "anchor_count": n_total,
        "anchor_kmers_used": n,
        "global_depth": d_glob,
        "global_var": var_glob,
        "anchor_rse": anchor_rse,
        "anchor_zero_frac": n_zero / float(n),
        "ci2_suspect": ci2_suspect,
        "anchor_fano": anchor_fano,
        "alpha_resid": alpha_resid,
        "p2_overlap_est": p2_est,
        "phi_overlap_est": phi_est,
        "alpha_nb": alpha_nb,
        "aneuploid_chroms": aneuploid_chroms,
        "chrom_rel_depths": chrom_rel_depths,
        "bin_depth": bin_depth,
        "bin_stats": bin_stats,
    }


def lookup_gc_depth(bin_idx, anchor_model, use_gc_correction):
    if not use_gc_correction:
        return anchor_model["global_depth"]
    bd = anchor_model["bin_depth"]
    if bin_idx in bd:
        return bd[bin_idx]
    nearest = min(bd.keys(), key=lambda b: abs(b - bin_idx))
    return bd[nearest]


def build_target_blocks(target_records, panel_coords, anchor_model, args):
    """Aggregate target k-mers into non-overlapping spatial blocks (isolated by region & anchor_id)."""
    kmer_exp = []
    block_obs = defaultdict(list)
    block_exp = defaultdict(list)
    block_intervals = defaultdict(list)

    unmatched = 0
    for idx, (kmer, count) in enumerate(target_records):
        gc = gc_percent(kmer)
        b_gc = gc_bin_index(gc, args.gc_bin_width)
        exp1 = lookup_gc_depth(b_gc, anchor_model, not args.no_gc_correction)
        kmer_exp.append((kmer, count, exp1))

        if panel_coords is not None:
            if kmer not in panel_coords:
                unmatched += 1
                continue
            entry = panel_coords[kmer]
            if len(entry) >= 5:
                s0, e0, _, region, anchor_id = entry
            else:
                s0, e0, _ = entry
                region, anchor_id = "full", "anchor"
            block_key = (region, anchor_id, s0 // args.block_size)
            block_obs[block_key].append(count)
            block_exp[block_key].append(exp1)
            block_intervals[block_key].append((s0, e0))
        else:
            # Fallback when no coordinate TSV is supplied: assume dense contiguous spacing
            klen = len(kmer)
            block_key = ("full", "anchor", idx // max(1, args.block_size))
            block_obs[block_key].append(count)
            block_exp[block_key].append(exp1)
            block_intervals[block_key].append((idx, idx + klen))

    blocks = []
    for bkey in sorted(block_obs):
        region, anchor_id, bid = bkey
        obs_vals = block_obs[bkey]
        exp_vals = block_exp[bkey]
        cov_bp = union_span_length(block_intervals[bkey])
        scale = cov_bp / float(args.fragment_span)
        sum_obs = sum(obs_vals)
        sum_exp = sum(exp_vals)
        mean_obs = sum_obs / float(len(obs_vals))
        mean_exp = sum_exp / float(len(exp_vals))
        blocks.append(
            {
                "region": region,
                "anchor_id": anchor_id,
                "block_id": bid,
                "kmer_count": len(obs_vals),
                "covered_bp": cov_bp,
                "sum_obs": sum_obs,
                "sum_exp": sum_exp,
                "eff_obs": mean_obs * scale,
                "eff_lam1": mean_exp * scale,
            }
        )
    return kmer_exp, blocks, unmatched


def _median(vals):
    ordered = sorted(vals)
    m = len(ordered)
    mid = m // 2
    if m % 2 == 1:
        return ordered[mid]
    return 0.5 * (ordered[mid - 1] + ordered[mid])


def filter_outlier_blocks(
    blocks,
    phi=1.0,
    alpha_anchor=0.0,
    low_ratio=0.25,
    high_ratio=2.5,
    min_blocks=8,
    min_exp_frags=6.0,
    min_z=3.0,
    max_mask_frac=0.30,
    bg_error_rate=0.01,
):
    """Mask isolated SNP/InDel/TE drop-out or unannotated repeat-spike blocks at >=5x/10x+.

    Requires sufficient block count (`>= min_blocks`), non-zero median copy (`>= 0.4`),
    sufficient expected fragments per block (`>= min_exp_frags`), extreme ratio
    (`< low_ratio` or `> high_ratio`), AND quasi-NB standardized residual `|Z| >= min_z`
    so low-depth Poisson zero blocks are never truncated.
    """
    if len(blocks) < min_blocks:
        return blocks, [], False
    ratios = [
        b["eff_obs"] / b["eff_lam1"] for b in blocks if b["eff_lam1"] > 0.0
    ]
    if len(ratios) < min_blocks:
        return blocks, [], False
    med_copy = _median(ratios)
    if med_copy < 0.4:
        return blocks, [], False

    scale = max(1.0, float(phi))
    alpha_eff = max(0.0, float(alpha_anchor))
    outlier_indices = set()
    for idx, b in enumerate(blocks):
        lam1 = b["eff_lam1"]
        if lam1 <= 0.0:
            continue
        mu_b = (med_copy + bg_error_rate) * lam1
        if mu_b < min_exp_frags:
            continue
        ratio = b["eff_obs"] / lam1
        rel = ratio / med_copy
        if rel >= low_ratio and rel <= high_ratio:
            continue
        sd_b = math.sqrt(max(scale * mu_b + alpha_eff * mu_b * mu_b, 1e-12))
        z_b = abs(b["eff_obs"] - mu_b) / sd_b
        if z_b >= min_z:
            outlier_indices.add(idx)

    if not outlier_indices:
        return blocks, [], False

    max_allowed = int(math.floor(len(blocks) * max_mask_frac))
    if len(outlier_indices) > max_allowed or (len(blocks) - len(outlier_indices)) < 3:
        # Too many discordant blocks: likely real large-scale structural heterogeneity,
        # do not silently trim; keep all blocks and report heterogeneity flag.
        return blocks, [], True

    kept = [b for i, b in enumerate(blocks) if i not in outlier_indices]
    masked = [b for i, b in enumerate(blocks) if i in outlier_indices]
    return kept, masked, False


def evaluate_region_concordance(
    gene_blocks,
    flank_blocks,
    phi,
    alpha_base,
    bg_error_rate,
    min_gene_eff_frags=5.0,
    diff_tol=0.45,
    min_z=3.0,
):
    """Compare gene_body vs unit_flank copy-number estimates for structural boundary discordance."""
    lam1_g = sum(b["eff_lam1"] for b in gene_blocks)
    obs_g = sum(b["eff_obs"] for b in gene_blocks)
    lam1_f = sum(b["eff_lam1"] for b in flank_blocks)
    obs_f = sum(b["eff_obs"] for b in flank_blocks)

    sum_obs_g = sum(b["sum_obs"] for b in gene_blocks)
    sum_exp_g = sum(b["sum_exp"] for b in gene_blocks)
    sum_obs_f = sum(b["sum_obs"] for b in flank_blocks)
    sum_exp_f = sum(b["sum_exp"] for b in flank_blocks)

    c_gene = sum_obs_g / sum_exp_g if sum_exp_g > 0 else 0.0
    c_flank = sum_obs_f / sum_exp_f if sum_exp_f > 0 else 0.0

    res = {
        "copy_gene": c_gene,
        "copy_flank": c_flank,
        "lam1_gene": lam1_g,
        "lam1_flank": lam1_f,
        "gene_blocks": len(gene_blocks),
        "flank_blocks": len(flank_blocks),
        "z_diff": None,
        "checked": False,
        "low_gene_eff": False,
        "discordant": False,
    }
    if lam1_g < min_gene_eff_frags or lam1_f < min_gene_eff_frags:
        res["low_gene_eff"] = True
        return res

    c_pool = (sum_obs_g + sum_obs_f) / max(sum_exp_g + sum_exp_f, 1e-12)
    c_ref = max(0.5, c_pool)
    scale = max(1.0, float(phi))
    a_eff = max(0.0, float(alpha_base))

    def _region_var(r_blocks, lam_tot):
        var_sum = 0.0
        for b in r_blocks:
            mu = (c_ref + bg_error_rate) * b["eff_lam1"]
            var_sum += scale * mu + a_eff * mu * mu
        return var_sum / max(lam_tot * lam_tot, 1e-12)

    var_g = _region_var(gene_blocks, lam1_g)
    var_f = _region_var(flank_blocks, lam1_f)
    se_diff = math.sqrt(max(var_g + var_f, 1e-12))
    z_diff = abs(c_gene - c_flank) / se_diff

    res["checked"] = True
    res["z_diff"] = z_diff
    res["discordant"] = (abs(c_gene - c_flank) > diff_tol) and (z_diff >= min_z)
    return res


def block_loglik(y, mu, alpha, phi=1.0):
    """Quasi-NB log-likelihood with Var(Y) = phi * mu + alpha * mu^2 (exact NB when phi=1)."""
    if mu <= 0:
        return -1e300 if y > 0 else 0.0
    scale = max(1.0, float(phi))
    ys = y / scale
    mus = mu / scale
    if alpha <= 1e-9:
        return ys * math.log(mus) - mus - math.lgamma(ys + 1.0)
    r = 1.0 / alpha
    return (
        math.lgamma(ys + r)
        - math.lgamma(r)
        - math.lgamma(ys + 1.0)
        + r * math.log(r / (r + mus))
        + ys * math.log(mus / (r + mus))
    )


def estimate_block_dispersion(blocks, copy_est, bg_error_rate, phi=1.0):
    if len(blocks) < 5 or copy_est <= 0.25:
        return 0.0, 1.0
    scale = max(1.0, float(phi))
    excess = 0.0
    denom = 0.0
    chi2 = 0.0
    for b in blocks:
        mu = (copy_est + bg_error_rate) * b["eff_lam1"]
        if mu <= 0:
            continue
        diff = b["eff_obs"] - mu
        base_var = scale * mu
        excess += diff * diff - base_var
        denom += mu * mu
        chi2 += (diff * diff) / base_var
    alpha_blk = max(0.0, excess / denom) if denom > 0 else 0.0
    disp_ratio = chi2 / float(len(blocks) - 1)
    return alpha_blk, disp_ratio


def call_sample_copy(
    sample, anchor_path, target_path, panel_coords, args, anchor_chroms=None
):
    anchor_records = read_realcount_tsv(anchor_path)
    target_records = read_realcount_tsv(target_path)

    anchor_model = fit_anchor_model(
        anchor_records,
        args.gc_bin_width,
        args.gc_shrinkage,
        anchor_chroms=anchor_chroms,
        aneuploid_tol=args.aneuploid_chrom_tol,
        aneuploid_min_z=args.aneuploid_min_z,
        aneuploid_min_anchors=args.aneuploid_min_anchors,
        decompose_compound_poisson=(not args.no_compound_poisson),
    )
    kmer_exp, blocks, unmatched = build_target_blocks(
        target_records, panel_coords, anchor_model, args
    )
    if not blocks:
        raise ValueError(
            "Sample {}: no target k-mers matched panel coordinates".format(sample)
        )

    phi_used = 1.0 if args.dispersion is not None else anchor_model["phi_overlap_est"]
    alpha_anchor_base = (
        args.dispersion
        if args.dispersion is not None
        else (anchor_model["alpha_nb"] + (anchor_model["anchor_rse"] ** 2))
    )

    gene_blocks_raw = [b for b in blocks if b["region"] == "gene_body"]
    flank_blocks_raw = [b for b in blocks if b["region"] == "unit_flank"]
    has_dual_regions = bool(gene_blocks_raw and flank_blocks_raw)
    empty_gene_region = bool(
        (not gene_blocks_raw)
        and flank_blocks_raw
        and getattr(args, "gene_body_range", None)
    )

    def _run_outlier_filter(blk_list):
        if getattr(args, "no_outlier_block_filter", False):
            return blk_list, [], False
        return filter_outlier_blocks(
            blk_list,
            phi=phi_used,
            alpha_anchor=alpha_anchor_base,
            low_ratio=getattr(args, "outlier_block_low_ratio", 0.25),
            high_ratio=getattr(args, "outlier_block_high_ratio", 2.5),
            min_blocks=getattr(args, "outlier_block_min_blocks", 8),
            min_exp_frags=getattr(args, "outlier_block_min_exp", 6.0),
            min_z=getattr(args, "outlier_block_min_z", 3.0),
            max_mask_frac=getattr(args, "outlier_block_max_frac", 0.30),
            bg_error_rate=args.bg_error_rate,
        )

    region_check = None
    high_blk_het = False
    masked_blocks = []
    region_policy = getattr(args, "region_policy", "auto")

    if has_dual_regions:
        gene_kept, gene_masked, gene_het = _run_outlier_filter(gene_blocks_raw)
        flank_kept, flank_masked, flank_het = _run_outlier_filter(flank_blocks_raw)
        region_check = evaluate_region_concordance(
            gene_kept,
            flank_kept,
            phi=phi_used,
            alpha_base=alpha_anchor_base,
            bg_error_rate=args.bg_error_rate,
            min_gene_eff_frags=getattr(args, "min_gene_eff_frags", 5.0),
            diff_tol=getattr(args, "region_discordance_tol", 0.45),
            min_z=getattr(args, "region_discordance_min_z", 3.0),
        )
        if region_policy == "gene_only":
            active_blocks = gene_kept
            masked_blocks = gene_masked
            high_blk_het = gene_het
            call_region_used = "gene_body_only"
        elif region_policy == "auto" and region_check["discordant"]:
            active_blocks = gene_kept
            masked_blocks = gene_masked
            high_blk_het = gene_het
            call_region_used = "gene_body_fallback"
        else:
            active_blocks = gene_kept + flank_kept
            masked_blocks = gene_masked + flank_masked
            high_blk_het = gene_het or flank_het
            call_region_used = "full_unit"
    else:
        active_blocks, masked_blocks, high_blk_het = _run_outlier_filter(blocks)
        if gene_blocks_raw and not flank_blocks_raw:
            call_region_used = "gene_body_only"
        else:
            call_region_used = "full_panel"

    n_target = sum(b["kmer_count"] for b in active_blocks)
    sum_obs = sum(b["sum_obs"] for b in active_blocks)
    sum_exp = sum(b["sum_exp"] for b in active_blocks)
    target_mean = sum_obs / float(n_target)
    gc_matched_depth = sum_exp / float(n_target)
    copy_raw = target_mean / anchor_model["global_depth"]
    copy_gc = sum_obs / sum_exp if sum_exp > 0 else 0.0

    total_cov_bp = sum(b["covered_bp"] for b in active_blocks)
    eff_lam1_total = sum(b["eff_lam1"] for b in active_blocks)
    eff_obs_total = sum(b["eff_obs"] for b in active_blocks)

    alpha_blk, blk_chi2_ratio = estimate_block_dispersion(
        active_blocks, copy_gc, args.bg_error_rate, phi=phi_used
    )
    if args.dispersion is not None:
        alpha_used = args.dispersion
    else:
        # Combine decomposed multiplicative anchor NB dispersion (alpha_nb),
        # anchor baseline RSE^2 uncertainty, and shrunk between-block excess
        # dispersion when significant.
        shrunk_blk = (
            alpha_blk * (len(active_blocks) / float(len(active_blocks) + 20.0))
            if blk_chi2_ratio > 1.3
            else 0.0
        )
        alpha_used = max(anchor_model["alpha_nb"], shrunk_blk) + (
            anchor_model["anchor_rse"] ** 2
        )

    max_c = max(args.max_copy, int(math.ceil(copy_gc)) + 5)
    candidates = list(range(0, max_c + 1))
    logliks = []
    for c in candidates:
        ll = 0.0
        rate_mult = args.bg_error_rate if c == 0 else (float(c) + args.bg_error_rate)
        for b in active_blocks:
            mu = rate_mult * b["eff_lam1"]
            ll += block_loglik(b["eff_obs"], mu, alpha_used, phi=phi_used)
        logliks.append(ll)

    max_ll = max(logliks)
    unnorm = [math.exp(ll - max_ll) for ll in logliks]
    z = sum(unnorm)
    posteriors = [u / z for u in unnorm]

    ranked = sorted(
        zip(candidates, logliks, posteriors), key=lambda x: x[1], reverse=True
    )
    best_c, best_ll, best_post = ranked[0]
    second_c, second_ll, second_post = ranked[1]
    log10_bf = (best_ll - second_ll) / math.log(10.0)

    if best_post >= args.high_posterior:
        conf = "HIGH"
    elif best_post >= args.medium_posterior:
        conf = "MEDIUM"
    else:
        conf = "LOW"

    flags = []
    if anchor_model["ci2_suspect"]:
        flags.append("ci2_suspect")
    if anchor_model["aneuploid_chroms"]:
        aneu_str = ",".join(
            "{}:{:.2f}".format(ch, rel)
            for ch, rel in sorted(anchor_model["aneuploid_chroms"].items())
        )
        flags.append("aneuploid_chroms={}".format(aneu_str))
    if anchor_model["anchor_rse"] > 0.05:
        flags.append("noisy_anchor_baseline")
    if eff_lam1_total < 10.0:
        flags.append("low_eff_fragments")
    if masked_blocks:
        flags.append("outlier_blocks_masked={}".format(len(masked_blocks)))
    if high_blk_het:
        flags.append("high_block_heterogeneity")
    if empty_gene_region:
        flags.append("empty_gene_body_region")
    if region_check is not None:
        if region_check["low_gene_eff"]:
            flags.append("low_gene_eff_for_region_check")
        if region_check["discordant"]:
            flags.append(
                "unit_boundary_discordant(gene={:.2f},flank={:.2f},z={:.2f})".format(
                    region_check["copy_gene"],
                    region_check["copy_flank"],
                    region_check["z_diff"],
                )
            )
            if call_region_used == "gene_body_fallback":
                flags.append("gene_body_fallback")
    if unmatched > 0:
        flags.append("unmatched_target_kmers={}".format(unmatched))
    flag_str = ";".join(flags) if flags else "ok"

    summary_row = {
        "sample": sample,
        "anchor_kmers": anchor_model["anchor_count"],
        "anchor_kmers_used": anchor_model["anchor_kmers_used"],
        "global_single_copy_depth": "{:.6g}".format(anchor_model["global_depth"]),
        "anchor_rse": "{:.5g}".format(anchor_model["anchor_rse"]),
        "gc_matched_single_copy_depth": "{:.6g}".format(gc_matched_depth),
        "target_kmers": n_target,
        "target_blocks": len(active_blocks),
        "target_blocks_masked": len(masked_blocks),
        "target_covered_bp": total_cov_bp,
        "target_mean_count": "{:.6g}".format(target_mean),
        "eff_fragments_per_copy": "{:.5g}".format(eff_lam1_total),
        "eff_fragments_obs": "{:.5g}".format(eff_obs_total),
        "anchor_fano": "{:.5g}".format(anchor_model["anchor_fano"]),
        "phi_overlap_est": "{:.5g}".format(phi_used),
        "alpha_anchor_resid": "{:.5g}".format(anchor_model["alpha_resid"]),
        "alpha_anchor_nb": "{:.5g}".format(anchor_model["alpha_nb"]),
        "alpha_used": "{:.5g}".format(alpha_used),
        "copy_estimate_raw": "{:.6g}".format(copy_raw),
        "copy_estimate_gc": "{:.6g}".format(copy_gc),
        "call_region_used": call_region_used,
        "gene_body_blocks": region_check["gene_blocks"] if region_check else "NA",
        "gene_body_eff_frags": (
            "{:.5g}".format(region_check["lam1_gene"]) if region_check else "NA"
        ),
        "copy_estimate_gene": (
            "{:.6g}".format(region_check["copy_gene"]) if region_check else "NA"
        ),
        "copy_estimate_flank": (
            "{:.6g}".format(region_check["copy_flank"]) if region_check else "NA"
        ),
        "region_diff_z": (
            "{:.4f}".format(region_check["z_diff"])
            if (region_check and region_check["z_diff"] is not None)
            else "NA"
        ),
        "copy_call": best_c,
        "posterior_prob": "{:.6f}".format(best_post),
        "second_best_copy": second_c,
        "second_posterior_prob": "{:.6f}".format(second_post),
        "log10_bayes_factor": "{:.4f}".format(log10_bf),
        "call_confidence": conf,
        "qc_flags": flag_str,
    }
    post_rows = [
        {
            "sample": sample,
            "copy": c,
            "loglik": "{:.6f}".format(ll),
            "posterior": "{:.8g}".format(p),
        }
        for c, ll, p in zip(candidates, logliks, posteriors)
    ]
    gc_rows = [dict(sample=sample, **st) for st in anchor_model["bin_stats"]]
    return summary_row, post_rows, gc_rows


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--anchor-counts",
        nargs="+",
        required=True,
        help="Single-copy anchor *.realcount.tsv file(s) or directory(ies).",
    )
    p.add_argument(
        "--target-counts",
        nargs="+",
        required=True,
        help="Target panel *.realcount.tsv file(s) or directory(ies).",
    )
    p.add_argument(
        "--target-panel",
        help=(
            "Target panel TSV with kmer, anchor_start, anchor_end columns "
            "(from filter_target_specific_kmers.py) for spatial block aggregation."
        ),
    )
    p.add_argument(
        "--block-size",
        type=int,
        default=500,
        help="Non-overlapping spatial block width in bp along target anchor (default: 500).",
    )
    p.add_argument(
        "--fragment-span",
        type=float,
        default=300.0,
        help=(
            "Effective genomic span (bp) per independent fragment (default: 300 for PE150; "
            "use 150 for SE150)."
        ),
    )
    p.add_argument(
        "--gc-bin-width",
        type=float,
        default=5.0,
        help="GC%% bin width for single-copy depth normalization (default: 5.0).",
    )
    p.add_argument(
        "--gc-shrinkage",
        type=float,
        default=50.0,
        help="Empirical Bayes pseudocount (anchors) shrinking sparse GC bins toward global depth (default: 50).",
    )
    p.add_argument(
        "--no-gc-correction",
        action="store_true",
        help="Disable GC-bin normalization and use global single-copy depth.",
    )
    p.add_argument(
        "--bg-error-rate",
        type=float,
        default=0.01,
        help="Relative background error rate for C=0 model (default: 0.01 = 1%% of 1-copy depth).",
    )
    p.add_argument(
        "--max-copy",
        type=int,
        default=10,
        help="Minimum upper integer copy candidate evaluated (default: 10).",
    )
    p.add_argument(
        "--anchor-panel",
        help=(
            "Optional single-copy anchor metadata TSV (with kmer, chrom columns, e.g. from "
            "build_single_copy_anchors.py). Enables automatic detection and exclusion of "
            "aneuploid / large-SV chromosomes from the single-copy baseline."
        ),
    )
    p.add_argument(
        "--aneuploid-chrom-tol",
        type=float,
        default=0.15,
        help="Relative chromosome depth deviation from cross-chromosome median to flag as aneuploid (default: 0.15).",
    )
    p.add_argument(
        "--aneuploid-min-z",
        type=float,
        default=4.0,
        help="Minimum |Z| significance for flagging an aneuploid chromosome (default: 4.0).",
    )
    p.add_argument(
        "--aneuploid-min-anchors",
        type=int,
        default=50,
        help="Minimum anchors per chromosome to evaluate for aneuploidy (default: 50).",
    )
    p.add_argument(
        "--no-compound-poisson",
        action="store_true",
        help="Disable Compound-Poisson R1-R2 overlap decomposition (revert to pure NB phi=1).",
    )
    p.add_argument(
        "--gene-body-range",
        default=None,
        help=(
            "Optional 1-based closed coordinate range(s) along the target anchor defining "
            "the core gene body (e.g. '4742-6000' or '100-500,800-1200'). k-mers inside "
            "are labeled 'gene_body' and outside 'unit_flank' for dual-region boundary "
            "concordance checking. Overrides --region-col when supplied."
        ),
    )
    p.add_argument(
        "--region-col",
        default="region",
        help=(
            "Optional column name in --target-panel TSV labeling k-mers as 'gene_body' "
            "vs 'unit_flank' (default: 'region'). Ignored if absent."
        ),
    )
    p.add_argument(
        "--region-policy",
        choices=("auto", "gene_only", "full_only"),
        default="auto",
        help=(
            "Dual-region calling policy when both gene_body and unit_flank exist: "
            "'auto' merges when concordant and falls back to gene_body on significant "
            "boundary discordance (default); 'gene_only' always calls from gene_body; "
            "'full_only' always merges while still flagging discordance in qc_flags."
        ),
    )
    p.add_argument(
        "--min-gene-eff-frags",
        type=float,
        default=5.0,
        help=(
            "Minimum effective fragments per copy in gene_body (and unit_flank) required "
            "to run dual-region concordance check / fallback (default: 5.0; keeps low-depth "
            "1x short genes merged)."
        ),
    )
    p.add_argument(
        "--region-discordance-tol",
        type=float,
        default=0.45,
        help="Minimum |copy_gene - copy_flank| difference to flag unit_boundary_discordant (default: 0.45).",
    )
    p.add_argument(
        "--region-discordance-min-z",
        type=float,
        default=3.0,
        help="Minimum |Z| significance to flag unit_boundary_discordant (default: 3.0).",
    )
    p.add_argument(
        "--no-outlier-block-filter",
        action="store_true",
        help="Disable high-depth outlier-block masking for isolated SNP/TE drop-out or repeat-spike blocks.",
    )
    p.add_argument(
        "--outlier-block-min-blocks",
        type=int,
        default=8,
        help="Minimum spatial blocks required in a region before outlier-block masking can run (default: 8).",
    )
    p.add_argument(
        "--outlier-block-min-exp",
        type=float,
        default=6.0,
        help="Minimum expected effective fragments in a block to evaluate as an outlier (default: 6.0).",
    )
    p.add_argument(
        "--outlier-block-low-ratio",
        type=float,
        default=0.25,
        help="Relative block copy ratio below median to flag as drop-out outlier (default: 0.25).",
    )
    p.add_argument(
        "--outlier-block-high-ratio",
        type=float,
        default=2.5,
        help="Relative block copy ratio above median to flag as repeat-spike outlier (default: 2.5).",
    )
    p.add_argument(
        "--outlier-block-min-z",
        type=float,
        default=3.0,
        help="Minimum quasi-NB |Z| residual to mask an outlier block (default: 3.0).",
    )
    p.add_argument(
        "--outlier-block-max-frac",
        type=float,
        default=0.30,
        help="Maximum fraction of blocks allowed to be masked before flagging high_block_heterogeneity (default: 0.30).",
    )
    p.add_argument(
        "--dispersion",
        type=float,
        default=None,
        help="Fixed NB dispersion alpha=1/r (disables auto phi/alpha estimation).",
    )
    p.add_argument("--high-posterior", type=float, default=0.95)
    p.add_argument("--medium-posterior", type=float, default=0.80)
    p.add_argument("-o", "--out", help="Output summary TSV path (default: stdout).")
    p.add_argument(
        "--posterior-out",
        help="Optional output TSV with per-sample full copy-number posterior distribution.",
    )
    p.add_argument(
        "--gc-profile-out",
        help="Optional output TSV with per-sample GC-binned single-copy depth profile.",
    )
    return p.parse_args(argv)


def write_tsv(path_or_stdout, fieldnames, rows):
    if path_or_stdout is None:
        w = csv.DictWriter(sys.stdout, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    else:
        out_path = Path(path_or_stdout)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def main(argv=None):
    args = parse_args(argv)
    if args.block_size < 1 or args.fragment_span <= 0:
        raise SystemExit("ERROR: --block-size and --fragment-span must be positive")
    if args.bg_error_rate <= 0:
        raise SystemExit("ERROR: --bg-error-rate must be > 0")

    anchors_by_sample = expand_realcount_inputs(args.anchor_counts)
    targets_by_sample = expand_realcount_inputs(args.target_counts)
    gene_body_ranges = (
        parse_region_ranges(args.gene_body_range) if args.gene_body_range else None
    )
    if gene_body_ranges is not None and not args.target_panel:
        raise SystemExit("ERROR: --gene-body-range requires --target-panel")
    panel_coords = (
        load_target_panel_coords(
            args.target_panel,
            region_col=args.region_col,
            gene_body_ranges=gene_body_ranges,
        )
        if args.target_panel
        else None
    )
    anchor_chroms = (
        load_anchor_panel_chroms(args.anchor_panel) if args.anchor_panel else None
    )

    shared_samples = sorted(set(anchors_by_sample) & set(targets_by_sample))
    if not shared_samples:
        raise SystemExit(
            "ERROR: no matching sample names between --anchor-counts and --target-counts"
        )
    missing_anchors = sorted(set(targets_by_sample) - set(anchors_by_sample))
    for s in missing_anchors:
        sys.stderr.write("WARNING: skipped target sample without anchor counts: {}\n".format(s))

    summary_rows, all_post_rows, all_gc_rows = [], [], []
    for sample in shared_samples:
        srow, prows, grows = call_sample_copy(
            sample,
            anchors_by_sample[sample],
            targets_by_sample[sample],
            panel_coords,
            args,
            anchor_chroms=anchor_chroms,
        )
        summary_rows.append(srow)
        all_post_rows.extend(prows)
        all_gc_rows.extend(grows)

    summary_fields = [
        "sample",
        "anchor_kmers",
        "anchor_kmers_used",
        "global_single_copy_depth",
        "anchor_rse",
        "gc_matched_single_copy_depth",
        "target_kmers",
        "target_blocks",
        "target_blocks_masked",
        "target_covered_bp",
        "target_mean_count",
        "eff_fragments_per_copy",
        "eff_fragments_obs",
        "anchor_fano",
        "phi_overlap_est",
        "alpha_anchor_resid",
        "alpha_anchor_nb",
        "alpha_used",
        "copy_estimate_raw",
        "copy_estimate_gc",
        "call_region_used",
        "gene_body_blocks",
        "gene_body_eff_frags",
        "copy_estimate_gene",
        "copy_estimate_flank",
        "region_diff_z",
        "copy_call",
        "posterior_prob",
        "second_best_copy",
        "second_posterior_prob",
        "log10_bayes_factor",
        "call_confidence",
        "qc_flags",
    ]
    write_tsv(args.out, summary_fields, summary_rows)
    if args.out:
        sys.stderr.write(
            "Wrote {} copy-number estimates to {}\n".format(
                len(summary_rows), args.out
            )
        )
    if args.posterior_out:
        write_tsv(
            args.posterior_out,
            ["sample", "copy", "loglik", "posterior"],
            all_post_rows,
        )
    if args.gc_profile_out:
        write_tsv(
            args.gc_profile_out,
            [
                "sample",
                "gc_bin",
                "bin_index",
                "anchor_count",
                "raw_mean_depth",
                "shrunk_depth",
                "rel_to_global",
            ],
            all_gc_rows,
        )


if __name__ == "__main__":
    main()
