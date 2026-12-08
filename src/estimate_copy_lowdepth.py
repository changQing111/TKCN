#!/usr/bin/env python3
"""GC-corrected, block-level Bayesian copy-number estimation for low-depth (~1x) WGS.

Uses a genome-wide sparse single-copy anchor panel (e.g. from
`src/build_single_copy_anchors.py`) to estimate a GC-stratified single-copy
k-mer depth curve and library overdispersion, then aggregates target-panel
k-mers into non-overlapping spatial blocks (matching paired-end fragment span)
to compute calibrated discrete posterior probabilities P(C = c | data) over
c in {0, 1, ..., C_max}, including an explicit non-zero background error floor
for C = 0. Standard library only (Python 3.6+).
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


def load_target_panel_coords(panel_tsv):
    """Return dict kmer -> (anchor_start_0based, anchor_end_0based_excl, gc_percent)."""
    coords = {}
    with open(panel_tsv, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        req = {"kmer", "anchor_start", "anchor_end"}
        if not req.issubset(set(reader.fieldnames or [])):
            raise ValueError(
                "Target panel TSV {} must contain columns: kmer, anchor_start, anchor_end".format(
                    panel_tsv
                )
            )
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
            coords[kmer] = (s0, e0, gc)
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


def fit_anchor_model(anchor_records, bin_width, shrinkage_n0):
    n = len(anchor_records)
    counts = [c for _, c in anchor_records]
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
    ci2_suspect = (n_eq1 == 0 and n_ge2 > 0 and n_zero > 0)

    by_bin = defaultdict(list)
    for kmer, c in anchor_records:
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

    # Residual overdispersion alpha = 1/r after removing GC-bin mean
    excess = 0.0
    denom = 0.0
    for kmer, c in anchor_records:
        mu = bin_depth[gc_bin_index(gc_percent(kmer), bin_width)]
        excess += (c - mu) ** 2 - mu
        denom += mu * mu
    alpha_resid = max(0.0, excess / denom) if denom > 0 else 0.0

    return {
        "anchor_count": n,
        "global_depth": d_glob,
        "global_var": var_glob,
        "anchor_rse": anchor_rse,
        "anchor_zero_frac": n_zero / float(n),
        "ci2_suspect": ci2_suspect,
        "alpha_resid": alpha_resid,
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
    """Aggregate target k-mers into non-overlapping spatial blocks."""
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
            s0, e0, _ = panel_coords[kmer]
            block_id = s0 // args.block_size
            block_obs[block_id].append(count)
            block_exp[block_id].append(exp1)
            block_intervals[block_id].append((s0, e0))
        else:
            # Fallback when no coordinate TSV is supplied: assume dense contiguous spacing
            klen = len(kmer)
            block_id = idx // max(1, args.block_size)
            block_obs[block_id].append(count)
            block_exp[block_id].append(exp1)
            block_intervals[block_id].append((idx, idx + klen))

    blocks = []
    for bid in sorted(block_obs):
        obs_vals = block_obs[bid]
        exp_vals = block_exp[bid]
        cov_bp = union_span_length(block_intervals[bid])
        scale = cov_bp / float(args.fragment_span)
        mean_obs = sum(obs_vals) / float(len(obs_vals))
        mean_exp = sum(exp_vals) / float(len(exp_vals))
        blocks.append(
            {
                "block_id": bid,
                "kmer_count": len(obs_vals),
                "covered_bp": cov_bp,
                "eff_obs": mean_obs * scale,
                "eff_lam1": mean_exp * scale,
            }
        )
    return kmer_exp, blocks, unmatched


def block_loglik(y, mu, alpha):
    if mu <= 0:
        return -1e300 if y > 0 else 0.0
    if alpha <= 1e-9:
        return y * math.log(mu) - mu - math.lgamma(y + 1.0)
    r = 1.0 / alpha
    return (
        math.lgamma(y + r)
        - math.lgamma(r)
        - math.lgamma(y + 1.0)
        + r * math.log(r / (r + mu))
        + y * math.log(mu / (r + mu))
    )


def estimate_block_dispersion(blocks, copy_est, bg_error_rate):
    if len(blocks) < 5 or copy_est <= 0.25:
        return 0.0, 1.0
    excess = 0.0
    denom = 0.0
    chi2 = 0.0
    for b in blocks:
        mu = (copy_est + bg_error_rate) * b["eff_lam1"]
        if mu <= 0:
            continue
        diff = b["eff_obs"] - mu
        excess += diff * diff - mu
        denom += mu * mu
        chi2 += (diff * diff) / mu
    alpha_blk = max(0.0, excess / denom) if denom > 0 else 0.0
    disp_ratio = chi2 / float(len(blocks) - 1)
    return alpha_blk, disp_ratio


def call_sample_copy(sample, anchor_path, target_path, panel_coords, args):
    anchor_records = read_realcount_tsv(anchor_path)
    target_records = read_realcount_tsv(target_path)

    anchor_model = fit_anchor_model(
        anchor_records, args.gc_bin_width, args.gc_shrinkage
    )
    kmer_exp, blocks, unmatched = build_target_blocks(
        target_records, panel_coords, anchor_model, args
    )
    if not blocks:
        raise ValueError(
            "Sample {}: no target k-mers matched panel coordinates".format(sample)
        )

    n_target = len(kmer_exp)
    sum_obs = sum(c for _, c, _ in kmer_exp)
    sum_exp = sum(e for _, _, e in kmer_exp)
    target_mean = sum_obs / float(n_target)
    gc_matched_depth = sum_exp / float(n_target)
    copy_raw = target_mean / anchor_model["global_depth"]
    copy_gc = sum_obs / sum_exp if sum_exp > 0 else 0.0

    total_cov_bp = sum(b["covered_bp"] for b in blocks)
    eff_lam1_total = sum(b["eff_lam1"] for b in blocks)
    eff_obs_total = sum(b["eff_obs"] for b in blocks)

    alpha_blk, blk_chi2_ratio = estimate_block_dispersion(
        blocks, copy_gc, args.bg_error_rate
    )
    if args.dispersion is not None:
        alpha_used = args.dispersion
    else:
        # Combine independent anchor residual overdispersion, anchor baseline
        # RSE^2 uncertainty, and shrunk between-block excess dispersion when
        # significant (protects against overconfident posteriors if fragment
        # correlation or locus-specific variants inflate block variance).
        shrunk_blk = (
            alpha_blk * (len(blocks) / float(len(blocks) + 20.0))
            if blk_chi2_ratio > 1.3
            else 0.0
        )
        alpha_used = max(anchor_model["alpha_resid"], shrunk_blk) + (
            anchor_model["anchor_rse"] ** 2
        )

    max_c = max(args.max_copy, int(math.ceil(copy_gc)) + 5)
    candidates = list(range(0, max_c + 1))
    logliks = []
    for c in candidates:
        ll = 0.0
        rate_mult = args.bg_error_rate if c == 0 else (float(c) + args.bg_error_rate)
        for b in blocks:
            mu = rate_mult * b["eff_lam1"]
            ll += block_loglik(b["eff_obs"], mu, alpha_used)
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
    if anchor_model["anchor_rse"] > 0.05:
        flags.append("noisy_anchor_baseline")
    if eff_lam1_total < 10.0:
        flags.append("low_eff_fragments")
    if unmatched > 0:
        flags.append("unmatched_target_kmers={}".format(unmatched))
    flag_str = ",".join(flags) if flags else "ok"

    summary_row = {
        "sample": sample,
        "anchor_kmers": anchor_model["anchor_count"],
        "global_single_copy_depth": "{:.6g}".format(anchor_model["global_depth"]),
        "anchor_rse": "{:.5g}".format(anchor_model["anchor_rse"]),
        "gc_matched_single_copy_depth": "{:.6g}".format(gc_matched_depth),
        "target_kmers": n_target,
        "target_blocks": len(blocks),
        "target_covered_bp": total_cov_bp,
        "target_mean_count": "{:.6g}".format(target_mean),
        "eff_fragments_per_copy": "{:.5g}".format(eff_lam1_total),
        "eff_fragments_obs": "{:.5g}".format(eff_obs_total),
        "alpha_anchor_resid": "{:.5g}".format(anchor_model["alpha_resid"]),
        "alpha_used": "{:.5g}".format(alpha_used),
        "copy_estimate_raw": "{:.6g}".format(copy_raw),
        "copy_estimate_gc": "{:.6g}".format(copy_gc),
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
        "--dispersion",
        type=float,
        default=None,
        help="Fixed NB dispersion alpha=1/r (default: auto-estimated from anchors and blocks).",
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
    panel_coords = (
        load_target_panel_coords(args.target_panel) if args.target_panel else None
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
        )
        summary_rows.append(srow)
        all_post_rows.extend(prows)
        all_gc_rows.extend(grows)

    summary_fields = [
        "sample",
        "anchor_kmers",
        "global_single_copy_depth",
        "anchor_rse",
        "gc_matched_single_copy_depth",
        "target_kmers",
        "target_blocks",
        "target_covered_bp",
        "target_mean_count",
        "eff_fragments_per_copy",
        "eff_fragments_obs",
        "alpha_anchor_resid",
        "alpha_used",
        "copy_estimate_raw",
        "copy_estimate_gc",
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
            "Wrote {} low-depth copy estimates to {}\n".format(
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
