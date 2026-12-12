#!/usr/bin/env python3
"""Identify and extract conserved full repeat units across a pan-genome.

Given per-accession reference genomes (`--references`, same format as
`bowtie_shared_specific.py`) and candidate gene-body coordinates
(`--gene-regions`, same format as `target_regions.tsv`), this script:

  1. Extracts flanking windows around every candidate gene copy via FASTA `.fai`
     random access (pure Python 3.6+ standard library, no external aligner needed)
     and automatically normalizes copy strand orientation.
  2. Within each multi-copy genome, detects native repeat-unit boundaries via
     banded collinear k-mer chaining + base-level X-drop polishing (using the
     leftmost/rightmost tandem copy pairs to pinpoint exact tandem breakpoints
     without period wrap-around).
  3. Projects the minimal conserved repeat-unit template across ALL pan-genome
     copies (multi-copy tandem haplotypes of varying periods, single-copy
     accessions, and distant dispersed copies), guaranteeing non-overlapping
     coordinates for adjacent tandem units.
  4. Emits ready-to-use outputs for every downstream TKCN step:
       - `split_fasta/<copy_id>.fasta`   -> `src/shared_kmers_memory.py --input-dir`
       - `target_regions.tsv`            -> `src/bowtie_shared_specific.py --regions`
       - `anchor_unit.fasta`             -> `src/filter_target_specific_kmers.py --anchor-fasta`
       - `recommended_gene_body_range`   -> `src/estimate_copy_lowdepth.py --gene-body-range`
       - `repeat_units.tsv`, `native_units.tsv`, `summary.json`
"""
import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import sys


COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def load_fai(fasta_path):
    """Load FASTA `.fai` index into dict: chrom -> (length, offset, line_bases, line_bytes)."""
    fai_path = Path(str(fasta_path) + ".fai")
    if not fai_path.is_file():
        return None
    idx = {}
    with fai_path.open("r") as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 5:
                continue
            idx[parts[0]] = (
                int(parts[1]),
                int(parts[2]),
                int(parts[3]),
                int(parts[4]),
            )
    return idx


def fetch_subseq_fai(fasta_path, fai_index, chrom, start_1based, end_1based):
    """Fetch 1-based closed [start_1based, end_1based] subsequence using `.fai` binary seek."""
    if chrom not in fai_index:
        raise KeyError("Sequence {!r} not found in {}.fai".format(chrom, fasta_path))
    seq_len, offset, line_bases, line_bytes = fai_index[chrom]
    s0 = max(0, start_1based - 1)
    e0 = min(seq_len, end_1based)
    if e0 <= s0:
        return ""
    start_line = s0 // line_bases
    start_col = s0 % line_bases
    end_line = (e0 - 1) // line_bases
    end_col = (e0 - 1) % line_bases
    byte_start = offset + start_line * line_bytes + start_col
    byte_end = offset + end_line * line_bytes + end_col + 1
    with open(str(fasta_path), "rb") as fh:
        fh.seek(byte_start)
        raw = fh.read(byte_end - byte_start)
    return raw.decode("ascii").replace("\n", "").replace("\r", "").upper()


def load_fasta_dict(fasta_path):
    """Fallback full FASTA reader when `.fai` is absent (for small/test genomes)."""
    seqs = {}
    name = None
    parts = []
    with open(str(fasta_path), "r") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        seqs[name] = "".join(parts).upper()
    return seqs


class GenomeReader:
    """Random-access genome sequence fetcher using `.fai` when available, else in-memory."""

    def __init__(self, fasta_path):
        self.fasta_path = Path(fasta_path)
        self.fai = load_fai(self.fasta_path)
        self._mem = None
        if self.fai is None:
            self._mem = load_fasta_dict(self.fasta_path)

    def chrom_length(self, chrom):
        if self.fai is not None:
            if chrom not in self.fai:
                raise KeyError("Sequence {!r} not found in {}.fai".format(chrom, self.fasta_path))
            return self.fai[chrom][0]
        if chrom not in self._mem:
            raise KeyError("Sequence {!r} not found in {}".format(chrom, self.fasta_path))
        return len(self._mem[chrom])

    def fetch(self, chrom, start_1based, end_1based):
        if self.fai is not None:
            return fetch_subseq_fai(self.fasta_path, self.fai, chrom, start_1based, end_1based)
        seq = self._mem[chrom]
        s0 = max(0, start_1based - 1)
        e0 = min(len(seq), end_1based)
        return seq[s0:e0] if e0 > s0 else ""


def load_references(ref_tsv):
    """Load `references.tsv` -> dict genome_id -> Path(fasta)."""
    ref_path = Path(ref_tsv)
    base_dir = ref_path.parent
    refs = {}
    with ref_path.open("r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        req = {"genome_id", "fasta"}
        if not req.issubset(set(reader.fieldnames or [])):
            raise ValueError(
                "References TSV {} must contain columns: genome_id, fasta".format(ref_tsv)
            )
        for row in reader:
            gid = row["genome_id"].strip()
            fp = Path(row["fasta"].strip())
            if not fp.is_absolute():
                fp = (base_dir / fp).resolve()
            if not fp.is_file():
                raise FileNotFoundError("Reference FASTA not found for {}: {}".format(gid, fp))
            refs[gid] = fp
    if not refs:
        raise ValueError("No reference genomes found in {}".format(ref_tsv))
    return refs


def load_gene_regions(regions_tsv, target_id=None):
    """Load gene-body regions from `target_regions.tsv` format.

    Required columns: `genome_id`, `reference_name`, `start`, `end`.
    Optional columns: `target_id`, `coordinate_system` (default 1-based-closed), `strand`.
    """
    rows = []
    targets_seen = set()
    with open(str(regions_tsv), "r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = set(reader.fieldnames or [])
        req = {"genome_id", "reference_name", "start", "end"}
        if not req.issubset(fields):
            raise ValueError(
                "Gene regions TSV {} must contain columns: genome_id, reference_name, start, end".format(
                    regions_tsv
                )
            )
        for row in reader:
            tid = (row.get("target_id") or "").strip() if "target_id" in fields else ""
            if target_id and tid and tid != target_id:
                continue
            if tid:
                targets_seen.add(tid)
            gid = row["genome_id"].strip()
            chrom = row["reference_name"].strip()
            s = int(row["start"].strip())
            e = int(row["end"].strip())
            csys = (
                row["coordinate_system"].strip().lower()
                if "coordinate_system" in fields and row["coordinate_system"].strip()
                else "1-based-closed"
            )
            if csys in ("0-based-half-open", "bed", "0-based"):
                s1, e1 = s + 1, e
            elif csys in ("1-based-closed", "1-based", "gff"):
                s1, e1 = s, e
            else:
                raise ValueError("Unsupported coordinate_system {!r}".format(csys))
            if s1 < 1 or e1 < s1:
                raise ValueError(
                    "Invalid interval {}:{}-{} in {}".format(chrom, s1, e1, regions_tsv)
                )
            strand = None
            if "strand" in fields:
                st = (row["strand"] or "").strip()
                if st in ("+", "-"):
                    strand = st
            rows.append(
                {
                    "target_id": tid,
                    "genome_id": gid,
                    "reference_name": chrom,
                    "gene_start": s1,
                    "gene_end": e1,
                    "strand": strand,
                }
            )
    if not rows:
        raise ValueError("No gene regions loaded from {}".format(regions_tsv))
    if not target_id:
        if len(targets_seen) > 1:
            raise ValueError(
                "Multiple target_id values found ({}); specify --target-id".format(
                    ", ".join(sorted(targets_seen))
                )
            )
        resolved_tid = next(iter(targets_seen)) if targets_seen else "target"
    else:
        resolved_tid = target_id
    return resolved_tid, rows


def _kmer_set(seq, k=15):
    s = set()
    if len(seq) < k:
        return s
    for i in range(0, len(seq) - k + 1, 2):
        w = seq[i : i + k]
        if "N" not in w:
            s.add(w)
    return s


def infer_strand(seq, ref_fwd_kmers, k=15):
    fwd_hits = len(_kmer_set(seq, k) & ref_fwd_kmers)
    rev_hits = len(_kmer_set(revcomp(seq), k) & ref_fwd_kmers)
    return "+" if fwd_hits >= rev_hits else "-"


def extend_collinear(
    sA,
    sB,
    seed_k=21,
    seed_step=5,
    block_bp=250,
    min_cluster_seeds=4,
    diag_bin_bp=10,
    max_gap=2500,
    max_drift=3000,
    max_seed_occ=4,
    xdrop=12,
):
    """Extend a collinear alignment rightward from index 0 in sA and sB.

    Returns (end_a, end_b, anchor_count) where end_a and end_b are exact 0-based
    exclusive matched lengths from position 0.
    """
    len_a = len(sA)
    len_b = len(sB)
    if len_a == 0 or len_b == 0:
        return 0, 0, 0

    def _xdrop_polish(start_a, start_b):
        best_score = 0
        score = 0
        best_a = start_a
        best_b = start_b
        ia = start_a
        ib = start_b
        while ia < len_a and ib < len_b:
            ca = sA[ia]
            cb = sB[ib]
            if ca == cb and ca != "N":
                score += 1
                if score > best_score:
                    best_score = score
                    best_a = ia + 1
                    best_b = ib + 1
            else:
                score -= 4
                if best_score - score >= xdrop:
                    break
            ia += 1
            ib += 1
        return best_a, best_b

    if len_a < seed_k or len_b < seed_k:
        ea, eb = _xdrop_polish(0, 0)
        return ea, eb, 0

    # Index 1-bp k-mers in sB, dropping high-copy repeats (> max_seed_occ)
    b_idx = defaultdict(list)
    for j in range(len_b - seed_k + 1):
        w = sB[j : j + seed_k]
        if "N" in w:
            continue
        lst = b_idx[w]
        if len(lst) <= max_seed_occ:
            lst.append(j)
    # Remove saturated repeat keys
    b_idx = {w: lst for w, lst in b_idx.items() if len(lst) <= max_seed_occ}

    cur_a = 0
    cur_b = 0
    cur_diag = 0
    total_anchors = 0

    blk_start = 0
    while blk_start < len_a - seed_k + 1:
        if blk_start - cur_a > max_gap:
            break
        blk_end = min(len_a - seed_k + 1, blk_start + block_bp)
        # Collect candidate seed hits in this block satisfying monotonicity + drift bounds
        hits = []
        for a in range(blk_start, blk_end, seed_step):
            w = sA[a : a + seed_k]
            blist = b_idx.get(w)
            if not blist:
                continue
            for b in blist:
                if b < cur_b - seed_k:
                    continue
                if b - cur_b > max_gap + max_drift:
                    continue
                diag = b - a
                if abs(diag - cur_diag) <= max_drift:
                    hits.append((a, b, diag))

        if len(hits) >= min_cluster_seeds:
            # Find dominant diagonal cluster (bin width = diag_bin_bp, merging adjacent bins)
            bin_counts = defaultdict(list)
            for h in hits:
                bin_counts[h[2] // diag_bin_bp].append(h)
            best_cluster = []
            for dbin in bin_counts:
                cand = (
                    bin_counts.get(dbin - 1, [])
                    + bin_counts[dbin]
                    + bin_counts.get(dbin + 1, [])
                )
                if len(cand) > len(best_cluster):
                    best_cluster = cand

            # Deduplicate by unique a positions to ensure real genomic span
            uniq_a = {}
            for a, b, diag in best_cluster:
                if a not in uniq_a or abs(diag - cur_diag) < abs(uniq_a[a][2] - cur_diag):
                    uniq_a[a] = (a, b, diag)

            if len(uniq_a) >= min_cluster_seeds:
                ordered = sorted(uniq_a.values(), key=lambda x: x[0])
                # Enforce monotone b along the cluster and take the rightmost valid anchor
                far_a, far_b, far_diag = ordered[-1]
                if far_a + seed_k > cur_a and far_b + seed_k >= cur_b:
                    cur_a = far_a + seed_k
                    cur_b = far_b + seed_k
                    cur_diag = far_diag
                    total_anchors += len(uniq_a)

        blk_start = blk_end

    # Base-level X-drop polishing right after the last chained seed anchor
    end_a, end_b = _xdrop_polish(cur_a, cur_b)
    return end_a, end_b, total_anchors


def _extract_oriented_flanks(reader, copy_rec, max_flank):
    """Extract gene body and oriented upstream/downstream flanking sequences."""
    chrom = copy_rec["reference_name"]
    clen = reader.chrom_length(chrom)
    gs = copy_rec["gene_start"]
    ge = copy_rec["gene_end"]
    strand = copy_rec["strand"]

    left_s = max(1, gs - max_flank)
    left_e = gs - 1
    right_s = ge + 1
    right_e = min(clen, ge + max_flank)

    left_seq = reader.fetch(chrom, left_s, left_e) if left_e >= left_s else ""
    gene_seq = reader.fetch(chrom, gs, ge)
    right_seq = reader.fetch(chrom, right_s, right_e) if right_e >= right_s else ""

    if strand == "+":
        up_seq = left_seq
        dn_seq = right_seq
        oriented_gene = gene_seq
    else:
        up_seq = revcomp(right_seq)
        dn_seq = revcomp(left_seq)
        oriented_gene = revcomp(gene_seq)

    return up_seq, oriented_gene, dn_seq


def _oriented_to_genomic(copy_rec, up_bp, dn_bp, chrom_len):
    """Convert oriented (up_bp, dn_bp) offsets around gene body back to 1-based closed genomic coords."""
    gs = copy_rec["gene_start"]
    ge = copy_rec["gene_end"]
    if copy_rec["strand"] == "+":
        us = max(1, gs - up_bp)
        ue = min(chrom_len, ge + dn_bp)
        actual_up = gs - us
        actual_dn = ue - ge
    else:
        us = max(1, gs - dn_bp)
        ue = min(chrom_len, ge + up_bp)
        actual_up = ue - ge
        actual_dn = gs - us
    return us, ue, actual_up, actual_dn


def _cluster_tandem_copies(copies_in_genome, max_tandem_dist):
    """Group same-chromosome copies within `max_tandem_dist` into ordered clusters."""
    by_chr = defaultdict(list)
    for rec in copies_in_genome:
        by_chr[rec["reference_name"]].append(rec)
    clusters = []
    for chrom in sorted(by_chr):
        ordered = sorted(by_chr[chrom], key=lambda r: r["gene_start"])
        cur = [ordered[0]]
        for rec in ordered[1:]:
            if rec["gene_start"] - cur[-1]["gene_end"] <= max_tandem_dist:
                cur.append(rec)
            else:
                clusters.append(cur)
                cur = [rec]
        clusters.append(cur)
    return clusters


def detect_native_units(copies, flanks_by_cid, args):
    """Detect native repeat-unit boundaries for every multi-copy cluster or dispersed pair."""
    by_genome = defaultdict(list)
    for rec in copies:
        by_genome[rec["genome_id"]].append(rec)

    native_units = []
    max_tandem_dist = args.max_flank * 2

    for gid in sorted(by_genome):
        clusters = _cluster_tandem_copies(by_genome[gid], max_tandem_dist)
        for cl_idx, cluster in enumerate(clusters, start=1):
            if len(cluster) < 2:
                continue
            # Check orientation uniformity in the tandem cluster
            strands = set(r["strand"] for r in cluster)
            # Compute adjacent periods
            periods = [
                cluster[i + 1]["gene_start"] - cluster[i]["gene_start"]
                for i in range(len(cluster) - 1)
            ]
            min_period = min(periods)
            gene_len = cluster[0]["gene_end"] - cluster[0]["gene_start"] + 1

            # Tandem breakpoint theorem for same-strand tandem array U_1 .. U_M:
            #   Upstream boundary is pinpointed by comparing the 5'-outermost copy
            #   against its immediate neighbor; downstream boundary by comparing
            #   the 3'-outermost copy against its immediate neighbor.
            if len(strands) == 1:
                st = next(iter(strands))
                if st == "+":
                    outer_up_pair = (cluster[0], cluster[1])
                    outer_dn_pair = (cluster[-1], cluster[-2])
                else:
                    outer_up_pair = (cluster[-1], cluster[-2])
                    outer_dn_pair = (cluster[0], cluster[1])
            else:
                outer_up_pair = (cluster[0], cluster[1])
                outer_dn_pair = (cluster[-1], cluster[-2])

            up_a, _, _ = flanks_by_cid[outer_up_pair[0]["copy_id"]]
            up_b, _, _ = flanks_by_cid[outer_up_pair[1]["copy_id"]]
            # Limit single-direction extension to <= min_period to prevent wrap-around
            lim = min(args.max_flank, max(0, min_period - gene_len))
            up_ext_a, up_ext_b, up_anc = extend_collinear(
                up_a[::-1][:lim],
                up_b[::-1][:lim],
                seed_k=args.seed_k,
                seed_step=args.seed_step,
                max_gap=args.max_gap,
                max_drift=args.max_drift,
            )
            native_up = min(up_ext_a, up_ext_b)

            _, _, dn_a = flanks_by_cid[outer_dn_pair[0]["copy_id"]]
            _, _, dn_b = flanks_by_cid[outer_dn_pair[1]["copy_id"]]
            dn_ext_a, dn_ext_b, dn_anc = extend_collinear(
                dn_a[:lim],
                dn_b[:lim],
                seed_k=args.seed_k,
                seed_step=args.seed_step,
                max_gap=args.max_gap,
                max_drift=args.max_drift,
            )
            native_dn = min(dn_ext_a, dn_ext_b)

            # Enforce strict non-overlap within tandem period (up + gene_len + dn <= min_period)
            if native_up + gene_len + native_dn > min_period:
                overflow = (native_up + gene_len + native_dn) - min_period
                # Trim proportionally from the side with fewer supporting anchors or evenly
                trim_up = overflow // 2
                trim_dn = overflow - trim_up
                native_up = max(0, native_up - trim_up)
                native_dn = max(0, native_dn - trim_dn)

            # Prefer the innermost or first copy as template carrier
            tmpl_copy = cluster[0]
            native_units.append(
                {
                    "genome_id": gid,
                    "cluster_id": "{}_locus{}".format(gid, cl_idx),
                    "reference_name": tmpl_copy["reference_name"],
                    "copy_count": len(cluster),
                    "mode": "tandem",
                    "min_period_bp": min_period,
                    "gene_len_bp": gene_len,
                    "native_up_bp": native_up,
                    "native_dn_bp": native_dn,
                    "native_unit_len_bp": native_up + gene_len + native_dn,
                    "template_copy_id": tmpl_copy["copy_id"],
                    "up_anchors": up_anc,
                    "dn_anchors": dn_anc,
                }
            )

    # Fallback: if no tandem clusters exist anywhere, check dispersed multi-copy genomes
    if not native_units:
        for gid in sorted(by_genome):
            g_copies = by_genome[gid]
            if len(g_copies) < 2:
                continue
            c0, c1 = g_copies[0], g_copies[1]
            up0, g0, dn0 = flanks_by_cid[c0["copy_id"]]
            up1, _, dn1 = flanks_by_cid[c1["copy_id"]]
            u_a, u_b, u_anc = extend_collinear(
                up0[::-1],
                up1[::-1],
                seed_k=args.seed_k,
                seed_step=args.seed_step,
                max_gap=args.max_gap,
                max_drift=args.max_drift,
            )
            d_a, d_b, d_anc = extend_collinear(
                dn0,
                dn1,
                seed_k=args.seed_k,
                seed_step=args.seed_step,
                max_gap=args.max_gap,
                max_drift=args.max_drift,
            )
            native_up = min(u_a, u_b)
            native_dn = min(d_a, d_b)
            gene_len = len(g0)
            native_units.append(
                {
                    "genome_id": gid,
                    "cluster_id": "{}_dispersed".format(gid),
                    "reference_name": c0["reference_name"],
                    "copy_count": len(g_copies),
                    "mode": "dispersed",
                    "min_period_bp": 0,
                    "gene_len_bp": gene_len,
                    "native_up_bp": native_up,
                    "native_dn_bp": native_dn,
                    "native_unit_len_bp": native_up + gene_len + native_dn,
                    "template_copy_id": c0["copy_id"],
                    "up_anchors": u_anc,
                    "dn_anchors": d_anc,
                }
            )

    return native_units


def enforce_non_overlapping_units(copy_outputs, chrom_lens):
    """Ensure extracted units on the same chromosome & genome never overlap."""
    by_g_chr = defaultdict(list)
    for rec in copy_outputs:
        by_g_chr[(rec["genome_id"], rec["reference_name"])].append(rec)

    for (_, _), grp in by_g_chr.items():
        if len(grp) < 2:
            continue
        grp.sort(key=lambda r: r["gene_start"])
        for i in range(len(grp) - 1):
            left = grp[i]
            right = grp[i + 1]
            if left["unit_end"] >= right["unit_start"]:
                # Split strictly at midpoint between the two adjacent boundaries
                # while never intruding into either gene body.
                mid = (left["unit_end"] + right["unit_start"]) // 2
                new_left_end = max(left["gene_end"], min(mid, right["gene_start"] - 1))
                new_right_start = min(right["gene_start"], max(new_left_end + 1, mid + 1))
                left["unit_end"] = new_left_end
                right["unit_start"] = new_right_start


def write_fasta(path, header, seq, width=80):
    with open(str(path), "w") as fh:
        fh.write(">{}\n".format(header))
        for i in range(0, len(seq), width):
            fh.write(seq[i : i + width] + "\n")


def run(args):
    out_dir = Path(args.out_dir)
    if out_dir.exists() and not args.force:
        raise ValueError(
            "Output directory already exists: {} (use --force to overwrite)".format(out_dir)
        )

    refs = load_references(args.references)
    target_id, raw_regions = load_gene_regions(args.gene_regions, target_id=args.target_id)
    out_target_id = args.out_target_id or target_id

    missing_gids = sorted({r["genome_id"] for r in raw_regions} - set(refs.keys()))
    if missing_gids:
        raise ValueError(
            "Genomes in --gene-regions missing from --references: {}".format(
                ", ".join(missing_gids)
            )
        )

    readers = {gid: GenomeReader(refs[gid]) for gid in sorted({r["genome_id"] for r in raw_regions})}

    # Sort copies deterministically per genome and assign copy_id
    by_gid = defaultdict(list)
    for r in raw_regions:
        by_gid[r["genome_id"]].append(r)

    copies = []
    for gid in sorted(by_gid):
        grp = sorted(by_gid[gid], key=lambda x: (x["reference_name"], x["gene_start"], x["gene_end"]))
        total_in_g = len(grp)
        for idx, r in enumerate(grp, start=1):
            rec = dict(r)
            rec["copy_index"] = idx
            rec["total_copies_in_genome"] = total_in_g
            rec["copy_id"] = "{}_{}_copy{:02d}".format(gid, rec["reference_name"], idx)
            copies.append(rec)

    # Determine reference strand using anchor genome (or first copy)
    ref_copy = copies[0]
    if args.anchor_genome:
        for c in copies:
            if c["genome_id"] == args.anchor_genome:
                ref_copy = c
                break
    ref_gene_seq = readers[ref_copy["genome_id"]].fetch(
        ref_copy["reference_name"], ref_copy["gene_start"], ref_copy["gene_end"]
    )
    if ref_copy["strand"] == "-":
        ref_gene_seq = revcomp(ref_gene_seq)
    ref_fwd_kmers = _kmer_set(ref_gene_seq, k=15)

    for c in copies:
        if c["strand"] is None:
            gseq = readers[c["genome_id"]].fetch(
                c["reference_name"], c["gene_start"], c["gene_end"]
            )
            c["strand"] = infer_strand(gseq, ref_fwd_kmers, k=15)

    # Extract oriented flanking windows around every copy
    flanks_by_cid = {}
    for c in copies:
        flanks_by_cid[c["copy_id"]] = _extract_oriented_flanks(
            readers[c["genome_id"]], c, args.max_flank
        )

    # Determine conserved repeat-unit template offsets (core_up, core_dn)
    native_units = []
    if args.fixed_flank:
        parts = [p.strip() for p in args.fixed_flank.split(",")]
        if len(parts) == 1:
            core_up = core_dn = int(parts[0])
        elif len(parts) == 2:
            core_up, core_dn = int(parts[0]), int(parts[1])
        else:
            raise ValueError("--fixed-flank must be BP or UP,DOWN")
        tmpl_cid = ref_copy["copy_id"]
        discovery_mode = "fixed_flank"
    else:
        native_units = detect_native_units(copies, flanks_by_cid, args)
        if native_units:
            # Choose conserved offsets across detected native multi-copy haplotypes
            min_up = min(u["native_up_bp"] for u in native_units)
            min_dn = min(u["native_dn_bp"] for u in native_units)
            tmpl_unit = None
            if args.anchor_genome:
                for u in native_units:
                    if u["genome_id"] == args.anchor_genome:
                        tmpl_unit = u
                        break
            if tmpl_unit is None:
                tmpl_unit = min(native_units, key=lambda u: (u["native_unit_len_bp"], u["genome_id"]))
            tmpl_cid = tmpl_unit["template_copy_id"]
            if args.template_mode == "anchor":
                core_up = tmpl_unit["native_up_bp"]
                core_dn = tmpl_unit["native_dn_bp"]
            else:
                core_up = min_up
                core_dn = min_dn
            discovery_mode = "pangenome_auto"
        else:
            # All input genomes are single-copy: safe fallback to gene-body only
            core_up, core_dn = 0, 0
            tmpl_cid = ref_copy["copy_id"]
            discovery_mode = "gene_body_fallback_no_multicopy"

    # Build oriented template upstream/downstream sequences
    t_up_full, t_gene_seq, t_dn_full = flanks_by_cid[tmpl_cid]
    tmpl_up_seq = t_up_full[len(t_up_full) - core_up :] if core_up > 0 else ""
    tmpl_dn_seq = t_dn_full[:core_dn] if core_dn > 0 else ""
    tmpl_up_rev = tmpl_up_seq[::-1]

    # Project the template onto every copy via collinear extension
    copy_outputs = []
    chrom_lens = {}
    for c in copies:
        cid = c["copy_id"]
        gid = c["genome_id"]
        chrom = c["reference_name"]
        clen = readers[gid].chrom_length(chrom)
        chrom_lens[(gid, chrom)] = clen

        c_up_full, c_gene, c_dn_full = flanks_by_cid[cid]
        if discovery_mode == "fixed_flank" or (core_up == 0 and core_dn == 0):
            proj_up = min(core_up, len(c_up_full))
            proj_dn = min(core_dn, len(c_dn_full))
            tmpl_cov_up = proj_up
            tmpl_cov_dn = proj_dn
        elif cid == tmpl_cid:
            proj_up = len(tmpl_up_seq)
            proj_dn = len(tmpl_dn_seq)
            tmpl_cov_up = proj_up
            tmpl_cov_dn = proj_dn
        else:
            # Project upstream & downstream from template onto this copy
            t_u_end, c_u_end, _ = extend_collinear(
                tmpl_up_rev,
                c_up_full[::-1][: core_up + args.max_drift],
                seed_k=args.seed_k,
                seed_step=args.seed_step,
                max_gap=args.max_gap,
                max_drift=args.max_drift,
            )
            t_d_end, c_d_end, _ = extend_collinear(
                tmpl_dn_seq,
                c_dn_full[: core_dn + args.max_drift],
                seed_k=args.seed_k,
                seed_step=args.seed_step,
                max_gap=args.max_gap,
                max_drift=args.max_drift,
            )
            proj_up = c_u_end
            proj_dn = c_d_end
            tmpl_cov_up = t_u_end
            tmpl_cov_dn = t_d_end

        us, ue, act_up, act_dn = _oriented_to_genomic(c, proj_up, proj_dn, clen)
        tmpl_tot = len(tmpl_up_seq) + len(t_gene_seq) + len(tmpl_dn_seq)
        cov_tot = tmpl_cov_up + len(t_gene_seq) + tmpl_cov_dn
        rec = dict(c)
        rec["unit_start"] = us
        rec["unit_end"] = ue
        rec["upstream_bp"] = act_up
        rec["downstream_bp"] = act_dn
        rec["template_cov_frac"] = cov_tot / float(max(tmpl_tot, 1))
        copy_outputs.append(rec)

    # Guarantee zero overlap between adjacent tandem copies in the same genome
    enforce_non_overlapping_units(copy_outputs, chrom_lens)

    # Recompute exact lengths, sequences, relative gene coordinates, and write outputs
    split_dir = out_dir / "split_fasta"
    split_dir.mkdir(parents=True, exist_ok=True)

    anchor_rec = None
    if args.anchor_genome:
        for r in copy_outputs:
            if r["genome_id"] == args.anchor_genome:
                anchor_rec = r
                break
    if anchor_rec is None:
        for r in copy_outputs:
            if r["copy_id"] == tmpl_cid:
                anchor_rec = r
                break
    if anchor_rec is None:
        anchor_rec = copy_outputs[0]

    combined_fa = out_dir / "{}_repeat_units.fasta".format(out_target_id)
    with combined_fa.open("w") as comb_fh:
        for r in copy_outputs:
            gid = r["genome_id"]
            chrom = r["reference_name"]
            us, ue = r["unit_start"], r["unit_end"]
            gs, ge = r["gene_start"], r["gene_end"]
            if r["strand"] == "+":
                r["upstream_bp"] = gs - us
                r["downstream_bp"] = ue - ge
            else:
                r["upstream_bp"] = ue - ge
                r["downstream_bp"] = gs - us
            r["unit_length"] = ue - us + 1

            raw_seq = readers[gid].fetch(chrom, us, ue)
            seq = raw_seq if r["strand"] == "+" else revcomp(raw_seq)
            r["n_bases"] = seq.count("N")
            # 1-based closed coordinates of gene body inside the oriented extracted unit FASTA
            r["gene_rel_start"] = r["upstream_bp"] + 1
            r["gene_rel_end"] = r["upstream_bp"] + (ge - gs + 1)

            fa_name = "{}_{}_{}.fasta".format(r["copy_id"], us, ue)
            fa_path = split_dir / fa_name
            header = "{} {}:{}-{}({})".format(r["copy_id"], chrom, us, ue, r["strand"])
            write_fasta(fa_path, header, seq)
            r["fasta"] = str(fa_path.resolve())

            comb_fh.write(">{}\n".format(header))
            for i in range(0, len(seq), 80):
                comb_fh.write(seq[i : i + 80] + "\n")

            if r is anchor_rec:
                anchor_fa = out_dir / "anchor_unit.fasta"
                write_fasta(anchor_fa, anchor_rec["copy_id"], seq)

    # Write repeat_units.tsv
    unit_fields = [
        "copy_id",
        "genome_id",
        "reference_name",
        "strand",
        "copy_index",
        "total_copies_in_genome",
        "unit_start",
        "unit_end",
        "unit_length",
        "gene_start",
        "gene_end",
        "upstream_bp",
        "downstream_bp",
        "gene_rel_start",
        "gene_rel_end",
        "template_cov_frac",
        "n_bases",
        "fasta",
    ]
    with (out_dir / "repeat_units.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=unit_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in copy_outputs:
            out_r = dict(r)
            out_r["template_cov_frac"] = "{:.4f}".format(r["template_cov_frac"])
            w.writerow({k: out_r[k] for k in unit_fields})

    # Write target_regions.tsv directly compatible with src/bowtie_shared_specific.py
    reg_fields = [
        "target_id",
        "genome_id",
        "reference_name",
        "start",
        "end",
        "coordinate_system",
    ]
    with (out_dir / "target_regions.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=reg_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in copy_outputs:
            w.writerow(
                {
                    "target_id": out_target_id,
                    "genome_id": r["genome_id"],
                    "reference_name": r["reference_name"],
                    "start": r["unit_start"],
                    "end": r["unit_end"],
                    "coordinate_system": "1-based-closed",
                }
            )

    # Write native_units.tsv
    if native_units:
        nat_fields = [
            "genome_id",
            "cluster_id",
            "reference_name",
            "copy_count",
            "mode",
            "min_period_bp",
            "gene_len_bp",
            "native_up_bp",
            "native_dn_bp",
            "native_unit_len_bp",
            "template_copy_id",
            "up_anchors",
            "dn_anchors",
        ]
        with (out_dir / "native_units.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=nat_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(native_units)

    rec_gene_range = "{}-{}".format(anchor_rec["gene_rel_start"], anchor_rec["gene_rel_end"])
    summary = {
        "target_id": out_target_id,
        "discovery_mode": discovery_mode,
        "genomes_count": len(by_gid),
        "copies_count": len(copy_outputs),
        "native_multicopy_clusters": len(native_units),
        "template_copy_id": tmpl_cid,
        "template_core_upstream_bp": core_up,
        "template_core_downstream_bp": core_dn,
        "anchor_copy_id": anchor_rec["copy_id"],
        "anchor_unit_length_bp": anchor_rec["unit_length"],
        "recommended_gene_body_range": rec_gene_range,
        "min_extracted_unit_bp": min(r["unit_length"] for r in copy_outputs),
        "max_extracted_unit_bp": max(r["unit_length"] for r in copy_outputs),
        "outputs": {
            "split_fasta_dir": str(split_dir.resolve()),
            "anchor_unit_fasta": str((out_dir / "anchor_unit.fasta").resolve()),
            "target_regions_tsv": str((out_dir / "target_regions.tsv").resolve()),
            "repeat_units_tsv": str((out_dir / "repeat_units.tsv").resolve()),
        },
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--references",
        required=True,
        help="Tab-separated reference table with genome_id and fasta columns (same as bowtie_shared_specific.py).",
    )
    p.add_argument(
        "--gene-regions",
        required=True,
        help="Tab-separated candidate gene-body coordinates (genome_id, reference_name, start, end; optional target_id, coordinate_system, strand).",
    )
    p.add_argument(
        "--target-id",
        default=None,
        help="Filter --gene-regions to this target_id (optional if table contains a single target).",
    )
    p.add_argument(
        "--out-target-id",
        default=None,
        help="target_id written to output target_regions.tsv and filenames (default: same as input target_id).",
    )
    p.add_argument(
        "--anchor-genome",
        default=None,
        help="Preferred genome_id for anchor_unit.fasta and gene-body coordinate reference (e.g. CS).",
    )
    p.add_argument(
        "--out-dir",
        required=True,
        help="Output directory (must not exist unless --force is given).",
    )
    p.add_argument(
        "--max-flank",
        type=int,
        default=60000,
        help="Maximum upstream/downstream flanking window (bp) searched around each gene copy (default: 60000).",
    )
    p.add_argument(
        "--fixed-flank",
        default=None,
        help="Bypass auto boundary detection and extract fixed flanking BP or UP,DOWN bp around every gene body.",
    )
    p.add_argument(
        "--seed-k",
        type=int,
        default=21,
        help="Seed k-mer length for banded collinear boundary extension (default: 21).",
    )
    p.add_argument(
        "--seed-step",
        type=int,
        default=5,
        help="Query step size (bp) when seeding collinear blocks (default: 5).",
    )
    p.add_argument(
        "--max-gap",
        type=int,
        default=2500,
        help="Maximum unaligned gap (bp) bridged during collinear boundary extension (default: 2500).",
    )
    p.add_argument(
        "--max-drift",
        type=int,
        default=3000,
        help="Maximum cumulative indel diagonal drift (bp) allowed during extension (default: 3000).",
    )
    p.add_argument(
        "--template-mode",
        choices=("min_common", "anchor"),
        default="min_common",
        help=(
            "How to size the repeat-unit template across multiple native haplotypes: "
            "'min_common' uses the minimal shared upstream/downstream offsets across all "
            "multi-copy haplotypes (default); 'anchor' uses the native unit of --anchor-genome."
        ),
    )
    p.add_argument(
        "--force",
        action="store_true",
        help="Allow writing into an existing --out-dir.",
    )
    return p.parse_args(argv)


if __name__ == "__main__":
    run(parse_args())
