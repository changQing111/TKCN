# TKCN

TKCN (Targeted K-mer Copy Number Profiling) estimates copy numbers for duplicated genes or multi-copy gene families using k-mers shared by the target copies and specific to their genomic regions. Using wheat `TaFT-B1` as an example, the workflow is: candidate-copy identification → sequence extraction → in-memory shared k-mer intersection → Bowtie1 specificity filtering → panel QC → resequencing read counting → copy-number estimation.

## Method overview

For a target copy group `T`, define:

```text
K(copy) = set of canonical ACGT k-mers occurring strictly once in one copy FASTA
target_shared = intersection of K(copy) across every copy in the target group
S(target,j) = shared k-mers with target hits and no off-target hits in reference j
target_specific = intersection of S(target,j) across all reference genomes
```

`shared_kmers_memory.py` enumerates each copy's canonical k-mers (the lexicographically smaller of a sequence and its reverse complement), filters out k-mers occurring `>= 2` times within any copy (excluding within-copy tandem or inverted repeats), and intersects the sets in memory. It skips windows containing non-ACGT bases. No per-copy KMC databases are needed.

`bowtie_shared_specific.py` combines the shared k-mers from all targets into one FASTA with target identifiers, then maps it once to each complete, unmasked reference using Bowtie1 `-f -S -v 0 -a`. Both strands and all exact hits are considered. In each reference, a retained k-mer must have at least one target hit and no off-target hits; every full alignment interval must fit within one region belonging to that target. Only k-mers passing in every reference form the shared-specific panel. This replaces genome masking, background k-mer unions, and genome set subtraction; reusable Bowtie1 indexes provide the reference search step.

## Dependencies

The following software is required:

| Software | Purpose |
| --- | --- |
| `miniprot` | Search for candidate gene copies using protein sequences |
| `samtools` | Extract FASTA sequences by genomic region |
| `Bowtie1` (`bowtie`, `bowtie-build`) | Exact all-hit mapping and reference indexing |
| `KMC3` (`kmc`) | Build canonical k-mer databases from resequencing reads |
| `query_mmap` (`src/query_mmap/build.sh`, C++14 `g++`) | Fast read-only `mmap` lookup of panel k-mers (any canonical `k` matching the KMC DB, sorted by physical `.kmc_suf` offset) directly against sample KMC databases without building panel KMC databases or scanning whole `.kmc_suf` files |
| `bash`, GNU `awk`, `python3`, `SciPy` | Run helper scripts, panel filtering, `query_mmap` wrapper, and NB models; shared-kmer, Bowtie1, and `query_panel_kmc_mmap.py` scripts use the Python standard library only |

All scripts support `-h/--help`. If a program is not on `PATH`, override its location with environment variables:

```bash
export MINIPROT_BIN=/path/to/miniprot
export SAMTOOLS_BIN=/path/to/samtools
export BOWTIE_BIN=/home/changq/my_data/bio_soft/bowtie-1.3.1-linux-x86_64/bowtie
export BOWTIE_BUILD_BIN=/home/changq/my_data/bio_soft/bowtie-1.3.1-linux-x86_64/bowtie-build
export QUERY_MMAP_BIN=/path/to/query_mmap
```

## Input files

### Protein sequences and reference genomes

Prepare a target protein FASTA and one reference-genome FASTA for each accession. For example:

```text
test/TaFT-B1_pep.fasta
/data/genome/CS.fa
/data/genome/JM47.fa
/data/genome/S4185.fa
```

Protein-alignment results must be filtered manually or by script: retain hits on the target chromosome (`Chr7B` in the `TaFT-B1` example), and exclude homoeologous-chromosome hits and obvious incorrect matches.

### Region files

`extract_sequences_by_region.sh` uses one region per line in 1-based, closed-coordinate format:

```text
Chr7B:10013330-10014587
Chr7B:10025677-10026934
Chr7B:10038024-10039281
```

These region files are used for sequence extraction. Bowtie filtering uses the target/genome-specific region table below. Include all target copies in each reference; omitted target copies cause their hits to be classified as off-target.

### Copy-group table

We recommend maintaining a tab-separated `all_candidate_copy_list.tsv` file:

```text
copy_id sample group fasta
CS_Chr7B_copy01 CS 7B copy_fasta/CS_Chr7B_copy01.fasta
JM47_Chr7B_copy01 JM47 7B copy_fasta/JM47_Chr7B_copy01.fasta
CS_Chr7A_copy01 CS 7A copy_fasta/CS_Chr7A_copy01.fasta
```

The first line is a header. In the examples below, `group` can instead represent a subgenome, functional class, or haplotype group. Each copy must have its own FASTA file containing exactly one nonempty sequence record. These files are the direct inputs to the in-memory intersection.

## Quick start: identify candidate copies

Run the following commands from `TKCN/`. First, build a miniprot index and generate a GFF for each accession:

```bash
cd TKCN

bash src/run_miniport.sh \
  -q test/TaFT-B1_pep.fasta \
  -v CS \
  -g /data/genome/CS.fa \
  -o result/TaFT-B1_CS.gff \
  -t 16
```

You may omit `-g` by setting `GENOME_DIR=/data/genome`. After inspecting GFF files for multiple accessions, prepare a candidate-region file for each accession and remove unwanted hits on homoeologous chromosomes.

## Extract copy sequences

This script generates both one FASTA containing all requested regions and one separate FASTA for each region. `-p` specifies the prefix for split sequences; its parent directory must already exist:

```bash
mkdir -p test/TaFT-B1_split_fasta result

bash src/extract_sequences_by_region.sh \
  -f /data/genome/CS.fa \
  -r test/TaFT-B1_CS_region.txt \
  -o result/TaFT-B1_CS_region.fa \
  -p test/TaFT-B1_split_fasta/CS
```

Output filenames resemble:

```text
test/TaFT-B1_split_fasta/CS_Chr7B_10013330_10014587.fasta
```

Add the paths of these split FASTA files to `all_candidate_copy_list.tsv`.

## Build a target-specific panel

### Target shared k-mers in memory

Collect only the target group's copy FASTAs in one directory, then run `shared_kmers_memory.py`. In this example, manifest paths are relative to the `TKCN/` working directory; `readlink -f` makes symlink sources absolute:

```bash
mkdir -p target_7B/input
while IFS=$'\t' read -r copy_id sample group fasta; do
  [[ -z "$copy_id" || "$copy_id" == "copy_id" || "$copy_id" == \#* ]] && continue
  [[ "$group" == "7B" ]] || continue
  ln -s "$(readlink -f "$fasta")" "target_7B/input/${copy_id}.fasta"
done < all_candidate_copy_list.tsv

python3 src/shared_kmers_memory.py \
  --input-dir target_7B/input \
  --pattern '*.fasta' \
  --target-id TaFTB1_7B \
  -k 31 \
  --out-dir target_7B/shared
```

`--pattern` is a nonrecursive glob (`*.fasta` by default); each matching file must contain one copy at least `k` bases long. Use a fresh input directory for each target and a new output directory for each run. Repeat this step separately for other targets, always using the same `k` before joint Bowtie1 filtering. Memory use depends on the unique k-mer sets of individual copies and their running intersection, rather than whole-genome k-mer databases.

```text
target_7B/shared/TaFTB1_7B_shared.k31.tsv  Headerless kmer/count table, count always 1
target_7B/shared/TaFTB1_7B_shared.k31.fa   Shared canonical k-mers in FASTA format
target_7B/shared/per_copy.tsv             Per-copy sizes, within-copy repeats, skipped windows, running intersection
target_7B/shared/report.json              Input paths/hashes, k, copy count, within-copy repeat stats, timing and peak RSS
```

Only canonical k-mers occurring strictly once in every copy FASTA are kept (excluding variable within-copy micro-tandem or inverted repeats). The TSV count is always `1` (not resequencing depth). Empty intersections produce empty TSV/FASTA files; inspect the reports before proceeding. The TSV is directly compatible with the Bowtie1 script's two-column input format, so no KMC database or dump conversion is required.

### Batch shared-specific filtering with Bowtie1

Prepare three **tab-separated** tables (replace displayed spaces with tabs). Paths are relative to each manifest directory. Supply one row per target and the two-column TSV from `shared_kmers_memory.py`; all targets must use the same k. The script generates `all_targets.shared.fa` automatically from these TSVs; do not concatenate FASTAs manually.

`targets.tsv`:

```text
target_id shared_tsv
TaFTB1_7B target_7B/shared/TaFTB1_7B_shared.k31.tsv
```

`references.tsv`:

```text
genome_id fasta index_prefix
CS /data/genome/CS.fa /data/bowtie_index/CS
JM47 /data/genome/JM47.fa /data/bowtie_index/JM47
```

`target_regions.tsv`:

```text
target_id genome_id reference_name start end coordinate_system
TaFTB1_7B CS Chr7B 10013330 10014587 1-based-closed
TaFTB1_7B CS Chr7B 10025677 10026934 1-based-closed
TaFTB1_7B JM47 Chr7B 20000 21500 1-based-closed
```

Replace example coordinates with all actual target-copy intervals in each reference. Supported coordinate systems: `1-based-closed` and `0-based-half-open`. Chromosome names must match the reference; every target/reference pair requires regions. Complete Bowtie1 `.ebwt` or `.ebwtl` indexes are reused; missing indexes are built. A blank `index_prefix` field builds under the output directory.

```bash
python3 src/bowtie_shared_specific.py \
  --targets targets.tsv \
  --references references.tsv \
  --regions target_regions.tsv \
  --out-dir bowtie_specific -t 16
```

Outputs are `bowtie_specific/<target>.shared-specific.tsv` (headerless `kmer count`, preserving input counts) and FASTA, ready for QC below. `classification.tsv` reports `target_only`, `non_target_only`, `mixed`, and `unmapped` status plus retention per reference. `<genome>.hits.tsv` records every alignment with 0-based half-open coordinates and strand. `summary.tsv` reports counts; `SUCCESS` marks completion across all references. Failed output directories are not final results. Use a new output directory for every run. SAM files are removed after successful parsing unless `--keep-sam` is set. Unmapped queries are excluded; multiple target-only hits are allowed.

### Panel quality filtering

Filter the Bowtie1 shared-specific TSV into a TSV and FASTA panel suitable for read counting:

```bash
python3 src/filter_target_specific_kmers.py \
  bowtie_specific/TaFTB1_7B.shared-specific.tsv \
  --out-prefix target_7B/TaFTB1_7B.panel \
  --anchor-fasta test/TaFT-B1.fasta \
  --min-spacing 10 \
  --id-prefix TaFTB1_7B
```

Outputs:

```text
TaFTB1_7B.panel.tsv         Retained k-mers and quality metrics
TaFTB1_7B.panel.fa          FASTA panel for read counting
TaFTB1_7B.panel.reject.tsv  Rejected k-mers and their reasons
```

By default, the script filters k-mers by GC content, long homopolymers, low Shannon entropy, and simple repeats. Adjust thresholds with `--min-gc`, `--max-gc`, `--max-homopolymer`, `--min-entropy`, and `--max-repeat-period`.

## Read counting and copy-number estimation

After building the panel, count k-mers in each resequencing sample with KMC and prepare two kinds of count tables:

```text
single_copy_gene_kmer_num/<marker>/*.realcount.tsv
multi_copy_gene_kmer_num/TaFT-B1_copy_num/*.realcount.tsv
```

Each count table must be a headerless two-column TSV (`kmer`, numeric `count`). The sample name in each filename becomes the output `sample`.

First build `query_mmap` once (or point `QUERY_MMAP_BIN` / `--query-mmap` to an existing `query_mmap` binary):

```bash
bash src/query_mmap/build.sh
```

Then build a canonical 31-mer KMC database for each resequencing sample (or reuse existing sample KMC databases) and query the panel FASTA directly via read-only `mmap`:

```bash
mkdir -p sample_kmc sample_count kmc_tmp

printf '%s\n' sample_R1.fastq.gz sample_R2.fastq.gz > sample.reads.list

kmc -k31 -ci1 -cs1000000000 -fq -t16 \
  @sample.reads.list \
  sample_kmc/sample.k31 kmc_tmp

python3 src/query_panel_kmc_mmap.py \
  --db sample_kmc/sample.k31 \
  --panel target_7B/TaFTB1_7B.panel.fa \
  --out sample_count/sample.TaFT-B1.realcount.tsv
```

For multiple samples or a joint panel (e.g. `all_panels.k31.fa` with `membership.tsv`), query each sample database once in parallel and split directly into per-gene count tables:

```bash
# Batch query for one panel
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel target_7B/TaFTB1_7B.panel.fa \
  --out-dir sample_count \
  --workers 4

# Batch query for a joint panel, split into <out-dir>/<role>/<gene_id>/<sample>.realcount.tsv
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel panels/joint_single5_multi_all/all_panels.k31.fa \
  --membership panels/joint_single5_multi_all/membership.tsv \
  --split-by-role \
  --out-dir sample_count_split \
  --workers 4
```

`query_mmap` uses the official KMC 3.2.4 C++ API lookup with read-only `mmap` (`MADV_RANDOM`) on `.kmc_suf`. It automatically adapts to the database's `kmer_length` (any canonical occurrence KMC database, not restricted to `k=31`), skips empty prefix buckets in RAM, and sorts lookups by physical `.kmc_suf` offset for monotonic forward I/O while emitting rows in the original FASTA order. Building intermediate panel/intersection KMC databases is no longer needed.

By default, `query_panel_kmc_mmap.py` outputs all panel k-mers (including absent k-mers with count `0`) sorted by canonical k-mer, and emits warnings if the sample database has `stored_min_count > 1` (where `0` means `< stored_min_count`, not necessarily zero reads) or counter saturation. Pass `--nonzero-only` to omit count-0 k-mers, or `--raw-out` / `--save-raw` to retain the 5-column `query_mmap` output (`kmer_id`, `sequence`, `stored_count`, `stored_min_count`, `counter_bytes`). Use matching canonical `k` (e.g. `k=31`) and sufficient counter capacity (`-cs1000000000`) when building sample KMC databases; earlier filtering or count saturation cannot be recovered.

If the project already has a read-counting workflow, you can use its generated `*.realcount.tsv` files directly instead of counting again.

### 1. Estimate NB depth for single-copy markers

First estimate NB/Poisson model parameters for every marker in every sample:

```bash
cd TKCN

python3 src/estimate_depth_from_realcount_nb.py marker \
  ../single_copy_gene_kmer_num/*/*.realcount.tsv \
  > ../single_copy_gene_kmer_num/single_copy_marker_nb.tsv
```

Then jointly estimate the single-copy depth for each sample using multiple markers:

```bash
python3 src/estimate_depth_from_realcount_nb.py joint \
  --marker-stats ../single_copy_gene_kmer_num/single_copy_marker_nb.tsv \
  > ../single_copy_gene_kmer_num/single_copy_depth_nb_joint.tsv
```

`nb_depth_estimate` in `single_copy_depth_nb_joint.tsv` is the one-copy reference used for subsequent copy-number estimation.

### 2. Estimate target-gene copy number with NB models

We recommend the NB model with likelihood-based forced calls between adjacent integers:

```bash
bash src/estimate_copy_from_realcount_depth.sh \
  --target ../multi_copy_gene_kmer_num/TaFT-B1_copy_num \
  --depth ../single_copy_gene_kmer_num/single_copy_depth_nb_joint.tsv \
  --target-method nb \
  --copy-call-method nb_likelihood \
  --out ../copy_num_estimate/TaFT-B1_copy_estimate_nb_nb_forced.tsv
```

The core calculation is:

```text
copy_estimate = target_nb_mean_count / single_copy_depth
```

In the output, `copy_call` is the recommended integer copy number, `copy_estimate` is the continuous estimate, and a larger `copy_call_loglik_delta` generally indicates a more stable integer call. When the variance of target counts is close to the mean, the script uses `poisson_limit`, while still allowing NB likelihood calling.

### 3. Optional ambiguous calls

If you do not want to force calls near half-integers, use `--copy-half-window`:

```bash
bash src/estimate_copy_from_realcount_depth.sh \
  --target ../multi_copy_gene_kmer_num/TaFT-B1_copy_num \
  --depth ../single_copy_gene_kmer_num/single_copy_depth_nb_joint.tsv \
  --target-method nb \
  --copy-half-window 0.1 \
  --out ../copy_num_estimate/TaFT-B1_copy_estimate_nb_nb_ambiguous.tsv
```

For example, `--copy-half-window 0.1` labels values near `2.40-2.60` as `ambiguous_half_integer`, with `copy_call` set to `NA`. The forced-call output is recommended for the primary analysis; use the ambiguous-call output for sensitivity checks and low-confidence annotations.

For NB input formats, output columns, and model details, consult `src/estimate_depth_from_realcount_nb.py` and `src/estimate_copy_from_realcount_depth.sh --help`; these are self-contained implementations in this repository.

### 4. Unified GC-corrected, anchor-normalized, block-level Bayesian calling (1x / 5x / 10x+)

This unified protocol applies to low-depth (~1x), medium-depth (5x), and high-depth (10x–30x+) WGS. It replaces small single-copy gene baselines with a genome-wide, spatially spaced (`>= 100 kb`), GC-balanced single-copy anchor panel, and supports both gene-body panels and full conserved repeat-unit panels (with built-in outlier-block masking and `gene_body` vs `unit_flank` boundary concordance checking).

> **Note on panel QC**: Both gene-body and full repeat-unit panels **must** pass `src/filter_target_specific_kmers.py` (with `--anchor-fasta`) before querying, because `estimate_copy_lowdepth.py` requires the anchored coordinates (`anchor_start`, `anchor_end`) in `.panel.tsv` for spatial blocking and `--gene-body-range` concordance checks, and QC removes extreme-GC / homopolymer / low-complexity / simple-repeat k-mers. Because spatial autocorrelation is explicitly handled by non-overlapping 500 bp blocks, use **`--min-spacing 0`** to retain full coverage across the unit.

```bash
# 0) (Recommended for short or highly homologous genes) Auto-extract conserved full repeat units
#    across the pan-genome from gene-body coordinates (pure Python stdlib, uses FASTA .fai)
python3 src/extract_repeat_units.py \
  --references references.tsv \
  --gene-regions gene_body_regions.tsv \
  --anchor-genome CS \
  --out-dir target_7B/repeat_units
# Outputs:
#   target_7B/repeat_units/split_fasta/        -> shared_kmers_memory.py --input-dir
#   target_7B/repeat_units/target_regions.tsv  -> bowtie_shared_specific.py --regions
#   target_7B/repeat_units/anchor_unit.fasta   -> filter_target_specific_kmers.py --anchor-fasta
#   target_7B/repeat_units/summary.json        -> recommended_gene_body_range (e.g. "4617-5874")

# 1) Build the quality-filtered repeat-unit panel (.panel.fa & .panel.tsv, with --min-spacing 0)
python3 src/shared_kmers_memory.py \
  --input-dir target_7B/repeat_units/split_fasta \
  --target-id TaFTB1_7B_unit -k 31 --out-dir target_7B/shared_unit
# (Prepare targets_unit.tsv pointing to target_7B/shared_unit/TaFTB1_7B_unit_shared.k31.tsv)
python3 src/bowtie_shared_specific.py \
  --targets targets_unit.tsv --references references.tsv \
  --regions target_7B/repeat_units/target_regions.tsv \
  --out-dir bowtie_specific_unit -t 16
python3 src/filter_target_specific_kmers.py \
  bowtie_specific_unit/TaFTB1_7B_unit.shared-specific.tsv \
  --out-prefix target_7B/TaFTB1_7B_12kb.panel \
  --anchor-fasta target_7B/repeat_units/anchor_unit.fasta \
  --min-spacing 0 \
  --id-prefix TaFTB1_7B_12kb

# 2) Build pan-genome-verified single-copy anchors (once per reference panel)
python3 src/build_single_copy_anchors.py \
  --references references.tsv \
  --primary-genome CS \
  --out-dir single_copy_anchors \
  -k 31 --step 30000 --min-spacing 100000 --max-anchors 50000 -t 16

# 3) Query anchors and QC-filtered target panel (.panel.fa) against sample KMC DBs via query_mmap
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc --panel single_copy_anchors/single_copy_anchors.k31.fa \
  --out-dir counts_anchors --workers 4
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc --panel target_7B/TaFTB1_7B_12kb.panel.fa \
  --out-dir counts_target --workers 4

# 4) Unified GC-corrected, chromosome-robust, block-level Bayesian copy-number calling (stdlib only)
#    Pass recommended_gene_body_range from step 0 summary.json to --gene-body-range
python3 src/estimate_copy_lowdepth.py \
  --anchor-counts counts_anchors \
  --anchor-panel single_copy_anchors/single_copy_anchors.k31.tsv \
  --target-counts counts_target \
  --target-panel target_7B/TaFTB1_7B_12kb.panel.tsv \
  --gene-body-range 4617-5874 \
  --block-size 500 --fragment-span 300 --bg-error-rate 0.01 \
  --out TaFT-B1_calls.tsv \
  --posterior-out TaFT-B1_posteriors.tsv \
  --gc-profile-out TaFT-B1_gc_profile.tsv
```

`estimate_copy_lowdepth.py` uses Python's standard library only:
- When `--anchor-panel` is supplied, automatically flags and excludes monosomic/trisomic or large-SV aneuploid chromosomes (`aneuploid_chroms=...`) from the single-copy baseline so chromosomal copy changes do not bias normalization or inflate dispersion.
- Fits an Empirical Bayes GC-stratified single-copy depth curve and decomposes anchor residual variance into Compound-Poisson Fano inflation `phi_overlap_est` (e.g. short-insert PE R1–R2 overlap or read duplicates) plus multiplicative NB dispersion `alpha_anchor_nb` (`Var(Y) = phi * mu + alpha_nb * mu^2`), numerically safe up to high-depth (`>= 10x–30x`) libraries and avoiding false `-ci2` flags at high depth.
- **High-depth outlier-block masking** (active by default when block count `>= 8` and expected fragments per block `>= 6.0`; disable via `--no-outlier-block-filter`): detects and masks isolated SNP/InDel/TE drop-out blocks (`< 0.25x` median) or unannotated repeat-spike blocks (`> 2.5x` median) with quasi-NB `|Z| >= 3.0`, preventing non-coding flank polymorphism from biasing 5x/10x+ repeat-unit estimates while remaining inactive at low depth (`~1x`) to prevent truncation bias.
- **`gene_body` vs `unit_flank` dual-region concordance check** (enabled via `--gene-body-range START-END` or a `region` column in `--target-panel`): independently estimates gene-body and flanking repeat-unit copy numbers (`copy_estimate_gene`, `copy_estimate_flank`, `region_diff_z`). Under default `--region-policy auto`, concordant samples merge the full repeat unit (`full_unit`) for maximum precision, whereas samples with significant boundary discordance (`|diff| > 0.45` and `|Z| >= 3.0`, e.g. an uncharacterized shorter tandem repeat unit) automatically fall back to `gene_body_fallback` and emit `unit_boundary_discordant(...)` in `qc_flags` (guarded by `--min-gene-eff-frags 5.0` so short genes at ~1x remain merged).
- Aggregates target k-mers into non-overlapping spatial blocks (avoiding read-overlap likelihood overconfidence), includes an explicit background error floor for `C = 0`, and outputs calibrated MAP integer calls (`copy_call`), posterior probabilities (`posterior_prob`), Bayes factors (`log10_bayes_factor`), confidence tiers (`HIGH`/`MEDIUM`/`LOW`), and full discrete posteriors (`--posterior-out`).

### 5. Alignment-free flanking SNP / haplotype LD joint genotyping (optional for ~0.5x–1x populations)

When genotyping a low-depth cohort (~0.5x–1x) alongside a high-depth reference panel with known copy numbers, you can run a **100% alignment-free** flanking-LD joint workflow directly from the already-built `-ci1` sample KMC databases (zero BWA/BAM alignment needed):

```bash
# 1) Alignment-free flanking SNP PL calling directly from sample -ci1 KMC DBs via query_mmap
python3 src/call_flanking_snps_kmc.py \
  --ref-vcf ref_flanking_Chr7B.vcf.gz \
  --ref-fasta reference.fa \
  --chrom Chr7B --target-pos 10147411 --flank-bp 500000 \
  --exclude-start 10120000 --exclude-end 10180000 \
  --bowtie-index CS_bowtie_index/CS \
  --target-db-dir sample_1x_kmc \
  --snp-panel-out TaFT-B1_flanking_snps_panel \
  --summary-out TaFT-B1_flanking_snps_1x_summary.tsv \
  -o TaFT-B1_flanking_combined_1x_pl.vcf

# 2) Two-sided Li & Stephens HMM combining k-mer likelihoods with flanking SNP PLs
python3 src/joint_ld_cn_genotype.py \
  --vcf TaFT-B1_flanking_combined_1x_pl.vcf \
  --ref-cn ref_highdepth_TaFT-B1_calls.tsv \
  --min-ref-posterior 0.95 \
  --kmer-posteriors TaFT-B1_lowdepth_posteriors.tsv \
  --chrom Chr7B \
  --target-pos 10147411 \
  --flank-bp 500000 \
  --exclude-start 10120000 --exclude-end 10180000 \
  --mode inbred \
  --out TaFT-B1_joint_ld_calls.tsv \
  --posterior-out TaFT-B1_joint_ld_posteriors.tsv \
  --loo-cv-out TaFT-B1_ref_ld_loocv.tsv
```

`call_flanking_snps_kmc.py` selects isolated flanking biallelic SNPs (excluding CNV-interior PSVs and variants with neighbors within `±(k//2 + 1)` bp), verifies strict single-copy allele k-mers via `--bowtie-index` (REF=1 hit, ALT=0 hits) and/or empirical reference KMC databases (`--ref-db-list`/`--ref-db-dir`, optionally paired with `--ref-depths` from `estimate_copy_lowdepth.py` for repeat-rich polyploid genomes), queries target `-ci1` KMC DBs in parallel with `query_mmap`, masks repeat-outlier counts, and writes exact binomial `GT:AD:PL` calls ready for `joint_ld_cn_genotype.py`. Once built, pass `--snp-panel TaFT-B1_flanking_snps_panel.tsv` to genotype future cohorts directly without re-reading the reference VCF/FASTA.

`joint_ld_cn_genotype.py` uses Python's standard library only, automatically excludes paralogous SNPs inside `--exclude-start..--exclude-end`, reads raw low-depth `PL`/`GL` genotype likelihoods (informative even at 1 read per SNP where hard `GT` is `./.`), evaluates reference-panel LD predictability via `--loo-cv-out`, supports both `--mode inbred` (homozygous lines, `O(M*K)`) and `--mode diploid` (`O(M*K^2)`), and applies a recurrent-CNV mutation floor (`--cnv-mut-rate 0.02`) so strong k-mer evidence can override LD and flag putative recurrent CNV mutations (`ld_kmer_discordant`).

## Script index

| Script | Function |
| --- | --- |
| `src/run_miniport.sh` | Build a miniprot index and generate a GFF for one accession |
| `src/extract_sequences_by_region.sh` | Extract a combined FASTA and split copy FASTA files by region |
| `src/extract_repeat_units.py` | Automatically identify and extract conserved full repeat units across a pan-genome (emits `split_fasta/`, `target_regions.tsv`, `anchor_unit.fasta`, and `recommended_gene_body_range`) |
| `src/shared_kmers_memory.py` | Intersect canonical k-mer sets directly from individual copy FASTAs in memory (retaining only k-mers occurring strictly once per copy) |
| `src/bowtie_shared_specific.py` | Bowtie1 shared-specific panel construction |
| `src/build_single_copy_anchors.py` | Build pan-genome-verified, spatially spaced, GC-balanced single-copy anchor panels |
| `src/filter_target_specific_kmers.py` | Filter k-mers and write panel TSV/FASTA files |
| `src/query_mmap/build.sh` | Patch official KMC 3.2.4 API for read-only `mmap` suffix access and compile `query_mmap` |
| `src/query_panel_kmc_mmap.py` | Fast `query_mmap` panel lookup against single or batch sample KMC databases (with optional joint-panel membership splitting) |
| `src/estimate_depth_from_realcount_nb.py` | Estimate marker NB parameters and joint single-copy depth |
| `src/estimate_copy_from_realcount_depth.sh` | Estimate integer and continuous copy numbers from target counts and single-copy depth |
| `src/estimate_copy_lowdepth.py` | Unified (1x/5x/10x+) GC-corrected, chromosome-robust, Compound-Poisson-NB block-level Bayesian caller with outlier-block masking and `gene_body`/`unit_flank` boundary concordance fallback |
| `src/call_flanking_snps_kmc.py` | Alignment-free flanking SNP allele k-mer `PL` caller directly from sample KMC databases via `query_mmap` |
| `src/joint_ld_cn_genotype.py` | Joint Bayesian copy-number caller combining TKCN k-mer likelihoods with two-sided Li & Stephens flanking SNP/haplotype LD |

## Notes

- A KMC database consists of `.kmc_pre` and `.kmc_suf` files; always move or copy them together.
- The input for target shared k-mers must contain only the current target group, with one record per copy FASTA. Do not mix other targets into the same input directory.
- Validate k-mer panels using independent accessions or read datasets. Flag low-depth samples and copy estimates near half-integers as low confidence.
- The scripts in this directory cover candidate regions, k-mer-panel construction, and NB copy-number estimation. Generated `panels/` data are kept locally and excluded from Git.

## Test data

`test/TaFT-B1.fasta` is the anchor FASTA used by `filter_target_specific_kmers.py` to annotate k-mer positions in panel output and to apply `--min-spacing` thinning. It is not a complete reference genome and cannot be used as the `-f` input to `extract_sequences_by_region.sh`. `test/` also contains protein sequences, region lists, and sample/accession lists that can be used to check input formats. Before running the workflow, ensure that `samtools`, `bowtie`, `bowtie-build`, `kmc`, `miniprot`, and `query_mmap` (built via `bash src/query_mmap/build.sh` or set via `QUERY_MMAP_BIN`) are installed, and adjust commands for local paths as needed.
