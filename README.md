# TKCN

[中文文档](README_zh.md)

TKCN (Targeted K-mer Copy Number Profiling) estimates copy numbers for duplicated genes or multi-copy gene families across pan-genome assemblies and resequencing populations (1x, 5x, and 10x–30x+ WGS) using k-mers that are shared across target copies and strictly specific to their target genomic regions.

Using wheat `TaFT-B1` as an example, the unified workflow is:
**candidate-copy identification → conserved repeat-unit extraction → in-memory shared k-mer intersection → Bowtie1 specificity filtering & panel QC → pan-genome single-copy anchors → `query_mmap` read counting → unified GC-corrected, chromosome-robust, block-level Bayesian copy-number calling**.

## Method overview

For a target copy group `T`, define:

```text
K(copy)         = set of canonical ACGT k-mers occurring strictly once in one copy FASTA
target_shared   = intersection of K(copy) across every copy in the target group
S(target, j)    = shared k-mers with >=1 target hit and 0 off-target hits in reference j
target_specific = intersection of S(target, j) across all reference genomes
```

1. **Conserved repeat-unit extraction (`extract_repeat_units.py`)**: Automatically detects native tandem/dispersed repeat-unit boundaries across multi-copy pan-genome assemblies via banded collinear k-mer chaining (pure Python stdlib using FASTA `.fai` random access), projects the minimal conserved repeat core onto every pan-genome copy (including single-copy accessions), and reports the exact core gene-body interval (`recommended_gene_body_range`). Passing `--fixed-flank 0` switches cleanly to gene-body-only mode.
2. **In-memory target shared k-mers (`shared_kmers_memory.py`)**: Enumerates canonical k-mers from each copy FASTA, excludes any k-mer occurring `>= 2` times within any copy (eliminating within-copy tandem or inverted repeats), skips non-ACGT windows, and intersects the sets in memory without per-copy KMC databases.
3. **Pan-genome Bowtie1 specificity filtering & QC (`bowtie_shared_specific.py`, `filter_target_specific_kmers.py`)**: Maps a joint multi-target FASTA once to each complete, unmasked reference with Bowtie1 `-f -S -v 0 -a`, retains only k-mers hitting target intervals with zero off-target hits in every reference, and filters extreme GC, homopolymers, low Shannon entropy, and simple repeats while annotating exact anchor coordinates.
4. **Unified depth normalization & Bayesian calling (`build_single_copy_anchors.py`, `query_panel_kmc_mmap.py`, `estimate_copy_lowdepth.py`)**: Replaces small single-copy gene baselines with a genome-wide, spatially spaced (`>= 100 kb`), GC-balanced single-copy anchor panel. Sample KMC databases are queried via multithreaded read-only `mmap` (`query_mmap`). Copy numbers are inferred via Empirical Bayes GC-stratified depth curves, automatic aneuploid-chromosome exclusion, Compound-Poisson-NB variance decomposition, high-depth outlier-block masking, and `gene_body` vs `unit_flank` dual-region boundary concordance fallback.

## Dependencies

All core Python scripts in the unified workflow use **Python 3.6+ standard library only** (no `SciPy` or third-party Python packages required):

| Software | Purpose |
| --- | --- |
| `miniprot` | Search for candidate gene copies using protein sequences |
| `Bowtie1` (`bowtie`, `bowtie-build`) | All-hit exact mapping and reusable reference indexing |
| `KMC3` (`kmc`) | Build canonical k-mer databases from resequencing reads |
| `query_mmap` (`src/query_mmap/build.sh`, C++14 `g++`) | Multithreaded read-only `mmap` panel k-mer lookup directly against sample KMC databases (any canonical `k`) |
| `python3` (3.6+, stdlib only) & `bash` | Run all panel-construction, anchor, querying, and Bayesian calling scripts |
| `samtools` *(optional)* | Generate FASTA `.fai` indexes (`samtools faidx`) if reference `.fai` files do not already exist |

All scripts support `-h/--help`. If a binary is not on `PATH`, override its location with environment variables:

```bash
export MINIPROT_BIN=/path/to/miniprot
export BOWTIE_BIN=/path/to/bowtie
export BOWTIE_BUILD_BIN=/path/to/bowtie-build
export QUERY_MMAP_BIN=/path/to/query_mmap
```

## Input files

Prepare the target protein FASTA and two reusable tab-separated manifest tables:

1. **Reference genome manifest (`references.tsv`)** — reused by `extract_repeat_units.py`, `bowtie_shared_specific.py`, and `build_single_copy_anchors.py` (pre-index each FASTA once with `samtools faidx` for instant `.fai` slicing; leave `index_prefix` blank with a tab if Bowtie1 indexes do not exist yet):

```text
genome_id	fasta	index_prefix
CS	/data/genome/CS.fa	/data/bowtie_index/CS
JM47	/data/genome/JM47.fa	/data/bowtie_index/JM47
S4185	/data/genome/S4185.fa	/data/bowtie_index/S4185
```

2. **Candidate gene-body regions (`gene_body_regions.tsv`)** — curated from Step 1 `miniprot` hits, listing every target-group copy in every reference genome (supports `1-based-closed` and `0-based-half-open`; omitting a true target copy will cause its k-mers to be flagged as off-target during Bowtie1 screening):

```text
target_id	genome_id	reference_name	start	end	coordinate_system
TaFTB1_7B	CS	Chr7B	10013330	10014587	1-based-closed
TaFTB1_7B	CS	Chr7B	10025677	10026934	1-based-closed
TaFTB1_7B	CS	Chr7B	10038024	10039281	1-based-closed
TaFTB1_7B	JM47	Chr7B	9471577	9472834	1-based-closed
TaFTB1_7B	JM47	Chr7B	9510524	9511781	1-based-closed
```

---

## Step 1: Identify candidate gene copies

Run all commands from the `TKCN/` directory. Build a `miniprot` index and generate a GFF for each accession:

```bash
cd TKCN

bash src/run_miniport.sh \
  -q test/TaFT-B1_pep.fasta \
  -v CS \
  -g /data/genome/CS.fa \
  -o result/TaFT-B1_CS.gff \
  -t 16
```

You may omit `-g` by setting `GENOME_DIR=/data/genome`. Filter the per-accession GFF hits to retain only the target locus/subgenome (e.g. `Chr7B` for `TaFT-B1`, excluding homoeologous `Chr7A`/`Chr7D` hits) and assemble them into `gene_body_regions.tsv`.

---

## Step 2: Extract conserved full repeat units (or gene-body sequences)

Automatically detect native repeat-unit boundaries across multi-copy genomes and project the conserved repeat core onto every pan-genome copy (automatically handling reverse-strand inversions, varying tandem periods, single-copy accessions, and distant dispersed copies):

```bash
python3 src/extract_repeat_units.py \
  --references references.tsv \
  --gene-regions gene_body_regions.tsv \
  --anchor-genome CS \
  --out-dir target_7B/repeat_units
```

Outputs directly feed every downstream step:

```text
target_7B/repeat_units/split_fasta/       One FASTA per copy -> shared_kmers_memory.py --input-dir
target_7B/repeat_units/target_regions.tsv 6-column unit coords -> bowtie_shared_specific.py --regions
target_7B/repeat_units/anchor_unit.fasta  Anchor unit FASTA -> filter_target_specific_kmers.py --anchor-fasta
target_7B/repeat_units/repeat_units.tsv   Per-copy coordinates, strands, flanks, and gene offsets
target_7B/repeat_units/native_units.tsv   Native tandem/dispersed repeat periods per multi-copy genome
target_7B/repeat_units/summary.json       Summary including recommended_gene_body_range (e.g. "4617-5874")
```

> **Gene-body-only mode**: For long genes whose gene body alone already provides ample effective coverage at `>= 5x` (or for genome-wide batch runs where repeat-unit expansion is unnecessary), pass `--fixed-flank 0` to `extract_repeat_units.py`. It generates the exact same directory structure and manifests containing strictly the gene-body intervals.

---

## Step 3: Build a quality-filtered target-specific panel

### 3.1 Compute target shared k-mers in memory

```bash
python3 src/shared_kmers_memory.py \
  --input-dir target_7B/repeat_units/split_fasta \
  --pattern '*.fasta' \
  --target-id TaFTB1_7B \
  -k 31 \
  --out-dir target_7B/shared
```

Only canonical k-mers occurring strictly once in every copy FASTA are retained (automatically excluding within-copy micro-tandem or inverted repeats). Outputs:

```text
target_7B/shared/TaFTB1_7B_shared.k31.tsv  Headerless kmer/count table (count placeholder = 1)
target_7B/shared/TaFTB1_7B_shared.k31.fa   Shared canonical k-mers in FASTA format
target_7B/shared/per_copy.tsv              Per-copy sizes, within-copy repeats, running intersection
target_7B/shared/report.json               Provenance hashes, timing, and peak RSS
```

### 3.2 Batch shared-specific filtering with Bowtie1

Prepare `targets.tsv` (one row per target; multiple targets can be filtered in a single Bowtie1 pass per reference):

```text
target_id	shared_tsv
TaFTB1_7B	target_7B/shared/TaFTB1_7B_shared.k31.tsv
```

Run Bowtie1 `-f -S -v 0 -a` screening using `target_7B/repeat_units/target_regions.tsv` from Step 2:

```bash
python3 src/bowtie_shared_specific.py \
  --targets targets.tsv \
  --references references.tsv \
  --regions target_7B/repeat_units/target_regions.tsv \
  --out-dir bowtie_specific \
  -t 16
```

Existing Bowtie1 `.ebwt` / `.ebwtl` indexes listed in `references.tsv` are reused automatically; missing indexes are built once. Retained k-mers must have at least one full-interval target hit and zero off-target hits in every reference genome (`bowtie_specific/TaFTB1_7B.shared-specific.tsv`; `SUCCESS` marks completion).

### 3.3 Panel quality filtering and anchor annotation

Both gene-body panels and full repeat-unit panels **must** pass `filter_target_specific_kmers.py` with `--anchor-fasta`:
1. Removes noisy k-mers with extreme GC (`<35%` or `>70%`), long homopolymers (`>4 bp`), low Shannon entropy (`<1.6`), or perfect simple repeats (`period <= 6`);
2. Writes `anchor_start` and `anchor_end` coordinates into `.panel.tsv`, which are required by `estimate_copy_lowdepth.py` for spatial blocking and `--gene-body-range` dual-region concordance checks.

Because read-overlap autocorrelation is explicitly modeled by non-overlapping 500 bp blocks in Step 6, set **`--min-spacing 0`** to retain full coverage across the unit:

```bash
python3 src/filter_target_specific_kmers.py \
  bowtie_specific/TaFTB1_7B.shared-specific.tsv \
  --out-prefix target_7B/TaFTB1_7B.panel \
  --anchor-fasta target_7B/repeat_units/anchor_unit.fasta \
  --min-spacing 0 \
  --id-prefix TaFTB1_7B
```

Outputs:

```text
target_7B/TaFTB1_7B.panel.tsv         QC-passed k-mers with anchor coordinates -> estimate_copy_lowdepth.py --target-panel
target_7B/TaFTB1_7B.panel.fa          FASTA panel for read counting -> query_panel_kmc_mmap.py --panel
target_7B/TaFTB1_7B.panel.reject.tsv  Rejected k-mers and rejection reasons
```

---

## Step 4: Build pan-genome single-copy anchors (once per reference panel)

Build a single genome-wide, spatially spaced (`>= 100 kb`), GC-balanced panel of pan-genome-verified single-copy anchors. This panel is built **once** and reused across all target genes and cohorts:

```bash
python3 src/build_single_copy_anchors.py \
  --references references.tsv \
  --primary-genome CS \
  --out-dir single_copy_anchors \
  -k 31 --step 30000 --min-spacing 100000 --max-anchors 50000 -t 16
```

Outputs `single_copy_anchors/single_copy_anchors.k31.fa` (for `query_mmap`) and `single_copy_anchors/single_copy_anchors.k31.tsv` (with `chrom` and `gc_percent` metadata for GC stratification and aneuploid-chromosome filtering).

---

## Step 5: Resequencing KMC databases and fast `query_mmap` counting

First compile `query_mmap` once (or point `QUERY_MMAP_BIN` / `--query-mmap` to an existing binary):

```bash
bash src/query_mmap/build.sh
```

Build a canonical KMC database per resequencing sample (use `-ci1 -cs1000000000` with matching `k=31`; existing sample KMC databases can be reused directly):

```bash
mkdir -p sample_kmc kmc_tmp
printf '%s\n' sample_R1.fastq.gz sample_R2.fastq.gz > sample.reads.list

kmc -k31 -ci1 -cs1000000000 -fq -t16 \
  @sample.reads.list \
  sample_kmc/sample.k31 kmc_tmp
```

Query the single-copy anchor panel and QC-filtered target panel (`.panel.fa`) across all samples via read-only `mmap`:

```bash
# Query single-copy anchors (once per sample cohort; reuse across all target genes)
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel single_copy_anchors/single_copy_anchors.k31.fa \
  --out-dir counts_anchors \
  --workers 4 \
  --query-threads 16 \
  --skip-existing

# Query target panel (.panel.fa from Step 3.3)
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel target_7B/TaFTB1_7B.panel.fa \
  --out-dir counts_target \
  --workers 4 \
  --query-threads 8 \
  --skip-existing
```

When profiling many target genes simultaneously, merge anchor and target panels into one joint FASTA (`all_panels.k31.fa` + `membership.tsv`) and query each sample KMC database **once**, automatically splitting outputs into `<out-dir>/<role>/<gene_id>/<sample>.realcount.tsv`:

```bash
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel panels/joint_anchors_targets/all_panels.k31.fa \
  --membership panels/joint_anchors_targets/membership.tsv \
  --split-by-role \
  --out-dir counts_split \
  --workers 4 \
  --query-threads 16 \
  --skip-existing
```

Key `query_panel_kmc_mmap.py` features:
- `query_mmap` automatically detects each database's `kmer_length`, skips empty prefix buckets in RAM, sorts queries by physical `.kmc_suf` offset for monotonic I/O, and supports concurrent in-process lookup threads (`-t/--query-threads`, recommended `16–64` on network storage for large panels).
- `--skip-existing` safely resumes interrupted large-cohort batch jobs by skipping samples with complete, non-empty outputs.
- All panel k-mers (including count `0`) are written by default so zero-coverage blocks and `C = 0` deletions are modeled accurately; warnings are emitted if a database has `stored_min_count > 1` (e.g. `-ci2`) or counter saturation. Pass `--nonzero-only` to omit count-0 rows or `--save-raw` to retain the 5-column raw `query_mmap` output.

---

## Step 6: Unified multi-depth (1x / 5x / 10x+) GC-corrected block-level Bayesian copy-number calling

Run `estimate_copy_lowdepth.py` (Python 3.6+ stdlib only) using the anchor counts, anchor metadata, target counts, and QC-filtered `.panel.tsv`. For full repeat-unit panels, pass `recommended_gene_body_range` from Step 2 `summary.json` to `--gene-body-range` (omit `--gene-body-range` for gene-body-only panels):

```bash
python3 src/estimate_copy_lowdepth.py \
  --anchor-counts counts_anchors \
  --anchor-panel single_copy_anchors/single_copy_anchors.k31.tsv \
  --target-counts counts_target \
  --target-panel target_7B/TaFTB1_7B.panel.tsv \
  --gene-body-range 4617-5874 \
  --block-size 500 --fragment-span 300 --bg-error-rate 0.01 \
  --out TaFT-B1_calls.tsv \
  --posterior-out TaFT-B1_posteriors.tsv \
  --gc-profile-out TaFT-B1_gc_profile.tsv
```

Core statistical safeguards built into `estimate_copy_lowdepth.py`:
- **Aneuploid-chromosome exclusion**: When `--anchor-panel` is supplied, automatically flags and excludes monosomic/trisomic or large-SV chromosomes (`aneuploid_chroms=...`) from the single-copy baseline so chromosomal copy changes never bias depth normalization or inflate dispersion.
- **GC curve & Compound-Poisson-NB variance decomposition**: Fits an Empirical Bayes GC-stratified single-copy depth curve and decomposes anchor residual variance in log-space into constant Fano inflation `phi_overlap_est` (short-insert PE R1–R2 overlap or read duplicates) plus multiplicative NB dispersion `alpha_anchor_nb` (`Var(Y) = phi * mu + alpha_nb * mu^2`), numerically safe up to high-depth (`>= 10x–30x`) libraries and avoiding false `ci2_suspect` flags at high depth.
- **High-depth outlier-block masking** (active by default when block count `>= 8` and expected block fragments `>= 6.0`; disable via `--no-outlier-block-filter`): Masks isolated SNP/InDel/TE drop-out blocks (`< 0.25x` median) or unannotated repeat spikes (`> 2.5x` median) with quasi-NB `|Z| >= 3.0`, preventing flank polymorphism from biasing 5x/10x+ repeat-unit estimates while staying inactive at ~1x to avoid Poisson truncation bias.
- **`gene_body` vs `unit_flank` dual-region concordance & auto-fallback** (via `--gene-body-range` or a `region` column in `--target-panel`): Independently estimates `copy_estimate_gene`, `copy_estimate_flank`, and `region_diff_z`. Under default `--region-policy auto`, concordant samples merge the full repeat unit (`full_unit`) for maximum precision; samples with significant boundary discordance (`|diff| > 0.45` and `|Z| >= 3.0`, e.g. an uncharacterized shorter repeat unit) automatically fall back to `gene_body_fallback` and flag `unit_boundary_discordant(...)` (guarded by `--min-gene-eff-frags 5.0` so short genes at ~1x remain merged).
- **Calibrated discrete posteriors & `C = 0` error floor**: Aggregates target k-mers into non-overlapping spatial blocks (eliminating read-overlap likelihood overconfidence) and outputs MAP integer calls (`copy_call`), continuous GC-corrected estimates (`copy_estimate_gc`), calibrated posterior probabilities (`posterior_prob`), Bayes factors (`log10_bayes_factor`), confidence tiers (`HIGH`/`MEDIUM`/`LOW`), and full discrete posteriors (`--posterior-out`).

---

## Optional advanced workflow: Alignment-free flanking SNP / haplotype LD joint genotyping (~0.5x–1x cohorts)

For ultra-low-depth cohorts (~0.5x–1x) genotyped alongside a higher-depth reference panel with known copy numbers, TKCN provides a **100% alignment-free** flanking-LD joint HMM that reuses the already-built `-ci1` sample KMC databases (zero BWA/BAM alignments required):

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
  --kmer-posteriors TaFT-B1_posteriors.tsv \
  --chrom Chr7B \
  --target-pos 10147411 \
  --flank-bp 500000 \
  --exclude-start 10120000 --exclude-end 10180000 \
  --mode inbred \
  --out TaFT-B1_joint_ld_calls.tsv \
  --posterior-out TaFT-B1_joint_ld_posteriors.tsv \
  --loo-cv-out TaFT-B1_ref_ld_loocv.tsv
```

- `call_flanking_snps_kmc.py` selects isolated flanking biallelic SNPs (excluding CNV-interior PSVs and variants within `±(k//2 + 1)` bp), enforces strict single-copy allele k-mers via `--bowtie-index` (REF=1 hit, ALT=0 hits) and/or empirical reference KMC databases (`--ref-db-dir` with `--ref-depths` from `estimate_copy_lowdepth.py`), queries target `-ci1` KMC DBs in parallel via `query_mmap`, masks repeat-outlier counts, and outputs standard `GT:AD:PL` VCFs. Pass `--snp-panel TaFT-B1_flanking_snps_panel.tsv` to reuse a built SNP panel on future cohorts.
- `joint_ld_cn_genotype.py` (Python stdlib only) consumes raw low-depth `PL`/`GL` likelihoods (informative even at 1 read per SNP where hard `GT` is `./.`), evaluates reference-panel LD predictability via `--loo-cv-out`, supports `--mode inbred` (`O(M*K)`) and `--mode diploid` (`O(M*K^2)`), and applies a recurrent-CNV mutation floor (`--cnv-mut-rate 0.02`) so strong k-mer evidence overrides LD and flags putative recurrent/de novo CNV mutations (`ld_kmer_discordant`).

> **Note for GWAS & LD analyses**: For `>= 5x` populations where you plan to test CNV–SNP LD or conditional GWAS (identifying independent low-LD CNVs), use the direct k-mer calls from Step 6 (`estimate_copy_lowdepth.py`) as the primary genotypes to avoid circularity with flanking SNPs.

---

## Script index

| Script | Function |
| --- | --- |
| `src/run_miniport.sh` | Build a `miniprot` index and generate candidate gene-copy GFFs for one accession |
| `src/extract_repeat_units.py` | Automatically identify and extract pan-genome conserved full repeat units (or gene-body intervals with `--fixed-flank 0`), outputting `split_fasta/`, `target_regions.tsv`, `anchor_unit.fasta`, and `recommended_gene_body_range` |
| `src/shared_kmers_memory.py` | Intersect canonical k-mer sets directly from individual copy FASTAs in memory (retaining only k-mers occurring strictly once per copy) |
| `src/bowtie_shared_specific.py` | Multi-reference Bowtie1 `-v 0 -a` exact-hit screening to build shared-specific k-mer panels |
| `src/filter_target_specific_kmers.py` | Quality-filter shared-specific k-mers and annotate anchor coordinates (`.panel.tsv` & `.panel.fa`) |
| `src/build_single_copy_anchors.py` | Build pan-genome-verified, spatially spaced, GC-balanced genome-wide single-copy anchor panels |
| `src/query_mmap/build.sh` | Patch official KMC 3.2.4 API for read-only `mmap` suffix access and compile multithreaded `query_mmap` |
| `src/query_panel_kmc_mmap.py` | Fast multithreaded `query_mmap` panel lookup against sample KMC databases (with `--query-threads`, `--skip-existing`, and joint-panel `--membership` splitting) |
| `src/estimate_copy_lowdepth.py` | Unified (1x / 5x / 10x+) GC-corrected, aneuploidy-robust, Compound-Poisson-NB block-level Bayesian caller with outlier-block masking and `gene_body`/`unit_flank` concordance fallback |
| `src/call_flanking_snps_kmc.py` | *(Optional ~0.5x–1x)* Alignment-free flanking SNP allele k-mer `PL` caller directly from sample KMC databases via `query_mmap` |
| `src/joint_ld_cn_genotype.py` | *(Optional ~0.5x–1x)* Two-sided Li & Stephens haplotype HMM combining TKCN k-mer likelihoods with flanking SNP/LD |

## Notes

- A KMC database consists of `.kmc_pre` and `.kmc_suf` files; always move or copy them together.
- Keep each target's copy FASTAs in a dedicated directory with one sequence record per file; do not mix multiple targets into the same `shared_kmers_memory.py --input-dir`.
- Validate panels on independent assembled accessions or downsampled WGS reads, and inspect `qc_flags` (`aneuploid_chroms`, `outlier_blocks_masked`, `unit_boundary_discordant`, `ci2_suspect`) alongside `call_confidence` (`HIGH`/`MEDIUM`/`LOW`).
- Generated `panels/` artifacts are kept locally and excluded from Git.

## Test data & unit tests

`test/` includes sample `TaFT-B1` protein/sequence files, region examples, and unit tests covering the entire pipeline. Run the unit test suite with Python 3.6+ (standard library only):

```bash
python3 -m unittest discover -s test -v
```
