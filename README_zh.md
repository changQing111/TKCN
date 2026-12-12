# TKCN

[English README](README.md)

TKCN（Targeted K-mer Copy Number Profiling，靶向 k-mer 拷贝数分析）使用目标拷贝之间共有、且在泛基因组目标区域中严格特异的 k-mer，面向全深度范围（1×、5× 及 10×–30×+ WGS）精准估算重复基因或多拷贝基因家族的拷贝数。

本文以小麦 `TaFT-B1` 为例，介绍统一主流程：
**候选拷贝鉴定 → 共有完整拷贝单元提取 → 内存求共有 k-mer 交集 → Bowtie1 特异性筛选与 Panel 质控 → 全基因组稀疏单拷贝锚点构建 → `query_mmap` 多线程计数 → 统一 GC 校正与分块贝叶斯拷贝数分型**。

## 方法概述

对于目标拷贝组 `T`，定义：

```text
K(copy)         = 一个 copy FASTA 中恰好出现 1 次的 canonical ACGT k-mer 集合
target_shared   = 目标组中所有拷贝 K(copy) 的交集
S(target, j)    = 在参考基因组 j 中至少命中 1 个目标区域且无任何非目标命中的 shared k-mer
target_specific = 所有参考基因组 S(target, j) 的交集
```

1. **共有完整拷贝单元提取（`extract_repeat_units.py`）**：基于参考基因组 `.fai` 随机切片与带状共线 k-mer 链（纯 Python 标准库，无需外部比对器），自动鉴定多拷贝参考基因组中的原生串联/散在重复单元边界，将最小共有重复核心投影至泛基因组全部拷贝（含单拷贝品种），并自动计算核心基因体区间（`recommended_gene_body_range`）；如需纯基因体模式，传入 `--fixed-flank 0` 即可。
2. **内存目标共有 k-mer（`shared_kmers_memory.py`）**：直接从每个 copy FASTA 枚举 canonical k-mer，自动剔除在任一 copy 内出现 `≥ 2` 次的 k-mer（排除拷贝内部微串联重复或反向重复）、跳过含非 ACGT 碱基窗口，并在内存中直接取交集，无需为每个 copy 建立 KMC 库。
3. **跨泛基因组 Bowtie1 特异性筛选与质控（`bowtie_shared_specific.py`、`filter_target_specific_kmers.py`）**：将多个目标的 shared k-mer 自动合并成联合 FASTA，对每个未屏蔽完整参考基因组执行一次 Bowtie1 `-f -S -v 0 -a` 全命中精确比对，仅保留在全部参考基因组中均只命中目标区域且无任何非目标命中的 k-mer；随后过滤极端 GC、长同聚物、低 Shannon 熵及简单重复，并写入锚定坐标。
4. **统一深度标准化与分块贝叶斯分型（`build_single_copy_anchors.py`、`query_panel_kmc_mmap.py`、`estimate_copy_lowdepth.py`）**：以跨泛基因组验证的稀疏单拷贝锚点（间隔 ≥100 kb、覆盖全染色体与宽 GC 梯度）替代少量单拷贝基因基线；使用支持多线程只读 `mmap` 的 `query_mmap` 快速查询样本 KMC 库；最终通过经验贝叶斯 GC 分箱曲线、染色体非整倍体自动剔除、复合泊松-NB 方差分解、5×/10×+ 异常分块稳健过滤及 `gene_body` vs `unit_flank` 双区域边界自检回退，输出经校准的离散后验与整数拷贝数判定。

## 依赖软件

统一主流程中的全部 Python 脚本**仅依赖 Python 3.6+ 标准库**（无需安装 `SciPy` 或任何第三方 Python 包）：

| 软件 | 用途 |
| --- | --- |
| `miniprot` | 使用蛋白质序列搜索候选基因拷贝 |
| `Bowtie1`（`bowtie`、`bowtie-build`） | 全命中精确比对与可复用的参考基因组索引 |
| `KMC3`（`kmc`） | 为重测序 reads 构建 canonical k-mer 数据库 |
| `query_mmap`（`src/query_mmap/build.sh`、C++14 `g++`） | 基于多线程只读 `mmap` 直接在样本 KMC 库中高速查询 panel k-mer（自动适配任意 canonical `k`） |
| `python3`（3.6+ 标准库）与 `bash` | 运行拷贝单元提取、panel 构建、单拷贝锚点、计数与贝叶斯分型脚本 |
| `samtools` *（可选）* | 若参考基因组尚未建立 `.fai` 索引，用于运行一次 `samtools faidx` |

所有脚本均支持 `-h/--help`。如果程序不在 `PATH` 中，可通过环境变量指定路径：

```bash
export MINIPROT_BIN=/path/to/miniprot
export BOWTIE_BIN=/path/to/bowtie
export BOWTIE_BUILD_BIN=/path/to/bowtie-build
export QUERY_MMAP_BIN=/path/to/query_mmap
```

## 输入文件

准备目标蛋白质 FASTA 以及两张贯穿全流程的**制表符分隔**清单表：

1. **参考基因组清单（`references.tsv`）**——供 `extract_repeat_units.py`、`bowtie_shared_specific.py` 与 `build_single_copy_anchors.py` 复用（建议预先对每份参考 FASTA 运行一次 `samtools faidx` 生成 `.fai` 以实现毫秒级切片；若尚未建 Bowtie1 索引，可将 `index_prefix` 留空并保留该列 Tab）：

```text
genome_id	fasta	index_prefix
CS	/data/genome/CS.fa	/data/bowtie_index/CS
JM47	/data/genome/JM47.fa	/data/bowtie_index/JM47
S4185	/data/genome/S4185.fa	/data/bowtie_index/S4185
```

2. **候选基因体坐标表（`gene_body_regions.tsv`）**——由步骤 1 的 `miniprot` 结果筛选整理得到，列出每个参考基因组中属于当前目标组的全部拷贝坐标（支持 `1-based-closed` 和 `0-based-half-open`；遗漏真实目标拷贝会导致相应 k-mer 在 Bowtie1 筛选中被误判为非目标命中）：

```text
target_id	genome_id	reference_name	start	end	coordinate_system
TaFTB1_7B	CS	Chr7B	10013330	10014587	1-based-closed
TaFTB1_7B	CS	Chr7B	10025677	10026934	1-based-closed
TaFTB1_7B	CS	Chr7B	10038024	10039281	1-based-closed
TaFTB1_7B	JM47	Chr7B	9471577	9472834	1-based-closed
TaFTB1_7B	JM47	Chr7B	9510524	9511781	1-based-closed
```

---

## 步骤 1：鉴定候选基因拷贝

以下命令均在 `TKCN/` 目录中运行。为每个参考材料构建 `miniprot` 索引并生成比对 GFF：

```bash
cd TKCN

bash src/run_miniport.sh \
  -q test/TaFT-B1_pep.fasta \
  -v CS \
  -g /data/genome/CS.fa \
  -o result/TaFT-B1_CS.gff \
  -t 16
```

设置 `GENOME_DIR=/data/genome` 后可省略 `-g`。检查各材料 GFF 后，过滤保留目标染色体/亚基因组上的真实命中（如 `TaFT-B1` 的 `Chr7B`，剔除 `Chr7A`/`Chr7D` 同源命中及错误匹配），汇总整理为 `gene_body_regions.tsv`。

---

## 步骤 2：提取共有完整拷贝单元（或纯基因体序列）

从 `gene_body_regions.tsv` 出发，跨泛基因组自动鉴定各多拷贝品种的原生重复单元边界，并将最小共有保守核心投影至全部拷贝（自动兼容负链倒位拷贝、不同串联周期单倍型、单拷贝品种及远端散在拷贝）：

```bash
python3 src/extract_repeat_units.py \
  --references references.tsv \
  --gene-regions gene_body_regions.tsv \
  --anchor-genome CS \
  --out-dir target_7B/repeat_units
```

输出产物直接无缝衔接后续每一步：

```text
target_7B/repeat_units/split_fasta/       每份拷贝一个独立 FASTA -> shared_kmers_memory.py --input-dir
target_7B/repeat_units/target_regions.tsv 标准 6 列拷贝单元坐标表 -> bowtie_shared_specific.py --regions
target_7B/repeat_units/anchor_unit.fasta  主锚定拷贝单元 FASTA -> filter_target_specific_kmers.py --anchor-fasta
target_7B/repeat_units/repeat_units.tsv   逐拷贝单元坐标、链方向、侧翼长度与基因体相对位置
target_7B/repeat_units/native_units.tsv   各多拷贝基因组原生串联/散在重复周期与断点汇总
target_7B/repeat_units/summary.json       包含 recommended_gene_body_range（如 "4617-5874"）
```

> **纯基因体模式**：对于基因体本身长度充足（`≥ 5×` 已有足够有效读段）或全基因组批量分析无需扩展重复单元的场景，直接给 `extract_repeat_units.py` 加上 `--fixed-flank 0`，即可输出完全一致的目录结构与清单文件（仅包含基因体区间）。

---

## 步骤 3：构建经质量过滤的目标特异性 Panel

### 3.1 内存中计算目标组共有 k-mer

```bash
python3 src/shared_kmers_memory.py \
  --input-dir target_7B/repeat_units/split_fasta \
  --pattern '*.fasta' \
  --target-id TaFTB1_7B \
  -k 31 \
  --out-dir target_7B/shared
```

仅保留在每个 copy FASTA 中严格恰好出现 1 次的 canonical k-mer（自动剔除拷贝内部微串联重复或反向重复）。输出文件：

```text
target_7B/shared/TaFTB1_7B_shared.k31.tsv  无表头 kmer/count 两列（count 恒为 1 占位）
target_7B/shared/TaFTB1_7B_shared.k31.fa   共有 canonical k-mer FASTA
target_7B/shared/per_copy.tsv              逐拷贝长度、拷贝内重复 k-mer 数与运行交集大小
target_7B/shared/report.json               输入哈希、统计指标、耗时及峰值内存
```

### 3.2 Bowtie1 批量筛选共有特异性 k-mer

准备 `targets.tsv`（每个目标一行；多个目标可合并后在每个参考基因组上一次完成比对筛选）：

```text
target_id	shared_tsv
TaFTB1_7B	target_7B/shared/TaFTB1_7B_shared.k31.tsv
```

使用步骤 2 自动生成的 `target_7B/repeat_units/target_regions.tsv` 执行 Bowtie1 `-f -S -v 0 -a` 排他筛选：

```bash
python3 src/bowtie_shared_specific.py \
  --targets targets.tsv \
  --references references.tsv \
  --regions target_7B/repeat_units/target_regions.tsv \
  --out-dir bowtie_specific \
  -t 16
```

`references.tsv` 中已有的 `.ebwt` / `.ebwtl` 索引会被直接复用，缺失时自动建立。仅保留在每个参考基因组中均至少命中 1 次目标区域且无任何非目标命中的 k-mer（输出 `bowtie_specific/TaFTB1_7B.shared-specific.tsv`，`SUCCESS` 标志全部参考成功完成）。

### 3.3 Panel 质量过滤与锚定坐标标注

无论是纯基因体还是完整拷贝单元，**均必须**通过 `filter_target_specific_kmers.py`（配合 `--anchor-fasta`）处理：
1. 剔除极端 GC（`<35%` 或 `>70%`）、长同聚物（`>4 bp`）、低 Shannon 熵（`<1.6`）和简单微卫星重复（周期 `≤6`）等高噪 k-mer；
2. 向 `.panel.tsv` 写入 `anchor_start` 与 `anchor_end` 坐标，供步骤 6 `estimate_copy_lowdepth.py` 做空间分块与 `--gene-body-range` 双区域一致性检验。

由于步骤 6 的非重叠 500 bp 分块模型已显式消除相邻 k-mer 的读长重叠自相关，过滤时建议设为 **`--min-spacing 0`** 以最大化保留有效覆盖度：

```bash
python3 src/filter_target_specific_kmers.py \
  bowtie_specific/TaFTB1_7B.shared-specific.tsv \
  --out-prefix target_7B/TaFTB1_7B.panel \
  --anchor-fasta target_7B/repeat_units/anchor_unit.fasta \
  --min-spacing 0 \
  --id-prefix TaFTB1_7B
```

输出文件：

```text
target_7B/TaFTB1_7B.panel.tsv         质控后 k-mer 与锚定坐标 -> estimate_copy_lowdepth.py --target-panel
target_7B/TaFTB1_7B.panel.fa          用于 reads 计数的 FASTA -> query_panel_kmc_mmap.py --panel
target_7B/TaFTB1_7B.panel.reject.tsv  被过滤的 k-mer 及剔除原因
```

---

## 步骤 4：构建全基因组稀疏单拷贝锚点（全基因组仅需建一次）

基于泛基因组 Bowtie1 索引构建空间独立（间隔 `≥ 100 kb`）、覆盖全染色体与宽 GC 梯度的单拷贝锚点 panel。该锚点集对同一参考泛基因组**只需构建一次**，可供全基因组所有多拷贝基因与所有群体样本无限复用：

```bash
python3 src/build_single_copy_anchors.py \
  --references references.tsv \
  --primary-genome CS \
  --out-dir single_copy_anchors \
  -k 31 --step 30000 --min-spacing 100000 --max-anchors 50000 -t 16
```

输出 `single_copy_anchors/single_copy_anchors.k31.fa`（供 `query_mmap` 查询）及 `single_copy_anchors/single_copy_anchors.k31.tsv`（含 `chrom` 与 `gc_percent` 信息，用于 GC 分层与非整倍体过滤）。

---

## 步骤 5：重测序 KMC 建库与 `query_mmap` 多线程计数

首次运行前编译一次 `query_mmap`（或通过 `QUERY_MMAP_BIN` / `--query-mmap` 指定已有可执行文件）：

```bash
bash src/query_mmap/build.sh
```

为每个重测序样本构建 canonical KMC 数据库（推荐 `-ci1 -cs1000000000` 并与 panel 使用一致的 `k=31`；已有样本 KMC 库可直接复用）：

```bash
mkdir -p sample_kmc kmc_tmp
printf '%s\n' sample_R1.fastq.gz sample_R2.fastq.gz > sample.reads.list

kmc -k31 -ci1 -cs1000000000 -fq -t16 \
  @sample.reads.list \
  sample_kmc/sample.k31 kmc_tmp
```

通过多线程只读 `mmap` 批量查询单拷贝锚点与经质量过滤的目标 panel（`.panel.fa`）：

```bash
# 查询全基因组单拷贝锚点（每批样本只需查一次，所有目标基因复用）
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel single_copy_anchors/single_copy_anchors.k31.fa \
  --out-dir counts_anchors \
  --workers 4 \
  --query-threads 16 \
  --skip-existing

# 查询经质量过滤的目标 panel（步骤 3.3 生成的 .panel.fa）
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel target_7B/TaFTB1_7B.panel.fa \
  --out-dir counts_target \
  --workers 4 \
  --query-threads 8 \
  --skip-existing
```

全基因组多基因批量分型时，可将单拷贝锚点与多个目标 panel 合并为一份联合 FASTA（`all_panels.k31.fa` + `membership.tsv`），每个样本 KMC 库仅查询一次并自动按 `<out-dir>/<role>/<gene_id>/<sample>.realcount.tsv` 拆分输出：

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

`query_panel_kmc_mmap.py` 核心特性：
- `query_mmap` 自动读取数据库的 `kmer_length`、在内存中跳过空前缀桶并按 `.kmc_suf` 物理偏移排序查找，同时支持单进程内并发查找线程（`-t/--query-threads`，网络存储大 panel 推荐设为 `16–64`）。
- `--skip-existing` 支持大规模群体任务中断后安全断点续跑（跳过已有完整非空输出的样本）。
- 默认输出完整 panel 计数（保留 `0` 计数，确保零覆盖块和 `C = 0` 缺失准确建模），并在样本库为 `stored_min_count > 1`（如 `-ci2`）或计数饱和时自动告警；如需省略 0 计数行可加 `--nonzero-only`，如需保留 5 列原始输出可加 `--save-raw`。

---

## 步骤 6：统一多深度（1× / 5× / 10×+）GC 校正与分块贝叶斯拷贝数分型

运行 `estimate_copy_lowdepth.py`（纯 Python 3.6+ 标准库）。使用完整拷贝单元 panel 时，将步骤 2 `summary.json` 输出的 `recommended_gene_body_range` 填入 `--gene-body-range`（若为纯基因体 panel 则直接省略 `--gene-body-range`）：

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

`estimate_copy_lowdepth.py` 内置 5 大统计保护机制：
- **染色体非整倍体稳健过滤**：传入 `--anchor-panel` 时，自动检测并从单拷贝基线中剔除单体/三体或大片段 SV 引起的异常染色体（在 `qc_flags` 中标记 `aneuploid_chroms=...`），防止染色体倍性异常拖偏基线或虚增过离散度。
- **GC 分箱深度曲线与复合泊松-NB 方差分解**：拟合经验贝叶斯 GC 分箱单拷贝深度曲线，并在全对数空间将锚点残差方差分解为常数 Fano 因子 `phi_overlap_est`（捕捉短插入片段 PE R1–R2 重叠或读段重复）与乘性覆盖过离散 `alpha_anchor_nb`（$\mathrm{Var}(Y) = \phi \mu + \alpha_{\mathrm{nb}} \mu^2$），稳定支持 10×–30×+ 高深度库且避免高深度 `-ci1` 误报 `ci2_suspect`。
- **5×/10×+ 异常分块稳健过滤**（默认在分块数 `≥ 8` 且单块期望有效片段 `≥ 6.0` 时自动启用；可通过 `--no-outlier-block-filter` 关闭）：联合相对比值（`< 0.25×` 跌零块或 `> 2.5×` 重复尖峰块）与准 NB 显著性检验（`|Z| ≥ 3.0`），精准屏蔽完整拷贝单元侧翼中由未组装品种新 SNP/InDel/TE 插入引起的局部 drop-out 或微重复尖峰，同时在 ~1× 低深度下自动静默以杜绝泊松截断偏差。
- **`gene_body` vs `unit_flank` 双区域边界一致性自检与自动回退**（通过 `--gene-body-range` 或 panel TSV 中的 `region` 列启用）：独立估算 `copy_estimate_gene`、`copy_estimate_flank` 及差异检验 `region_diff_z`。默认 `--region-policy auto` 下，一致样本合并完整单元（`full_unit`）获得最高精度；若检测到显著边界不一致（`|diff| > 0.45` 且 `|Z| ≥ 3.0`，如未组装材料携带更短的新型串联重复单元），自动回退以 `gene_body` 判读（`gene_body_fallback`）并在 `qc_flags` 中标记 `unit_boundary_discordant(...)`（受 `--min-gene-eff-frags 5.0` 保护，避免 ~1× 短基因误触发回退）。
- **经校准的离散后验与 `C = 0` 背景底噪**：将目标 k-mer 聚合到非重叠空间区块消除读长重叠导致的置信度虚高，输出整数判定（`copy_call`）、GC 校正连续估计（`copy_estimate_gc`）、后验概率（`posterior_prob`）、贝叶斯因子（`log10_bayes_factor`）、置信度分级（`HIGH`/`MEDIUM`/`LOW`）及完整离散后验分布（`--posterior-out`）。

---

## 可选进阶：极低深度（~0.5×–1×）全免比对侧翼 SNP / 单倍型 LD 联合分型

对于具备高深度已知拷贝数参考群体的极低深度测序群体（~0.5×–1×），可直接复用样本已建好的 `-ci1` KMC 数据库，**全程无需 BWA 比对与 BAM 文件**完成侧翼 SNP `PL` 提取与双向 Li & Stephens 单倍型 HMM 联合分型：

```bash
# 1) 基于 query_mmap 直接从低深度 -ci1 KMC 库免比对提取侧翼单拷贝 SNP 基因型似然（GT:AD:PL）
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

# 2) 双向 Li & Stephens 单倍型拷贝 HMM 联合 k-mer 似然与侧翼 SNP PL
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

- `call_flanking_snps_kmc.py` 自动从参考 VCF 与基因组 FASTA 筛选两侧翼隔离双等位 SNP（避开 CNV 内部 PSV 以及 `±(k//2 + 1)` bp 内相邻变异），通过 `--bowtie-index`（REF=1 次命中、ALT=0 次命中）和/或参考样本 KMC 库（`--ref-db-dir` 配合 `--ref-depths`）过滤重复泄漏，并行调用 `query_mmap` 提取 `(c_ref, c_alt)` 并输出标准 `GT:AD:PL` 合并 VCF；后续批次可直接传 `--snp-panel TaFT-B1_flanking_snps_panel.tsv` 秒级复用。
- `joint_ld_cn_genotype.py`（纯 Python 标准库）优先读取低深度原始 `PL`/`GL` 基因型似然，支持 `--loo-cv-out` 留一法预评估侧翼 LD 预测力、支持自交系 `--mode inbred`（`O(M*K)`）与杂合二倍体 `--mode diploid`（`O(M*K^2)`），并内置复发 CNV 突变平滑底噪（`--cnv-mut-rate 0.02`），允许强 k-mer 证据覆盖 LD 先验并标记潜在新发/复发拷贝变异（`ld_kmer_discordant`）。

> **GWAS 与 LD 分析提示**：对于 `≥ 5×` 群体，若下游拟开展 CNV–SNP 连锁不平衡评估或条件 GWAS（发掘独立于侧翼 SNP 的低 LD 主效 CNV），请直接使用步骤 6 的纯 k-mer 分型结果（`estimate_copy_lowdepth.py`）作为主基因型，以彻底杜绝信息泄露与循环论证。

---

## 脚本索引

| 脚本 | 功能 |
| --- | --- |
| `src/run_miniport.sh` | 为单个参考材料构建 `miniprot` 索引并生成候选基因拷贝 GFF |
| `src/extract_repeat_units.py` | 跨泛基因组自动鉴定并提取共有完整拷贝单元序列（加 `--fixed-flank 0` 切换纯基因体模式），输出 `split_fasta/`、`target_regions.tsv`、`anchor_unit.fasta` 及 `recommended_gene_body_range` |
| `src/shared_kmers_memory.py` | 直接从独立 copy FASTA 在内存中求 canonical k-mer 交集（仅保留每拷贝恰好出现 1 次的 k-mer） |
| `src/bowtie_shared_specific.py` | 跨参考基因组 Bowtie1 `-v 0 -a` 全命中区域筛选，构建 shared-specific panel |
| `src/filter_target_specific_kmers.py` | 对 shared-specific k-mer 执行序列质量过滤并写入锚定坐标（输出 `.panel.tsv` 与 `.panel.fa`） |
| `src/build_single_copy_anchors.py` | 构建跨泛基因组验证、空间独立且 GC 均衡的全基因组单拷贝锚点 panel |
| `src/query_mmap/build.sh` | 对官方 KMC 3.2.4 API 应用只读 `mmap` 补丁并编译多线程 `query_mmap` |
| `src/query_panel_kmc_mmap.py` | 基于 `query_mmap` 高速查询样本 KMC 数据库（支持 `--query-threads`、`--skip-existing` 及联合 panel `--membership` 拆分） |
| `src/estimate_copy_lowdepth.py` | 统一多深度（1× / 5× / 10×+）GC 校正、非整倍体稳健、复合泊松-NB 分块贝叶斯分型（含异常分块过滤与 `gene_body`/`unit_flank` 双区域自检回退） |
| `src/call_flanking_snps_kmc.py` | *（~0.5×–1× 可选）* 基于 `query_mmap` 从样本 KMC 库免比对提取侧翼单拷贝 SNP 基因型似然（`GT:AD:PL`） |
| `src/joint_ld_cn_genotype.py` | *（~0.5×–1× 可选）* 基于双向 Li & Stephens 单倍型 HMM 联合 TKCN k-mer 似然与侧翼 SNP/LD |

## 注意事项

- 一个 KMC 数据库由 `.kmc_pre` 和 `.kmc_suf` 两个文件组成，移动或复制时必须成对处理。
- 用于计算目标共有 k-mer 的输入目录只能包含当前目标组，每个 copy FASTA 恰好一条非空序列记录，不要混入其他目标。
- 建议使用独立组装材料或降采样重测序数据验证 panel，并在下游分析中结合 `call_confidence`（`HIGH`/`MEDIUM`/`LOW`）与 `qc_flags`（`aneuploid_chroms`、`outlier_blocks_masked`、`unit_boundary_discordant`、`ci2_suspect`）进行质控。
- 生成的 `panels/` 数据保留在本地，已从 Git 中排除。

## 测试数据与单元测试

`test/` 目录包含 `TaFT-B1` 示例蛋白/序列文件、区域样例以及覆盖全流程的单元测试套件。直接使用 Python 3.6+（标准库）即可运行全部测试：

```bash
python3 -m unittest discover -s test -v
```
