# TKCN

[English README](README.md)

TKCN（Targeted K-mer Copy Number Profiling，靶向 k-mer 拷贝数分析）使用目标拷贝之间共有、且在基因组目标区域中特异的 k-mer，估算重复基因或多拷贝基因家族的拷贝数。本文以小麦 `TaFT-B1` 为例，介绍完整流程：候选拷贝鉴定 → 序列提取 → 内存求共有 k-mer 交集 → Bowtie1 特异性筛选 → panel 质控 → 重测序 reads 计数 → 拷贝数估算。

## 方法概述

对于目标拷贝组 `T`，定义：

```text
K(copy) = 一个 copy FASTA 中恰好出现 1 次的 canonical ACGT k-mer 集合
target_shared = 目标组中所有拷贝 K(copy) 的交集
S(target,j) = 在参考 j 中至少命中一个目标区域，且无任何非目标命中的 shared k-mer
target_specific = 所有参考基因组 S(target,j) 的交集
```

`shared_kmers_memory.py` 直接从每个 copy FASTA 枚举 canonical k-mer（序列及其反向互补序列中字典序较小者），过滤掉在任一 copy 内出现 `≥ 2` 次的 k-mer（排除拷贝内部的微串联重复或反向重复），随后逐个在内存中取交集；包含非 ACGT 碱基的窗口会被跳过，无需为每个 copy 构建 KMC 数据库。

`bowtie_shared_specific.py` 将多个目标的 shared k-mer 自动合并成带目标标识的联合 FASTA，对每个未屏蔽的完整参考基因组各执行一次 Bowtie1 `-f -S -v 0 -a` 比对，检查正反链的全部精确命中。在每个参考中，保留的 k-mer 必须至少命中一个目标区域，且没有任何非目标区域命中；每次命中的完整区间必须落在同一目标的某一个区域内。最后对各参考的保留集合取交集，得到 shared-specific panel。该步骤替代原来的基因组屏蔽、背景 k-mer 并集及基因组差集运算，参考基因组的 Bowtie1 索引可重复使用。

## 依赖软件

需要安装以下软件：

| 软件 | 用途 |
| --- | --- |
| `miniprot` | 使用蛋白质序列搜索候选基因拷贝 |
| `samtools` | 按基因组区域提取 FASTA 序列 |
| `Bowtie1` (`bowtie`, `bowtie-build`) | 全命中精确比对和参考索引 |
| `KMC3`（`kmc`） | 为重测序 reads 构建 canonical k-mer 数据库（panel 查询已由 `query_mmap` 完成） |
| `query_mmap`（`src/query_mmap/build.sh`、C++14 `g++`） | 基于只读 `mmap` 直接在样本 KMC 数据库中快速查询 panel k-mer（自动适配数据库 `k` 值并按 `.kmc_suf` 物理位置排序查询），无需构建 panel KMC 库或全盘扫描 `.kmc_suf` |
| `bash`、GNU `awk`、`python3`、`SciPy` | 运行辅助脚本、NB 模型、panel 过滤和 `query_mmap` 封装；内存交集、Bowtie1 与 `query_panel_kmc_mmap.py` 仅使用 Python 标准库 |

所有脚本均支持 `-h/--help`。如果程序不在 `PATH` 中，可通过环境变量指定其位置：

```bash
export MINIPROT_BIN=/path/to/miniprot
export SAMTOOLS_BIN=/path/to/samtools
export BOWTIE_BIN=/home/changq/my_data/bio_soft/bowtie-1.3.1-linux-x86_64/bowtie
export BOWTIE_BUILD_BIN=/home/changq/my_data/bio_soft/bowtie-1.3.1-linux-x86_64/bowtie-build
export QUERY_MMAP_BIN=/path/to/query_mmap
```

## 输入文件

### 蛋白质序列和参考基因组

准备目标蛋白质 FASTA，以及每个材料各自的参考基因组 FASTA。例如：

```text
test/TaFT-B1_pep.fasta
/data/genome/CS.fa
/data/genome/JM47.fa
/data/genome/S4185.fa
```

蛋白质比对结果必须手动或通过脚本过滤：保留目标染色体（`TaFT-B1` 示例中为 `Chr7B`）上的命中，并排除同源染色体上的命中和明显错误的匹配。

### 区域文件

`extract_sequences_by_region.sh` 使用每行一个区域的格式，坐标为从 1 开始的闭区间：

```text
Chr7B:10013330-10014587
Chr7B:10025677-10026934
Chr7B:10038024-10039281
```

这些区域文件用于提取序列。Bowtie 筛选使用下文带 target_id、genome_id 和坐标系统的区域表；应列出每个参考中属于该目标的全部 copy。遗漏目标 copy 会使相关 k-mer 被判为非目标命中。

### 拷贝分组表

建议维护一个以制表符分隔的 `all_candidate_copy_list.tsv` 文件：

```text
copy_id sample group fasta
CS_Chr7B_copy01 CS 7B copy_fasta/CS_Chr7B_copy01.fasta
JM47_Chr7B_copy01 JM47 7B copy_fasta/JM47_Chr7B_copy01.fasta
CS_Chr7A_copy01 CS 7A copy_fasta/CS_Chr7A_copy01.fasta
```

第一行为表头。在以下示例中，`group` 也可以表示亚基因组、功能类别或单倍型分组。每个拷贝必须分别保存为独立的 FASTA 文件，且每个文件恰好包含一条非空序列记录；这些 FASTA 文件直接用于内存交集计算。

## 快速开始：鉴定候选拷贝

以下命令均在 `TKCN/` 目录中运行。首先，为每个材料构建 miniprot 索引并生成 GFF：

```bash
cd TKCN

bash src/run_miniport.sh \
  -q test/TaFT-B1_pep.fasta \
  -v CS \
  -g /data/genome/CS.fa \
  -o result/TaFT-B1_CS.gff \
  -t 16
```

设置 `GENOME_DIR=/data/genome` 后可以省略 `-g`。检查多个材料的 GFF 文件后，为每个材料准备候选区域文件，并移除同源染色体上不需要的命中。

## 提取拷贝序列

该脚本会同时生成一个包含所有指定区域的 FASTA，以及每个区域各自独立的 FASTA。`-p` 用于指定拆分序列的文件名前缀；其父目录必须已存在：

```bash
mkdir -p test/TaFT-B1_split_fasta result

bash src/extract_sequences_by_region.sh \
  -f /data/genome/CS.fa \
  -r test/TaFT-B1_CS_region.txt \
  -o result/TaFT-B1_CS_region.fa \
  -p test/TaFT-B1_split_fasta/CS
```

输出文件名示例如下：

```text
test/TaFT-B1_split_fasta/CS_Chr7B_10013330_10014587.fasta
```

将这些拆分 FASTA 文件的路径加入 `all_candidate_copy_list.tsv`。

## 构建目标特异性 panel

### 在内存中计算目标组共有 k-mer

将当前目标组的 copy FASTA 单独放入一个目录，然后运行 `shared_kmers_memory.py`。本示例中，分组表的 FASTA 路径相对于运行命令的 `TKCN/` 目录；用 `readlink -f` 将软链接源转换为绝对路径：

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

`--pattern` 为不递归匹配的 glob，默认 `*.fasta`；每个匹配文件必须恰好包含一个 copy，长度至少为 `k`。每个目标使用独立、干净的输入目录，每次运行使用尚不存在的输出目录。多个目标分别计算，进入联合 Bowtie1 筛选前统一使用相同的 `k`。内存需求取决于单个 copy 的去重 k-mer 集合及其运行交集，无需构建全基因组 k-mer 数据库。

```text
target_7B/shared/TaFTB1_7B_shared.k31.tsv  无表头 kmer/count 两列，count 恒为 1
target_7B/shared/TaFTB1_7B_shared.k31.fa   共有 canonical k-mer FASTA
target_7B/shared/per_copy.tsv             每个 copy 的大小、拷贝内重复 k-mer 数、跳过窗口数及运行交集大小
target_7B/shared/report.json              输入路径与哈希、k、copy 数、拷贝内重复统计、耗时和峰值内存
```

仅保留在每个 copy FASTA 中恰好出现 1 次的 canonical k-mer（自动剔除拷贝内部多态性微串联重复或反向重复）。TSV 中的 `1` 仅作两列格式占位，不是重测序深度。若交集为空，仍会输出空的 TSV/FASTA，继续前应检查报告。该 TSV 可直接作为 Bowtie1 脚本的两列输入，无需 KMC 建库或 dump 转换。

### Bowtie1 批量筛选共有特异性 k-mer

准备以下三个**制表符分隔**的表（示例中的空格需替换成 Tab）。路径相对于各自清单文件所在目录。每个目标一行，`shared_tsv` 为 `shared_kmers_memory.py` 输出的两列 TSV；所有目标使用相同 k。脚本会从这些 TSV 自动生成 `all_targets.shared.fa`，无需手动拼接 FASTA。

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

区域坐标仅用于演示，请替换为各参考中全部目标 copy 的实际坐标。支持 `1-based-closed` 和 `0-based-half-open`，染色体名称必须与参考一致；必须提供每个目标×参考的区域。已有完整 Bowtie1 `.ebwt` 或 `.ebwtl` 索引会被复用；缺失时由 `bowtie-build` 自动建立。`index_prefix` 可留空（保留该列 Tab），此时在输出目录中建索引。

```bash
python3 src/bowtie_shared_specific.py \
  --targets targets.tsv \
  --references references.tsv \
  --regions target_regions.tsv \
  --out-dir bowtie_specific -t 16
```

输出 `bowtie_specific/<target>.shared-specific.tsv`（无表头 `kmer count`，保留输入计数）及 FASTA，可直接进入下述质量过滤。`classification.tsv` 包含每个参考的 `target_only`、`non_target_only`、`mixed`、`unmapped` 状态和保留标志；`<genome>.hits.tsv` 记录每条命中的 0-based half-open 区间和链方向。`summary.tsv` 汇总数量，`SUCCESS` 标志全部参考成功完成；失败目录不可用作最终结果。输出目录必须不存在；用新目录重跑。默认删除成功解析后的 SAM，可用 `--keep-sam` 保留。没有任何命中也会被剔除；多次目标内命中允许保留。

### Panel 质量过滤

将 Bowtie1 输出的 shared-specific TSV 过滤为适合 reads 计数的 TSV 和 FASTA panel：

```bash
python3 src/filter_target_specific_kmers.py \
  bowtie_specific/TaFTB1_7B.shared-specific.tsv \
  --out-prefix target_7B/TaFTB1_7B.panel \
  --anchor-fasta test/TaFT-B1.fasta \
  --min-spacing 10 \
  --id-prefix TaFTB1_7B
```

输出文件：

```text
TaFTB1_7B.panel.tsv         保留的 k-mer 及其质量指标
TaFTB1_7B.panel.fa          用于 reads 计数的 FASTA panel
TaFTB1_7B.panel.reject.tsv  被过滤的 k-mer 及过滤原因
```

默认情况下，脚本会根据 GC 含量、长同聚物、低 Shannon 熵和简单重复过滤 k-mer。可通过 `--min-gc`、`--max-gc`、`--max-homopolymer`、`--min-entropy` 和 `--max-repeat-period` 调整阈值。

## Reads 计数与拷贝数估算

构建 panel 后，使用 KMC 统计每个重测序样本中的 k-mer，并准备以下两类计数表：

```text
single_copy_gene_kmer_num/<marker>/*.realcount.tsv
multi_copy_gene_kmer_num/TaFT-B1_copy_num/*.realcount.tsv
```

每个计数表应为无表头的两列 TSV（`kmer`、数值型 `count`）；文件名中的样本名称将成为输出中的 `sample`。

首先编译一次 `query_mmap`（或通过 `QUERY_MMAP_BIN` / `--query-mmap` 指定已有的 `query_mmap` 可执行文件）：

```bash
bash src/query_mmap/build.sh
```

随后为每个重测序样本构建 canonical 31-mer KMC 数据库（或直接复用已有样本 KMC 库），并使用只读 `mmap` 直接查询 panel FASTA：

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

对于多样本批量查询或联合 panel（如 `all_panels.k31.fa` 与 `membership.tsv`），可并行对每个样本库仅查询一次并直接拆分为逐基因计数表：

```bash
# 单 panel 批量查询
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel target_7B/TaFTB1_7B.panel.fa \
  --out-dir sample_count \
  --workers 4

# 联合 panel 批量查询，并按 <out-dir>/<role>/<gene_id>/<sample>.realcount.tsv 拆分
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc \
  --panel panels/joint_single5_multi_all/all_panels.k31.fa \
  --membership panels/joint_single5_multi_all/membership.tsv \
  --split-by-role \
  --out-dir sample_count_split \
  --workers 4
```

`query_mmap` 复用官方 KMC 3.2.4 C++ API 的签名、前缀表和二分查找逻辑，仅将后缀数组改为 Linux 只读 `mmap`（`MADV_RANDOM`）。程序会自动读取数据库的 `kmer_length`（支持任意 canonical 计数 KMC 库的 `k` 值，不再限制为 `k=31`），并在查询前通过内存前缀表跳过空桶、按 `.kmc_suf` 物理偏移排序后再单调顺序查找（同时保持原始 FASTA 顺序输出），无需整库扫描或构建中间 panel/交集 KMC 数据库。

默认情况下，`query_panel_kmc_mmap.py` 会输出完整 panel 的 canonical k-mer 计数（包含未检出的 `0` 计数，按 canonical k-mer 字典序排序），并在样本库存在 `stored_min_count > 1`（例如 `-ci2`，此时 `0` 表示 `< stored_min_count` 而非严格为 0）或计数触及 `counter_bytes` 上限时自动告警。如需跳过计数为 0 的 k-mer，可添加 `--nonzero-only`；如需保留 5 列原始 `query_mmap` 输出（`kmer_id`、`sequence`、`stored_count`、`stored_min_count`、`counter_bytes`），可使用 `--raw-out` 或 `--save-raw`。构建样本 KMC 数据库时应与 panel 使用一致的 canonical `k`（如 `k=31`）并设置足够的计数容量（`-cs1000000000`）；先前过滤或计数饱和造成的损失无法恢复。

如果项目已有 reads 计数流程，可直接使用其生成的 `*.realcount.tsv` 文件，无需再次计数。

### 1. 估算单拷贝标记的 NB 深度

首先，为每个样本中的每个标记估算 NB/Poisson 模型参数：

```bash
cd TKCN

python3 src/estimate_depth_from_realcount_nb.py marker \
  ../single_copy_gene_kmer_num/*/*.realcount.tsv \
  > ../single_copy_gene_kmer_num/single_copy_marker_nb.tsv
```

然后使用多个标记，联合估算每个样本的单拷贝深度：

```bash
python3 src/estimate_depth_from_realcount_nb.py joint \
  --marker-stats ../single_copy_gene_kmer_num/single_copy_marker_nb.tsv \
  > ../single_copy_gene_kmer_num/single_copy_depth_nb_joint.tsv
```

`single_copy_depth_nb_joint.tsv` 中的 `nb_depth_estimate` 是后续拷贝数估算使用的一份拷贝参考深度。

### 2. 使用 NB 模型估算目标基因拷贝数

推荐使用 NB 模型，并通过似然值在相邻整数之间进行强制判定：

```bash
bash src/estimate_copy_from_realcount_depth.sh \
  --target ../multi_copy_gene_kmer_num/TaFT-B1_copy_num \
  --depth ../single_copy_gene_kmer_num/single_copy_depth_nb_joint.tsv \
  --target-method nb \
  --copy-call-method nb_likelihood \
  --out ../copy_num_estimate/TaFT-B1_copy_estimate_nb_nb_forced.tsv
```

核心计算为：

```text
copy_estimate = target_nb_mean_count / single_copy_depth
```

在输出结果中，`copy_call` 是推荐的整数拷贝数，`copy_estimate` 是连续估计值；`copy_call_loglik_delta` 越大，通常表示整数判定越稳定。当目标计数的方差接近均值时，脚本使用 `poisson_limit`，但仍可进行 NB 似然判定。

### 3. 可选的模糊判定

如果不希望对接近半整数的结果进行强制判定，可使用 `--copy-half-window`：

```bash
bash src/estimate_copy_from_realcount_depth.sh \
  --target ../multi_copy_gene_kmer_num/TaFT-B1_copy_num \
  --depth ../single_copy_gene_kmer_num/single_copy_depth_nb_joint.tsv \
  --target-method nb \
  --copy-half-window 0.1 \
  --out ../copy_num_estimate/TaFT-B1_copy_estimate_nb_nb_ambiguous.tsv
```

例如，`--copy-half-window 0.1` 会将接近 `2.40-2.60` 的值标记为 `ambiguous_half_integer`，并将 `copy_call` 设为 `NA`。主分析推荐使用强制判定结果；模糊判定结果可用于敏感性检查和低置信度注释。

NB 输入格式、输出列和模型细节以本目录中的 `src/estimate_depth_from_realcount_nb.py` 和 `src/estimate_copy_from_realcount_depth.sh --help` 为准；这两个脚本在本仓库中是自包含实现。

### 4. 统一多深度（1× / 5× / 10×+）GC 校正与分块贝叶斯拷贝数分型

本统一方案适用于低深度（~1×）、中深度（5×）及高深度（10×–30×+）重测序数据：全面采用跨泛基因组验证的稀疏单拷贝锚点 panel（间隔 ≥100 kb、覆盖全染色体与宽 GC 梯度）替代少量单拷贝基因基线，同时支持纯基因体 panel 与完整共有重复单元 panel（并内置 5×/10×+ 异常分块稳健过滤与 `gene_body` vs `unit_flank` 边界一致性自动回退机制）。

> **关于 Panel 质量过滤的说明**：无论是纯基因体还是完整复制单元，`query_panel_kmc_mmap.py` 所用的 `.panel.fa` 与 `estimate_copy_lowdepth.py` 所用的 `.panel.tsv` **均必须经过 `src/filter_target_specific_kmers.py`（配合 `--anchor-fasta`）处理**——既用于剔除极端 GC、长同聚物、低复杂度与简单重复 k-mer，也为 `.panel.tsv` 写入空间分块和 `--gene-body-range` 双区域自检必需的 `anchor_start`/`anchor_end` 锚定坐标。由于分块贝叶斯模型已通过非重叠 500 bp 区块显式消除相邻 k-mer 的读长重叠自相关，过滤时建议设为 **`--min-spacing 0`** 以保留完整覆盖信息。

```bash
# 0)（短基因/高同源基因推荐）从基因体坐标出发，跨泛基因组自动鉴定并提取共有完整拷贝单元序列
#    （纯 Python 标准库，直接基于参考基因组 .fai 随机切片，无需外部比对器）
python3 src/extract_repeat_units.py \
  --references references.tsv \
  --gene-regions gene_body_regions.tsv \
  --anchor-genome CS \
  --out-dir target_7B/repeat_units
# 自动产出并无缝衔接后续全部步骤：
#   target_7B/repeat_units/split_fasta/        -> shared_kmers_memory.py --input-dir
#   target_7B/repeat_units/target_regions.tsv  -> bowtie_shared_specific.py --regions
#   target_7B/repeat_units/anchor_unit.fasta   -> filter_target_specific_kmers.py --anchor-fasta
#   target_7B/repeat_units/summary.json        -> recommended_gene_body_range（如 "4617-5874"）

# 1) 构建经质量过滤的完整拷贝单元 panel（成对产出 .panel.fa 与 .panel.tsv，推荐 --min-spacing 0）
python3 src/shared_kmers_memory.py \
  --input-dir target_7B/repeat_units/split_fasta \
  --target-id TaFTB1_7B_unit -k 31 --out-dir target_7B/shared_unit
# （准备 targets_unit.tsv 指向 target_7B/shared_unit/TaFTB1_7B_unit_shared.k31.tsv）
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

# 2) 基于泛基因组 Bowtie1 索引构建全基因组稀疏单拷贝锚点 panel（仅需建一次）
python3 src/build_single_copy_anchors.py \
  --references references.tsv \
  --primary-genome CS \
  --out-dir single_copy_anchors \
  -k 31 --step 30000 --min-spacing 100000 --max-anchors 50000 -t 16

# 3) 通过 query_mmap 分别查询单拷贝锚点与经质量过滤的目标 panel（.panel.fa，保留 0 计数）
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc --panel single_copy_anchors/single_copy_anchors.k31.fa \
  --out-dir counts_anchors --workers 4
python3 src/query_panel_kmc_mmap.py \
  --db-dir sample_kmc --panel target_7B/TaFTB1_7B_12kb.panel.fa \
  --out-dir counts_target --workers 4

# 4) 统一 GC 校正 + 非整倍体稳健过滤 + 异常分块过滤 + 双区域边界自检贝叶斯分型（仅需 Python 标准库）
#    --gene-body-range 直接填入步骤 0 summary.json 输出的 recommended_gene_body_range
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

`estimate_copy_lowdepth.py` 仅使用 Python 标准库：
- 提供 `--anchor-panel` 时，自动检测并从单拷贝基线中剔除单体/三体或大片段 SV 引起的异常染色体（在 `qc_flags` 中标记 `aneuploid_chroms=...`），避免非整倍体拖偏深度基线或虚增过离散度。
- 基于独立锚点拟合经验贝叶斯 GC 分箱单拷贝深度曲线，并通过全对数空间复合泊松-负二项剖面极大似然将锚点残差方差分解为常数 Fano 因子 `phi_overlap_est` 与乘性覆盖过离散 `alpha_anchor_nb`（$\mathrm{Var}(Y) = \phi \mu + \alpha_{\mathrm{nb}} \mu^2$），支持高达 10×–30×+ 深度稳定计算，并避免高深度 `-ci1` 库误报 `ci2_suspect`。
- **5×/10×+ 异常分块稳健过滤**（默认在分块数 `>= 8` 且单块期望有效片段数 `>= 6.0` 时自动启用；可通过 `--no-outlier-block-filter` 关闭）：联合相对比值（`< 0.25×` 跌零块或 `> 2.5×` 重复尖峰块）与准 NB 显著性检验（`|Z| >= 3.0`），精准屏蔽完整重复单元侧翼中由未组装品种新 SNP/InDel/TE 插入引起的局部 drop-out 或微重复尖峰，同时在 ~1× 低深度下自动静默以杜绝截断偏差。
- **`gene_body` vs `unit_flank` 双区域边界一致性自检与自动回退**（通过 `--gene-body-range START-END` 或 panel TSV 中的 `region` 列启用）：独立估算基因体与扩展重复单元侧翼的拷贝数（`copy_estimate_gene`、`copy_estimate_flank`、`region_diff_z`）。默认 `--region-policy auto` 下，一致样本合并完整单元（`full_unit`）获得最高精度；若出现显著边界不一致（`|diff| > 0.45` 且 `|Z| >= 3.0`，如某未组装材料携带更短的新型串联重复单元或侧翼截短），自动回退仅以 `gene_body` 判读（`gene_body_fallback`）并在 `qc_flags` 中标记 `unit_boundary_discordant(...)`（受 `--min-gene-eff-frags 5.0` 保护，防止极低深度短基因误触发回退）。
- 将目标 k-mer 聚合到非重叠空间区块、为 `C = 0` 设置背景误差底噪，输出经校准的整数拷贝数判定（`copy_call`）、后验概率（`posterior_prob`）、贝叶斯因子（`log10_bayes_factor`）、置信度分级（`HIGH`/`MEDIUM`/`LOW`）以及完整离散后验表（`--posterior-out`）。

### 5. 全免比对侧翼 SNP / 单倍型 LD 联合分型（~0.5×–1× 群体可选进阶）

对于具备高深度已知拷贝数参考群体的低深度测序群体（~0.5×–1×），可直接复用样本已建好的 `-ci1` KMC 数据库，**全程无需 BWA 比对与 BAM 文件**即可完成侧翼 SNP `PL` 提取与双向 Li & Stephens 单倍型 HMM 联合分型：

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

`call_flanking_snps_kmc.py` 自动从参考 VCF 与基因组 FASTA 筛选两侧翼隔离双等位 SNP（避开 CNV 内部 PSV 以及 `±(k//2 + 1)` bp 内存在相邻变异的位点），通过 `--bowtie-index`（要求 REF 精确唯一命中 1 次、ALT 命中 0 次）和/或参考样本 KMC 库（`--ref-db-list`/`--ref-db-dir`，高重复多倍体基因组建议配合 `--ref-depths` 传入 `estimate_copy_lowdepth.py` 输出的单拷贝深度）过滤重复序列与旁系同源泄漏，并行调用 `query_mmap` 从目标 `-ci1` KMC 库读取 `(c_ref, c_alt)`、自动屏蔽极端重复异常值并输出标准 `GT:AD:PL` 合并 VCF。面板建好后，后续新批次群体可直接通过 `--snp-panel TaFT-B1_flanking_snps_panel.tsv` 秒级复用。

`joint_ld_cn_genotype.py` 仅依赖 Python 标准库，自动剔除 `--exclude-start..--exclude-end` 区间内的旁系同源伪 SNP（PSV），优先读取低深度原始 `PL`/`GL` 基因型似然（即使单个 SNP 仅有 1 条 read、硬基因型为 `./.` 也能有效贡献单倍型信息），支持 `--loo-cv-out` 留一法预先评估参考面板的侧翼 LD 预测力、支持自交系 `--mode inbred`（`O(M*K)`）与杂合二倍体 `--mode diploid`（`O(M*K^2)`），并内置复发 CNV 突变平滑底噪（`--cnv-mut-rate 0.02`），使强 k-mer 证据仍可覆盖 LD 先验并标记潜在新发/复发拷贝变异（`ld_kmer_discordant`）。

## 脚本索引

| 脚本 | 功能 |
| --- | --- |
| `src/run_miniport.sh` | 为一个材料构建 miniprot 索引并生成 GFF |
| `src/extract_sequences_by_region.sh` | 按区域提取合并 FASTA 和拆分后的拷贝 FASTA |
| `src/extract_repeat_units.py` | 跨泛基因组自动鉴定并提取共有完整拷贝/重复单元序列（自动输出 `split_fasta/`、`target_regions.tsv`、`anchor_unit.fasta` 及 `recommended_gene_body_range`） |
| `src/shared_kmers_memory.py` | 直接从独立 copy FASTA 在内存中求 canonical k-mer 交集（仅保留每拷贝恰好出现 1 次的 k-mer） |
| `src/bowtie_shared_specific.py` | Bowtie1 全部精确命中、区域筛选及跨参考交集，构建 shared-specific panel |
| `src/build_single_copy_anchors.py` | 构建跨泛基因组验证、空间独立且 GC 均衡的全基因组单拷贝锚点 panel |
| `src/filter_target_specific_kmers.py` | 过滤 k-mer 并输出 panel TSV/FASTA 文件 |
| `src/query_mmap/build.sh` | 对官方 KMC 3.2.4 API 应用只读 `mmap` 补丁并编译 `query_mmap` |
| `src/query_panel_kmc_mmap.py` | 基于 `query_mmap` 快速查询单样本/批量 KMC 数据库并输出 `*.realcount.tsv`（支持联合 panel 按 membership 拆分） |
| `src/estimate_depth_from_realcount_nb.py` | 估算标记的 NB 参数和联合单拷贝深度 |
| `src/estimate_copy_from_realcount_depth.sh` | 根据目标计数和单拷贝深度估算整数及连续拷贝数 |
| `src/estimate_copy_lowdepth.py` | 统一多深度（1×/5×/10×+）GC 校正、非整倍体稳健、复合泊松-NB 分块贝叶斯分型（含异常分块过滤与 `gene_body`/`unit_flank` 双区域自检回退） |
| `src/call_flanking_snps_kmc.py` | 基于 `query_mmap` 直接从样本 KMC 库免比对提取侧翼单拷贝 SNP 基因型似然（`GT:AD:PL`） |
| `src/joint_ld_cn_genotype.py` | 基于双向 Li & Stephens 单倍型 HMM 联合 TKCN k-mer 似然与侧翼 SNP/LD 的低深度拷贝数分型 |

## 注意事项

- 一个 KMC 数据库由 `.kmc_pre` 和 `.kmc_suf` 两个文件组成；移动或复制时必须成对处理。
- 用于计算目标共有 k-mer 的输入目录只能包含当前目标组，每个 copy FASTA 一条序列记录。不要混入其他目标的 copy。
- 应使用独立材料或 reads 数据集验证 k-mer panel。低深度样本以及拷贝数估计值接近半整数的样本应标记为低置信度。
- 本目录中的脚本同时处理候选区域、k-mer panel 构建和 NB 拷贝数估算。生成的 `panels/` 数据保留在本地，并已从 Git 中排除。

## 测试数据

`test/TaFT-B1.fasta` 是 `filter_target_specific_kmers.py` 使用的锚定 FASTA，用于在 panel 输出中标注 k-mer 位置并执行 `--min-spacing` 稀疏化。它不是完整的参考基因组，不能作为 `extract_sequences_by_region.sh` 的 `-f` 输入。`test/` 中还包含蛋白质序列、区域列表以及样本/材料列表，可用于检查输入格式。运行流程之前，请确保已安装 `samtools`、`bowtie`、`bowtie-build`、`kmc`、`miniprot`、GNU `awk`、Python 包 `scipy` 以及 `query_mmap`（通过 `bash src/query_mmap/build.sh` 编译或通过 `QUERY_MMAP_BIN` 指定），并根据本地环境调整命令路径。
