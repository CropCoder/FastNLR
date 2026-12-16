---
name: fastnlr
description: Install and run FastNLR to annotate NLR immune-receptor loci from a plant genome FASTA, optionally using GFF3 to translate the longest CDS transcript per gene, then interpret results and generate publication-style figures. Use when the user asks to annotate NLR genes, scan a genome for NLR loci, classify annotated NLR proteins, or produce FastNLR reports/plots.
---

# FastNLR

FastNLR 是一个高速、自包含的植物 NLR 免疫受体位点注释工具。它扫描基因组六框翻译后的
氨基酸 motif，并组装出完整或部分 NLR 位点；提供 GFF3 时，会先完成 DNA 模式，再翻译基因
蛋白并用 HMM 分类，最后对两套结果进行 Rule V2 对比。

## 安装

优先使用预编译二进制或 Bioconda，避免不必要的源码编译。

```bash
# 方式一：Bioconda（Linux CLI，推荐）
conda install bioconda::fastnlr

# 方式二：本项目脚本（Linux x86_64）
bash scripts/install_fastnlr.sh

# 方式三：源码编译（需要 Rust 1.85+）
git clone https://github.com/CropCoder/FastNLR.git
cd FastNLR && cargo build --release
```

Windows 与 macOS 用户使用 GitHub Releases 中的桌面安装包。

## 基因组模式

```bash
fastnlr -i genome.fasta -o results --plant-class dicot -t 8
```

常用参数：

- `-i <fasta>`：基因组 FASTA（支持 gzip），必填。
- `-o <dir>`：输出目录，必填。
- `--plant-class <monocot|dicot>`：DNA 模式必填，决定 TIR 阈值和 TIR-only 过滤规则。
- `-t <n>`：线程数。
- `--checkpoint <dir>`：断点续跑，跳过已完成的扫描。
- `--motif-accept-p` / `--motif-prelim-p`：放宽可提高对分化 NLR 的召回，但会显著增加耗时。
- `--tir-accept-p`：TIR motif 的附加阈值，必须满足 `0 < tir_accept_p <= motif_accept_p`。
- `--flexible-seed <n>` 默认开启（n=3）；`--no-flexible-seed` 回退到精确种子组合。

桌面端取消作业不会把部分扫描写成完整 checkpoint。SIGINT 仍会输出当前已完成批次的结果，
因此正式分析应检查运行日志，确认扫描未中断。

输出文件与字段含义见 [references/output-format.md](references/output-format.md)。

## GFF3 注释模式

```bash
fastnlr -i genome.fasta --gff annotation.gff3 -o results --plant-class dicot
```

指定 GFF3 后，FastNLR 仍先运行 DNA 基因组模式并写出 DNA 结果，然后为每个基因选择 CDS
总长度最长的转录本，从基因组提取并翻译 CDS，再用
内置 23 个 Pfam HMM：NB-ARC、TIR、三类 N 端 CC，以及 18 个 LRR/LRR 端域模型。
GFF3 模式为 HMM-only；LRR 只有位于 NB-ARC 之后才作为 C 端 LRR 和完整 NLR 证据。
GFF3 解析或扫描失败时回退为 DNA-only 成功并给出警告；不再支持直接输入蛋白 FASTA。

对比按 `NLR-Locus-Accuracy-Rule-V2` 输出共有、Result1-only、Result2-only、比例、
50% 双向覆盖敏感性、family 一致率和位点/重叠对清单。Result2 是 GFF3-HMM 派生参考，
不是独立实验金标准。

## 结果解读

- 结构域类别串（如 `CC-NBARC-LRR`）由 `class` 字段给出。
- 生物学家族 `family` 区分 TNL / RNL / CNL / NB-only / TIR-only / Other。
- `complete` 在 GFF3 模式表示 NB-ARC 后方存在通过 GA 的 C 端 LRR；DNA 模式表示
  P-loop 与至少一个 LRR motif 同时存在。
- 机器可读汇总在 `<prefix>.summary.json`，统计口径见
  [references/statistics.md](references/statistics.md)。
- 联合模式比较汇总在 `<prefix>.comparison.summary.json`，清单在
  `<prefix>.comparison.loci.tsv` 与 `<prefix>.comparison.pairs.tsv`，字段说明见
  [references/output-format.md](references/output-format.md)。

## 发表级可视化

需要 R 与 `ggplot2`、`jsonlite`、`patchwork`。仓库的 `visualization/` 提供：

```bash
Rscript visualization/R0-Run-FastNLR-Visualization-V1.R \
  results results_viz [genome.fai] [centromere.bed]
```

生成染色体全景图、数量/组成/长度/motif 等 PDF 与 HTML 报告。着丝粒/缺口来自可选 BED。

