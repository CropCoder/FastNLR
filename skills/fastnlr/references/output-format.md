# FastNLR 输出格式

基因组模式（输入 `genome.fasta`，前缀 `genome`）默认写入：

| 文件 | 内容 |
|---|---|
| `genome.nlr.txt` | 位点表：seqname、name、class、start、end、strand |
| `genome.nlr.gff` | GFF2 位点记录，feature `NBSLRR` |
| `genome.nlr.bed` | BED12，每 motif 一个 block，颜色区分完整/部分/含终止子 |
| `genome.motifs.bed` | 逐 motif 命中，score 列为 p 值 |
| `genome.nbarc.fasta` | P-loop 锚定的 NB-ARC 多重比对 |
| `genome.loci.fasta` | 位点侧翼序列（±flank），负链反向互补 |
| `genome.stats.tsv` | 全局/染色体/motif/家族统计 |
| `genome.summary.json` | 机器可读汇总 |
| `genome.summary.txt` | 人类可读运行摘要 |

GFF3 联合模式（`-i genome.fasta --gff annotation.gff3 --plant-class dicot`）会先写出上述
全部 DNA 文件，再写入
`<prefix>.gff.cds.fasta`、`.gff.proteins.fasta`、`.gff.domains.tsv`、
`.gff.genes.tsv`、`.gff.nlr.tsv`、`.gff.nlr.gff3`、`.gff.skipped.tsv`、
`.gff.summary.txt`、`.gff.summary.json`，以及四个对比文件：

| 文件 | 内容 |
|---|---|
| `<prefix>.comparison.summary.json` | Rule V2 元数据、计数、比例、50% 敏感性和 family 一致率 |
| `<prefix>.comparison.summary.txt` | 人类可读对比摘要 |
| `<prefix>.comparison.loci.tsv` | 每个唯一 Result1/Result2 位点的状态与重叠清单 |
| `<prefix>.comparison.pairs.tsv` | 同一序列至少 1 bp 重叠的唯一条目对 |

结构域同时包含蛋白、CDS 和基因组坐标；坐标均为 1-based、闭区间。

GFF3 模式使用 HMM-only 分类。`domains.tsv` 的 `source` 固定为 `hmm`。
`genes.tsv` 和 JSON 结果中的关键字段：

- `has_lrr_any`：任意位置存在通过 GA 的 LRR；
- `has_cterm_lrr`：至少一个 LRR 位于 NB-ARC 结构域块之后；
- `complete`：存在 NB-ARC 且存在 C 端 LRR；
- `class`：按真实坐标生成的结构域串，NB-ARC 前的 LRR 不进入 `class`；
- `family`：TNL、CNL、RNL、NB-only 或 TIR-only，不代表完整性。

`summary.json` 顶层字段：`sequence_count`、`assembly_sequence_count`、
`motif_sequence_count`、`motif_total`、`nlr_total`、`nlr_complete`、`per_chromosome`、
`motif_counts`、`nlr_type_counts`、`nlr_family_counts`、`loci`。其中 `sequence_count`
与 `assembly_sequence_count` 表示全部 FASTA 序列，`motif_sequence_count` 仅表示至少
产生一个 motif 的序列。
`loci` 每项含 `name`、`seq`、`start`、`end`、`strand`、`class`、`family`、`complete`、
`has_stop`、`motif_count`；坐标为零基半开区间。

坐标约定：`.nlr.txt`、BED 和 `summary.json.loci` 使用 0-based half-open；GFF/GFF3 使用
1-based closed；`.loci.fasta` 头部记录实际切片所用的 0-based half-open 区间。

对比约定：

- Result1 为 DNA 最终位点，ID 为 `locus_name`；Result2 为 GFF3 最终 `is_nlr` 基因，
  ID 为 `gene_id`，区间为基因跨度；
- 主口径要求 `seqid` 相同且至少 1 bp 重叠，忽略 strand；
- 每侧按唯一位点多对多计数；Result1-only 为 `potential`，Result2-only 为 `missed`；
- `_reciprocal50` 字段表示双方覆盖率均不低于 50% 的敏感性口径；
- 位置共有与 family 一致率分开统计；Result2 不是独立实验金标准。

GFF3 模式的自定义 HMM 新 accession 当前只作为诊断命中输出，类别为 `NA`，不参与
NLR 结构域分类；需要参与分类的模型应复用内置 accession。
