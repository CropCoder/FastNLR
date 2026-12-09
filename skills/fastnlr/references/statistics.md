# FastNLR 统计口径

- **位点（locus）**：由播种、合并、延伸与冗余吸收得到的 motif 集合，按 `{seq}_nlrN` 命名。
- **完整 NLR**：DNA 模式要求同时含 P-loop（motif_1）与 LRR 类 motif；蛋白模式要求 NB-ARC 与 LRR。
- **结构域类别 `class`**：折叠相邻同类后得到，如 `TIR-NBARC-LRR`、`CC-NBARC-LRR`。
- **家族 `family`**：TNL / RNL / CNL / NB-only / TIR-only / Other；RNL 与 CNL 共享
  `CC-NBARC-LRR` 架构时以 N 端 CC 来源区分。
- **motif 计数**：按 motif id 统计所有通过显著性阈值的命中。
- **序列计数**：`assembly_sequence_count` 统计全部 FASTA 序列；`motif_sequence_count`
  仅统计至少产生一个 motif 的序列。旧 `sequence_count` 保留兼容，当前等于 assembly 计数。
- **每染色体统计**：`motifs`、`nlrs`、`complete_nlrs` 三项。
- **plant class**：DNA 模式必须声明 monocot 或 dicot，TIR 阈值与 TIR-only 过滤规则随其变化。
- **TIR 阈值**：`tir_accept_p` 是通用 `motif_accept_p` 之后的附加过滤，必须不大于后者；
  更宽松的 TIR 阈值会被拒绝。
- **取消与 checkpoint**：交互式取消不保存 checkpoint；checkpoint 只代表完整、未中断的扫描。

报告召回/精确率等指标时，需同时说明金标准口径；不同金标准的绝对召回率不可直接比较。

## 基因组 + GFF3 准确性评价

严格遵循 `benchmark/standards/NLR-Locus-Accuracy-Rule-V2.md`：

- Result1 为 DNA 模式候选位点，Result2 为 GFF3 最长转录本翻译后经 HMM 确认的 NLR 位点。
- 同序列至少 1 bp 重叠判为共有；仅 Result2 存在为漏检，仅 Result1 存在为潜在 NLR。
- 共有、漏检和潜在位点均按唯一位点多对多计数，不得重复计算同一位点。
- 物理重叠与 family 一致率分开报告。
- `gene_recall`、`locus_precision` 和 `f1` 仅为兼容历史结果的旧字段，不再作为新评价主结论。
