//! NLR static rule tables and signature definitions.
//!
//! The tables define:
//! - rank, category (domain category), and RGB color for the default motifs;
//! - classic NB-ARC and RNL/helper seed combinations (findSeeds targets);
//! - "NLR signatures" (contiguous motif sequence patterns used for pre-filtering);
//! - consensus sequences for 8 NB-ARC motifs;
//! - P-loop motif id (motif_1).

/// Motif id（默认最高到 23；外部 mot.txt 可带更多，见 BUILTIN_MOTIF_COUNT）。
///
/// The default library uses the classic 20 motifs plus RNL/helper-CC
/// profiles 21 and 23. The upper bound is a constant so external
/// `mot.txt`/`store.txt` files can carry additional TIR/CC profiles.
pub type MotifId = u8;

/// Domain category.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DomainCategory {
    Nbarc,
    Lrr,
    Tir,
    Cc,
    Linker,
    Na,
}

impl DomainCategory {
    /// Construct from a category string.
    pub fn parse(s: &str) -> Self {
        match s {
            "NBARC" => DomainCategory::Nbarc,
            "LRR" => DomainCategory::Lrr,
            "TIR" => DomainCategory::Tir,
            "CC" => DomainCategory::Cc,
            "LINKER" => DomainCategory::Linker,
            _ => DomainCategory::Na,
        }
    }

    /// Convert back to a category string for output.
    pub fn as_str(self) -> &'static str {
        match self {
            DomainCategory::Nbarc => "NBARC",
            DomainCategory::Lrr => "LRR",
            DomainCategory::Tir => "TIR",
            DomainCategory::Cc => "CC",
            DomainCategory::Linker => "LINKER",
            DomainCategory::Na => "NA",
        }
    }
}

/// P-loop motif id.
pub const PLOOP_MOTIF: MotifId = 1;

/// Rank table (index = motif id; `RANKS[0]` is an unused placeholder).
pub const RANKS: [u8; 29] = [
    0, 4, 11, 9, 6, 7, 5, 13, 12, 14, 8, 14, 10, 3, 3, 2, 2, 1, 1, 14, 15, 14, 14, 14, 14, 14, 14,
    // 21..=28 为扩展 motif（21..=24 CC、25..=28 TIR），rank 统一为 14，
    // 不参与 NB-ARC 排序。
    14, 14,
];

/// Category table (index = motif id).
pub const CATEGORIES: [DomainCategory; 29] = [
    DomainCategory::Na,
    DomainCategory::Nbarc,  // 1
    DomainCategory::Nbarc,  // 2
    DomainCategory::Nbarc,  // 3
    DomainCategory::Nbarc,  // 4
    DomainCategory::Nbarc,  // 5
    DomainCategory::Nbarc,  // 6
    DomainCategory::Linker, // 7
    DomainCategory::Linker, // 8
    DomainCategory::Lrr,    // 9
    DomainCategory::Nbarc,  // 10
    DomainCategory::Lrr,    // 11
    DomainCategory::Nbarc,  // 12
    DomainCategory::Tir,    // 13
    DomainCategory::Na,     // 14
    DomainCategory::Tir,    // 15
    DomainCategory::Cc,     // 16
    DomainCategory::Cc,     // 17
    DomainCategory::Tir,    // 18
    DomainCategory::Lrr,    // 19
    DomainCategory::Na,     // 20
    DomainCategory::Cc,     // 21（新增 CC 家族 motif）
    DomainCategory::Cc,     // 22（新增 CC 家族 motif）
    DomainCategory::Cc,     // 23（新增 CC 家族 motif）
    DomainCategory::Cc,     // 24（新增 CC 家族 motif）
    DomainCategory::Tir,    // 25（新增 TIR 家族 motif）
    DomainCategory::Tir,    // 26（新增 TIR 家族 motif）
    DomainCategory::Tir,    // 27（新增 TIR 家族 motif）
    DomainCategory::Tir,    // 28（新增 TIR 家族 motif）
];

/// RGB color table (index = motif id).
pub const RGB_COLORS: [[u8; 3]; 29] = [
    [0, 0, 0],
    [0, 255, 255],   // 1
    [0, 0, 255],     // 2
    [255, 0, 0],     // 3
    [255, 0, 255],   // 4
    [255, 255, 0],   // 5
    [0, 255, 0],     // 6
    [0, 128, 128],   // 7
    [68, 68, 68],    // 8
    [0, 128, 0],     // 9
    [192, 192, 192], // 10
    [128, 0, 128],   // 11
    [128, 128, 0],   // 12
    [0, 0, 128],     // 13
    [128, 0, 0],     // 14
    [255, 255, 255], // 15
    [0, 255, 255],   // 16
    [0, 0, 255],     // 17
    [255, 0, 0],     // 18
    [255, 0, 255],   // 19
    [255, 255, 0],   // 20
    [255, 128, 0],   // 21（RNL CC）
    [255, 192, 0],   // 22（RNL CC）
    [255, 64, 0],    // 23（RNL CC）
    [255, 96, 32],   // 24（RNL CC）
    [255, 160, 64],  // 25（TIR）
    [255, 128, 0],   // 26（TIR）
    [255, 192, 0],   // 27（TIR）
    [255, 64, 0],    // 28（TIR）
];

/// Enabled seed combinations.
pub const SEED_COMBINATIONS: &[&[MotifId]] = &[
    &[1, 6, 4],
    &[6, 4, 5],
    &[4, 5, 10],
    &[5, 10, 3],
    &[10, 3, 12],
    &[3, 12, 2],
    &[1, 4, 5],
    &[12, 2, 8],
    &[2, 8, 7],
    &[18, 15, 13],
    &[1, 6],
    // ---- 以下为 RNL/helper NLR 补丁新增：以 CC motif 开头、后接 NB-ARC motif ----
    &[18, 15],
    &[15, 13],
    // ---- 默认 RNL-aware 补丁：helper CC 紧邻 P-loop。 ----
    // 仅采用两条在 ADR1/NRG1/DAR5 中反复命中的 CC profile；
    // 22/24 会主要产生短的 CC+P-loop 片段，因此不进入默认库。
    &[21, 1],
    &[23, 1],
];

/// NLR signatures.
pub const SIGNATURES: &[&[MotifId]] = &[
    &[17, 16],
    &[1, 6],
    &[1, 6, 4],
    &[6, 4, 5],
    &[4, 5, 10],
    &[5, 10, 3],
    &[10, 3, 12],
    &[3, 12, 2],
    &[12, 2, 8],
    &[2, 8, 7],
    &[8, 7, 9],
    &[7, 9, 11],
    &[9, 11],
    &[11, 9],
    &[18, 15],
    &[15, 13],
    &[13, 1],
    &[1, 4, 5],
    // ---- 默认 RNL-aware 补丁：与新增 CC→P-loop seed 对齐的局部预过滤规则 ----
    &[21, 1],
    &[23, 1],
];

/// Consensus sequences for NB-ARC motifs.
/// Index 0 is a placeholder; only NB-ARC motifs (1,2,3,4,5,6,10,12) have values.
pub const CONSENSUS_SEQUENCES: [&str; 29] = [
    "",
    "PIWGMGGVGKTTLARAVYNDP",         // 1 (P-loop)
    "LKPCFLYCAIFPEDYMIDKNKLIWLWMAE", // 2
    "CGGLPLAIKVWGGMLAGKQKT",         // 3
    "YLVVLDDVWDTDQWD",               // 4
    "NGSRIIITTRNKHVANYMCT",          // 5
    "HFDCRAWVCVSQQYDMKKVLRDIIQQVGG", // 6
    "",                              // 7
    "",                              // 8
    "",                              // 9
    "LSHEESWQLFHQHAF",               // 10
    "",                              // 11
    "IMPVLRLSYHHLPYH",               // 12
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "", // 13..20
    "", // 21（RNL CC，非 NB-ARC）
    "", // 22（RNL CC，非 NB-ARC）
    "", // 23（RNL CC，非 NB-ARC）
    "", // 24（RNL CC，非 NB-ARC）
    "", // 25（扩展 TIR，非 NB-ARC）
    "", // 26（扩展 TIR，非 NB-ARC）
    "", // 27（扩展 TIR，非 NB-ARC）
    "", // 28（扩展 TIR，非 NB-ARC）
];

/// Convert a motif id to a "motif_N" string.
#[inline]
pub fn motif_id_str(id: MotifId) -> String {
    format!("motif_{}", id)
}

/// 柔性播种配置：按结构域类别 + rank 顺序判定，而非精确 motif ID 串。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FlexibleSeedConfig {
    /// 最少 NB-ARC motif 数（默认 3）。
    pub min_nbarc: usize,
    /// 是否要求包含 P-loop（motif_1）。
    pub require_ploop: bool,
}

impl Default for FlexibleSeedConfig {
    fn default() -> Self {
        FlexibleSeedConfig {
            min_nbarc: 3,
            require_ploop: false,
        }
    }
}

/// NLR annotation signature definition (access interface for rank/category/color/seed/consensus/ploop).
///
/// 内置表都是编译期常量；额外类别（外部 motif 库用）放在 HashMap 里，因此本结构不再是零大小、
/// 也不再是 Copy——需要多处使用时 clone。
#[derive(Debug, Clone)]
pub struct AnnotatorSignatureDefinition {
    /// 内置表之外的 motif 类别（外部库可用命令行声明，例如 25=TIR）。
    extra_categories: std::collections::HashMap<MotifId, DomainCategory>,
    /// 外部库额外声明的播种组合（形如 [25,1]）；含 >23 的 id 时用连续子串匹配。
    extra_seeds: Vec<Vec<MotifId>>,
    /// 外部库额外声明的 signature（预过滤用）。
    extra_signatures: Vec<Vec<MotifId>>,
    /// 柔性播种配置（None = 使用原有精确匹配 / relaxed-seed 逻辑）。
    flexible_seed: Option<FlexibleSeedConfig>,
}

/// Number of default motifs. Ids above this value are treated as library-specific motifs;
/// their categories default to `NA` and can be declared via `with_extra_categories()`.
pub const BUILTIN_MOTIF_COUNT: MotifId = 23;

impl Default for AnnotatorSignatureDefinition {
    fn default() -> Self {
        Self::new()
    }
}

impl AnnotatorSignatureDefinition {
    pub fn new() -> Self {
        AnnotatorSignatureDefinition {
            extra_categories: std::collections::HashMap::new(),
            extra_seeds: Vec::new(),
            extra_signatures: Vec::new(),
            flexible_seed: None,
        }
    }

    /// 声明内置表之外 motif 的域类别（外部 mot.txt 带更多 motif 时使用）。
    pub fn with_extra_categories(
        mut self,
        m: std::collections::HashMap<MotifId, DomainCategory>,
    ) -> Self {
        self.extra_categories = m;
        self
    }

    /// 外部库额外声明的播种组合 / signature（内置表之外新 motif 的配套规则）。
    pub fn with_extra_rules(
        mut self,
        seeds: Vec<Vec<MotifId>>,
        signatures: Vec<Vec<MotifId>>,
    ) -> Self {
        self.extra_seeds = seeds;
        self.extra_signatures = signatures;
        self
    }

    /// 启用柔性播种（按 NB-ARC 结构域 + rank 顺序）。
    pub fn with_flexible_seed(mut self, cfg: FlexibleSeedConfig) -> Self {
        self.flexible_seed = Some(cfg);
        self
    }

    /// 返回柔性播种配置（启用时为 Some）。
    #[inline]
    pub fn flexible_seed(&self) -> Option<FlexibleSeedConfig> {
        self.flexible_seed
    }

    /// Rank of the motif. 超出内置表时返回 15（最低档），不会 panic。
    #[inline]
    pub fn rank(&self, id: MotifId) -> u8 {
        RANKS.get(id as usize).copied().unwrap_or(15)
    }

    /// Domain category of the motif：内置表 → 命令行声明的额外类别 → NA。
    #[inline]
    pub fn category(&self, id: MotifId) -> DomainCategory {
        if let Some(c) = self.extra_categories.get(&id) {
            return *c;
        }
        CATEGORIES
            .get(id as usize)
            .copied()
            .unwrap_or(DomainCategory::Na)
    }

    /// Whether it is LRR.
    #[inline]
    pub fn is_lrr(&self, id: MotifId) -> bool {
        self.category(id) == DomainCategory::Lrr
    }

    /// Whether it is NBARC.
    #[inline]
    pub fn is_nbarc(&self, id: MotifId) -> bool {
        self.category(id) == DomainCategory::Nbarc
    }

    /// Whether it is P-loop.
    #[inline]
    pub fn is_ploop(&self, id: MotifId) -> bool {
        id == PLOOP_MOTIF
    }

    /// RGB color, returned as a "r,g,b" string.
    #[inline]
    pub fn color_rgb(&self, id: MotifId) -> String {
        let c = RGB_COLORS.get(id as usize).unwrap_or(&[128, 128, 128]);
        format!("{},{},{}", c[0], c[1], c[2])
    }

    /// Consensus sequence (empty string if none).
    #[inline]
    pub fn consensus(&self, id: MotifId) -> &'static str {
        CONSENSUS_SEQUENCES.get(id as usize).copied().unwrap_or("")
    }

    /// NB-ARC motif order sorted by rank ascending.
    /// Fixed as [1, 6, 4, 5, 10, 3, 12, 2].
    pub fn nbarc_motif_order(&self) -> Vec<MotifId> {
        let mut ids: Vec<MotifId> = (1..=BUILTIN_MOTIF_COUNT)
            .filter(|&i| self.is_nbarc(i))
            .collect();
        ids.sort_by_key(|&i| self.rank(i));
        ids
    }

    /// Whether the accumulated motif id sequence is a seed combination.
    ///
    /// 经典 NB-ARC 组合保持原版语义：**整串精确相等** `seq == combo`。
    /// 含"外部库新增 motif"（id > BUILTIN_MOTIF_COUNT）或以 CC motif 起始的
    /// RNL/helper 组合改用**连续子串匹配**：
    /// 实测 helper NLR/RNL 区域的命中串形如 `[21, 23, 1, 6, 4, ...]`，若仍要求整串相等，
    /// 新 motif 永远无法播种（这也是原版 motif 法找不到 RNL 的原因之一）。
    pub fn is_seed(&self, seq: &[MotifId]) -> bool {
        let extra = self.extra_seeds.iter().map(|v| v.as_slice());
        SEED_COMBINATIONS
            .iter()
            .copied()
            .chain(extra)
            .any(|s: &[MotifId]| {
                let substring_match = s.iter().any(|&i| i > BUILTIN_MOTIF_COUNT)
                    || s.first()
                        .is_some_and(|&i| self.category(i) == DomainCategory::Cc);
                if substring_match {
                    s.len() <= seq.len() && seq.windows(s.len()).any(|w| w == s)
                } else {
                    s == seq
                }
            })
    }

    /// 宽松播种（新增）：连续命中的 motif 串里 NB-ARC 类 motif 数 ≥ min_nbarc 即视为 seed。
    ///
    /// 动机：原版只认 11 个硬编码的精确 motif ID 组合（SEED_COMBINATIONS），而 helper NLR（RNL，
    /// 如 ADR1/NRG1）与部分分化 NLR 的 NB-ARC motif 命中顺序/组合不在表里（实测大豆 RNL 区域
    /// 命中 motif_2,motif_3,motif_11,motif_9 → 不出位点）。本模式按"域类别"而非"精确 ID 串"播种。
    pub fn is_seed_relaxed(&self, seq: &[MotifId], min_nbarc: usize) -> bool {
        let n_nbarc = seq
            .iter()
            .filter(|&&id| self.category(id) == DomainCategory::Nbarc)
            .count();
        n_nbarc >= min_nbarc
    }

    /// 取出用于柔性判定的 NB-ARC motif 序列；数量不足或缺 P-loop（可选要求）时返回 None。
    fn flexible_nbarc(&self, seq: &[MotifId], cfg: &FlexibleSeedConfig) -> Option<Vec<MotifId>> {
        let nbarc: Vec<MotifId> = seq
            .iter()
            .copied()
            .filter(|&id| self.is_nbarc(id))
            .collect();
        if nbarc.len() < cfg.min_nbarc {
            return None;
        }
        if cfg.require_ploop && !nbarc.contains(&PLOOP_MOTIF) {
            return None;
        }
        Some(nbarc)
    }

    /// 柔性播种：取 seq 中按出现顺序排列的 NB-ARC motif，要求数量 >= min_nbarc、
    /// rank **严格递增**，且（可选）包含 P-loop。
    ///
    /// 为什么是严格递增而不是"非递减"：8 个 NB-ARC motif 的 rank 两两不同（见 [`RANKS`]），
    /// 所以两种判据只在"同一个 motif 被重复命中"时才产生分歧——典型是低复杂度区域里连续
    /// 出现三次同一个 motif（如 motif_2, motif_2, motif_2，rank 11,11,11）。这类重复不构成
    /// 规范的结构域先后顺序，且实测会在基因间区造出假位点（TAIR12 的 OZ408684.1_nlr2，
    /// 619 bp、无 P-loop、无 LRR）。严格递增关掉这一支，对"≥3 个不同 NB-ARC motif 按 rank
    /// 排列"的种子没有影响。
    pub fn is_seed_flexible(&self, seq: &[MotifId], cfg: &FlexibleSeedConfig) -> bool {
        match self.flexible_nbarc(seq, cfg) {
            Some(nbarc) => nbarc.windows(2).all(|w| self.rank(w[0]) < self.rank(w[1])),
            None => false,
        }
    }

    /// 柔性预过滤专用的宽松判据：rank 单调**不**减（允许同一 motif 重复）。
    ///
    /// 预过滤作用于**整个片段的命中串**，而播种作用于逐个前缀；片段里出现一次重复 motif
    /// 并不代表该片段没有合法种子——实测 TAIR12 的 CC-NBARC-LRR 位点（motif 1,4,10 合法，
    /// 但同片段后面又有一个 motif_1）就会因为预过滤收紧而整段命中被丢掉。因此这里刻意保留
    /// 宽松判据：多保留只是多一点后续计算，不会凭空造出位点（播种与组装仍会再判一次）。
    pub fn is_seed_flexible_loose(&self, seq: &[MotifId], cfg: &FlexibleSeedConfig) -> bool {
        match self.flexible_nbarc(seq, cfg) {
            Some(nbarc) => nbarc.windows(2).all(|w| self.rank(w[0]) <= self.rank(w[1])),
            None => false,
        }
    }

    /// 柔性预过滤：片段命中任意既有 signature，或满足柔性播种条件，即保留。
    pub fn has_signature_flexible(&self, ids: &[MotifId], cfg: &FlexibleSeedConfig) -> bool {
        self.has_signature(ids) || self.is_seed_flexible_loose(ids, cfg)
    }

    /// Whether the motif id sequence contains an NLR signature (a contiguous subsequence matches any signature).
    pub fn has_signature(&self, ids: &[MotifId]) -> bool {
        let extra = self.extra_signatures.iter().map(|v| v.as_slice());
        SIGNATURES
            .iter()
            .copied()
            .chain(extra)
            .any(|sig: &[MotifId]| {
                sig.len() <= ids.len() && ids.windows(sig.len()).any(|w| w == sig)
            })
    }

    /// 由 motif 序列推导结构域串（DNA 模式入口）。
    ///
    /// 内部转调 [`canonical_domain_string`]，与蛋白模式共用同一套「有序域模型」。
    pub fn domain_string(&self, ids: &[MotifId]) -> String {
        let cats: Vec<DomainCategory> = ids.iter().map(|&id| self.category(id)).collect();
        canonical_domain_string(&cats, DNA_REPEAT_MIN_BLOCK).1
    }
}

/// DNA 模式下「重复单元」的最小域块规模：位于首个 NB-ARC **之后**再次出现的 CC/TIR 块，
/// 至少要命中 2 个 PWM motif 才认定为真实串联重复，否则按噪声丢弃。
///
/// 依据：RPM1 的域块为 `CC(1) NBARC(1) CC(1) NBARC(8) LRR`，中间那个单 motif 的 CC 夹在
/// 同一 NB-ARC 域的两段之间，属噪声命中；而 RPP2A 的串联结构
/// `TIR(3) NBARC(5) TIR(2) NBARC(5) LRR` 两块都 ≥2，是真重复。取 2 可在金标准上同时修好
/// RPM1 且不误伤任何串联结构（一致率 89.22% → 90.48%，修好 5 例、零回退）。
pub const DNA_REPEAT_MIN_BLOCK: usize = 2;

/// 蛋白模式下「重复单元」的最小域块规模：HMM 命中已通过 GA 阈值，本身即域级证据，
/// 因此单个命中即可成立，不做额外门槛（否则 RPP2A 的串联 TIR 会被误丢）。
pub const PROTEIN_REPEAT_MIN_BLOCK: usize = 1;

/// One contiguous non-linker domain block in an ordered domain sequence.
///
/// `start..end` are indices into the original category/score arrays. The DNA and
/// protein consumers both use this representation so N-terminal selection and
/// RNL/CNL family classification cannot drift apart.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DomainBlock {
    pub category: DomainCategory,
    pub start: usize,
    pub end: usize,
    pub size: usize,
    pub score: f64,
}

/// Build ordered non-linker domain blocks while retaining original array indices.
pub fn ordered_domain_blocks(cats: &[DomainCategory], scores: Option<&[f64]>) -> Vec<DomainBlock> {
    let score_at = |i: usize| {
        scores
            .and_then(|s| s.get(i))
            .copied()
            .unwrap_or(f64::NEG_INFINITY)
    };

    let mut blocks: Vec<DomainBlock> = Vec::new();
    for (i, &category) in cats.iter().enumerate() {
        if matches!(category, DomainCategory::Na | DomainCategory::Linker) {
            continue;
        }
        let score = score_at(i);
        match blocks.last_mut() {
            Some(last) if last.category == category => {
                last.end = i + 1;
                last.size += 1;
                last.score = last.score.max(score);
            }
            _ => blocks.push(DomainBlock {
                category,
                start: i,
                end: i + 1,
                size: 1,
                score,
            }),
        }
    }
    blocks
}

/// Select the canonical N-terminal CC/TIR block.
///
/// With an NB-ARC anchor, the selection follows the ordered-domain rules used by
/// [`canonical_domain_string_with_scores`]. Without NB-ARC, the first CC/TIR block
/// is used, matching the historical no-anchor behavior.
pub fn select_nterm_block(cats: &[DomainCategory], scores: Option<&[f64]>) -> Option<DomainBlock> {
    let blocks = ordered_domain_blocks(cats, scores);
    let Some(first_nbarc) = blocks
        .iter()
        .position(|block| block.category == DomainCategory::Nbarc)
    else {
        return blocks
            .iter()
            .copied()
            .find(|block| matches!(block.category, DomainCategory::Cc | DomainCategory::Tir));
    };

    let candidates: Vec<DomainBlock> = blocks[..first_nbarc]
        .iter()
        .copied()
        .filter(|block| matches!(block.category, DomainCategory::Cc | DomainCategory::Tir))
        .collect();
    let mixed = candidates
        .iter()
        .any(|block| block.category == DomainCategory::Cc)
        && candidates
            .iter()
            .any(|block| block.category == DomainCategory::Tir);

    if mixed {
        candidates.into_iter().max_by(|a, b| {
            a.size
                .cmp(&b.size)
                .then_with(|| a.score.total_cmp(&b.score))
                .then_with(|| a.start.cmp(&b.start))
        })
    } else {
        candidates.last().copied()
    }
}

/// 由**有序域类别序列**生成规范结构域串，并返回 N 端结构域类别。
///
/// DNA 模式（motif 序列）与蛋白模式（HMM 命中序列）共用本函数，避免两条通路各写一套
/// 折叠规则而产生同类基因判定不一致。原实现只是「相邻同类合并」，没有任何位置或顺序
/// 约束，实测会产出 `LRR-CC-NBARC-LRR`（单个 LRR 命中跑到 CC 之前，5 例）、
/// `CC-NBARC-CC-NBARC-LRR`（NB-ARC 之后混入 CC，1 例）这类伪影。
///
/// 规则（2026-10-12 在 RefPlantNLR 400 条金标准上校准，一致率 89.22% → 90.48%，
/// 修好 5 例、弄坏 0 例）：
/// 1. 忽略 `Na` / `Linker`（只作分隔），把序列折叠成域块；
/// 2. 以**首个 NB-ARC 块**为锚点：N 端域取它之前、**最靠近它**的 CC/TIR 块；
/// 3. 首个 NB-ARC 之前出现的 LRR 属噪声命中，丢弃；
/// 4. NB-ARC 之后的 CC/TIR 属噪声命中，丢弃（NB-ARC 之后不该再出现 N 端域）；
/// 5. LRR 只在**最后一个** NB-ARC 之后才计入；
/// 6. LRR 取**首个 NB-ARC 之后**的第一个 LRR 块；该 LRR 之后若仍有 NB-ARC 块，
///    按串联结构追加（形如 `TIR-NBARC-LRR-NBARC`）；
/// 7. 无 NB-ARC 时按原样折叠（例如仅 TIR 的片段），N 端域取第一个 CC/TIR。
///
/// 第 2/5/6 条的锚点选择有实测依据：RPM1 的域块是 `CC NBARC CC NBARC LRR`，两个 NB-ARC
/// 块被一个杂散 CC 命中隔开、实为同一 NB-ARC 域，若以「最后一个 NB-ARC」为锚点会正确折叠；
/// 但该锚点在串联结构 `TIR NBARC LRR NBARC` 上会把 LRR 整个丢掉。改用「首个 NB-ARC +
/// 其后第一个 LRR」可同时正确处理两者，金标准一致率同为 361/399 且无回退。
///
/// **明确不设最小块规模门槛**：实测 CC 域块 249 个中有 85 个只命中 1 个 motif、
/// LRR 域块有 34 个只命中 1 个；一旦要求「CC/TIR ≥ 2」或「LRR ≥ 2」，金标准架构
/// 一致率会从 90.5% 掉到 73.7% / 83.7%，故门槛方案已被数据否定。
pub fn canonical_domain_string(
    cats: &[DomainCategory],
    repeat_min_block: usize,
) -> (Option<DomainCategory>, String) {
    canonical_domain_string_with_scores(cats, None, repeat_min_block)
}

/// 带证据权重的结构域串折叠（`scores` 与 `cats` 等长，数值越大表示证据越强）。
///
/// DNA 模式传入 `-log10(pvalue)`，蛋白模式传入 HMM bitscore。`scores` 为 `None` 时
/// 保持原有行为：CC/TIR 同时出现且块大小相同时，取最靠近 NB-ARC 的块。
pub fn canonical_domain_string_with_scores(
    cats: &[DomainCategory],
    scores: Option<&[f64]>,
    repeat_min_block: usize,
) -> (Option<DomainCategory>, String) {
    // 1. 折叠成域块（丢掉分隔类），并记录块规模与块内最强证据。
    let blocks = ordered_domain_blocks(cats, scores);
    if blocks.is_empty() {
        return (None, String::new());
    }

    let is_nterm = |c: DomainCategory| c == DomainCategory::Cc || c == DomainCategory::Tir;

    let Some(first_nbarc) = blocks
        .iter()
        .position(|block| block.category == DomainCategory::Nbarc)
    else {
        // 7. 无 NB-ARC：按原样折叠
        let nterm = select_nterm_block(cats, scores).map(|block| block.category);
        let s = blocks
            .iter()
            .map(|block| block.category.as_str())
            .collect::<Vec<_>>()
            .join("-");
        return (nterm, s);
    };
    // 2. N 端域使用共享块选择，保证输出结构与 RNL/CNL 家族判定一致。
    let nterm = select_nterm_block(cats, scores).map(|block| block.category);

    let mut parts: Vec<&'static str> = Vec::new();
    if let Some(nt) = nterm {
        parts.push(nt.as_str());
    }
    // 3~6. 从首个 NB-ARC 起按位置顺序输出：NB-ARC 与 LRR 全保留；CC/TIR 只有**同时**满足
    //      「后面还跟着 NB-ARC 块」（构成重复单元，如 RPP2A 的 TIR-NBARC-TIR-NBARC-LRR）
    //      且「块规模 ≥ repeat_min_block」时才认定为真实串联重复，否则按噪声丢弃。
    //      末尾孤立的单 motif CC（NB-ARC 之后再无 NB-ARC）会被这一条挡掉。
    for (k, block) in blocks.iter().enumerate().skip(first_nbarc) {
        if is_nterm(block.category) {
            let followed_by_nbarc = blocks[k + 1..]
                .iter()
                .any(|next| next.category == DomainCategory::Nbarc);
            if !followed_by_nbarc || block.size < repeat_min_block {
                continue;
            }
        }
        let s = block.category.as_str();
        if parts.last() != Some(&s) {
            parts.push(s);
        }
    }
    (nterm, parts.join("-"))
}

/// Signature pre-filter definition. The actual logic is merged into `AnnotatorSignatureDefinition::has_signature`.
#[derive(Debug, Clone, Copy, Default)]
pub struct SignatureDefinition;

impl SignatureDefinition {
    pub fn new() -> Self {
        SignatureDefinition
    }

    /// Whether any signature matches (delegates to the signature table).
    #[inline]
    pub fn has_signature(&self, ids: &[MotifId]) -> bool {
        AnnotatorSignatureDefinition::new().has_signature(ids)
    }
}
