//! nlr-core unit tests: verifies coordinate mapping, sorting, seed/signature tables, merging and completeness.

#[cfg(test)]
mod tests {
    use nlr_core::motif::Motif;
    use nlr_core::motif_list::MotifList;
    use nlr_core::signature_def::{
        canonical_domain_string_with_scores, select_nterm_block, AnnotatorSignatureDefinition,
        DomainCategory, FlexibleSeedConfig,
    };
    use nlr_core::strand::Strand;

    fn def() -> AnnotatorSignatureDefinition {
        AnnotatorSignatureDefinition::new()
    }

    fn protein_motif(id: u8, position: u64, seq: &str, pvalue: f64) -> Motif {
        Motif::new_protein(id, "seq".to_string(), position, seq.to_string(), pvalue)
    }

    #[test]
    fn set_dna_forward_strand() {
        let mut m = protein_motif(1, 1, "PIWG", 1e-6);
        // Sequence length 4; forward strand frame 0 offset 100.
        m.set_dna("chr1".into(), 100, 20000, 0, Strand::Forward);
        // dna_start = (1-1)*3 + 0 + 100 = 100; dna_end = (1+4-1)*3 + 0 + 100 = 112.
        assert_eq!(m.dna_start, 100);
        assert_eq!(m.dna_end, 112);
        assert!(m.dna_parameters_set);
    }

    #[test]
    fn set_dna_reverse_strand() {
        let mut m = protein_motif(1, 1, "PIWG", 1e-6);
        m.set_dna("chr1".into(), 100, 20000, 0, Strand::Reverse);
        // dna_start = 100 + 20000 - ((1+4-1)*3 + 0) = 20100 - 12 = 20088;
        // dna_end   = 100 + 20000 - ((1-1)*3 + 0) = 20100.
        assert_eq!(m.dna_start, 20088);
        assert_eq!(m.dna_end, 20100);
        assert!(m.dna_start < m.dna_end); // reverse strand coordinates are not inverted; start is always leftmost
    }

    #[test]
    fn seed_and_signature_tables() {
        let d = def();
        assert!(d.is_seed(&[1, 6, 4]));
        assert!(d.is_seed(&[1, 6]));
        assert!(!d.is_seed(&[6, 1])); // order-sensitive
        assert!(d.has_signature(&[1, 6, 4, 5]));
        assert!(!d.has_signature(&[1, 2, 3]));
        // RNL/helper 回归：CC motif 位于真实命中串内部，但 CC→P-loop 必须能播种。
        assert!(d.is_seed(&[21, 23, 1, 11, 11]));
        assert!(d.has_signature(&[21, 23, 1, 11, 11]));
        assert!(!d.is_seed(&[21, 23, 11, 11]));
    }

    #[test]
    fn rnl_helper_cc_motifs_have_cc_category() {
        let d = def();
        for id in 21..=24 {
            assert_eq!(d.category(id), DomainCategory::Cc);
        }
        assert_eq!(
            d.domain_string(&[21, 23, 1, 22, 11, 11, 11]),
            "CC-NBARC-LRR"
        );
        let rnl = MotifList::new(
            "rnl".into(),
            vec![
                protein_motif(21, 1, "C", 1e-6),
                protein_motif(1, 10, "P", 1e-6),
                protein_motif(11, 20, "L", 1e-6),
            ],
        );
        assert_eq!(rnl.family(&d), "RNL");
        let cnl = MotifList::new(
            "cnl".into(),
            vec![
                protein_motif(17, 1, "C", 1e-6),
                protein_motif(1, 10, "P", 1e-6),
                protein_motif(11, 20, "L", 1e-6),
            ],
        );
        assert_eq!(cnl.family(&d), "CNL");
    }

    #[test]
    fn family_uses_selected_nterm_cc_block_only() {
        let d = def();
        // 下游混入一条 RNL CC 命中，不应把 N 端为 Rx_N 型 CC 的 CNL 改成 RNL。
        let cnl = MotifList::new(
            "cnl".into(),
            vec![
                protein_motif(17, 1, "C", 1e-6),
                protein_motif(1, 10, "P", 1e-6),
                protein_motif(11, 20, "L", 1e-6),
                protein_motif(21, 30, "R", 1e-6),
            ],
        );
        assert_eq!(cnl.family(&d), "CNL");

        // 被选中的 N 端 CC 块是 RNL 型 motif 时才判 RNL。
        let rnl = MotifList::new(
            "rnl".into(),
            vec![
                protein_motif(21, 1, "R", 1e-6),
                protein_motif(1, 10, "P", 1e-6),
                protein_motif(11, 20, "L", 1e-6),
            ],
        );
        assert_eq!(rnl.family(&d), "RNL");
    }

    #[test]
    fn nbarc_order_matches_java() {
        let d = def();
        assert_eq!(d.nbarc_motif_order(), vec![1, 6, 4, 5, 10, 3, 12, 2]);
    }

    #[test]
    fn domain_string_skips_linker_na() {
        let d = def();
        // TIR(13) NBARC(1) LINKER(7) LRR(9) -> "TIR-NBARC-LRR"
        let s = d.domain_string(&[13, 1, 7, 9]);
        assert_eq!(s, "TIR-NBARC-LRR");
    }

    #[test]
    fn domain_string_enforces_domain_order() {
        let d = def();
        // LRR(9) 跑到 CC(17,16) 之前：属噪声命中，丢弃。
        // 对应金标准 CaMi / Gpa2 / Mi-1 / Rx 的真实形态，修复前会输出 "LRR-CC-NBARC-LRR"。
        assert_eq!(
            d.domain_string(&[9, 17, 16, 1, 6, 4, 5, 10, 3, 12, 2, 8, 7, 11]),
            "CC-NBARC-LRR"
        );
        // TIR 基因内部的单 motif RNL-CC 交叉命中不得覆盖前面的完整 TIR 块。
        // DSC1：TIR×3 -> CC×1 -> NB-ARC -> LRR 应为 TIR-NBARC-LRR。
        assert_eq!(
            d.domain_string(&[18, 15, 13, 21, 1, 4, 10, 3, 12, 11, 11]),
            "TIR-NBARC-LRR"
        );
        // NB-ARC 之后混入 CC：丢弃。对应 RPM1（修复前 "CC-NBARC-CC-NBARC-LRR"）。
        assert_eq!(
            d.domain_string(&[17, 1, 16, 1, 6, 4, 5, 10, 3, 12, 2, 8, 7, 9, 9, 9, 11]),
            "CC-NBARC-LRR"
        );
        // 单个 CC motif 仍是有效 N 端域（**不设最小规模门槛**）：
        // 金标准中 249 个 CC 域块有 85 个只命中 1 个 motif，加门槛会把一致率砍掉近 17 个百分点。
        assert_eq!(d.domain_string(&[17, 1, 6, 4]), "CC-NBARC");
        // LRR 之后仍有 NB-ARC：按串联结构保留。
        assert_eq!(
            d.domain_string(&[18, 15, 1, 6, 4, 11, 9, 12, 2]),
            "TIR-NBARC-LRR-NBARC"
        );
        // 真实串联重复（RPP2A 形态）：TIR×3 NBARC×5 TIR×2 NBARC×5 LRR，
        // 第二个 TIR 块既后有 NB-ARC、规模又 ≥2，必须保留（蛋白模式同形，门槛取 1）。
        assert_eq!(
            d.domain_string(&[
                18, 15, 13, 1, 4, 5, 10, 3, 15, 13, 1, 4, 5, 10, 3, 11, 11, 11, 9, 11
            ]),
            "TIR-NBARC-TIR-NBARC-LRR"
        );
        // 无 NB-ARC：按原样折叠，N 端域取第一个 CC/TIR。
        assert_eq!(d.domain_string(&[13, 15, 18]), "TIR");
        assert_eq!(d.domain_string(&[13, 15, 9, 11]), "TIR-LRR");
    }

    #[test]
    fn weighted_domain_string_picks_stronger_equal_size_nterm() {
        // CC 与 TIR 在首个 NB-ARC 前各只有 1 个块时，应选证据更强的一侧，而不是简单取靠近 NB-ARC 者。
        let cats = [
            DomainCategory::Cc,
            DomainCategory::Tir,
            DomainCategory::Nbarc,
        ];

        // CC 证据更强 -> CC-NBARC
        let (nterm, class) =
            canonical_domain_string_with_scores(&cats, Some(&[10.0, 5.0, f64::NEG_INFINITY]), 2);
        assert_eq!(nterm, Some(DomainCategory::Cc));
        assert_eq!(class, "CC-NBARC");

        // TIR 证据更强 -> TIR-NBARC
        let (nterm, class) =
            canonical_domain_string_with_scores(&cats, Some(&[5.0, 10.0, f64::NEG_INFINITY]), 2);
        assert_eq!(nterm, Some(DomainCategory::Tir));
        assert_eq!(class, "TIR-NBARC");
    }

    #[test]
    fn nterm_selection_preserves_lrr_domain_boundaries() {
        let cats = [
            DomainCategory::Cc,
            DomainCategory::Lrr,
            DomainCategory::Cc,
            DomainCategory::Nbarc,
        ];
        let scores = [10.0, 5.0, 20.0, 30.0];
        let selected = select_nterm_block(&cats, Some(&scores)).expect("must select a CC block");
        assert_eq!(selected.category, DomainCategory::Cc);
        assert_eq!((selected.start, selected.end), (2, 3));

        let (_, class) = canonical_domain_string_with_scores(&cats, Some(&scores), 1);
        assert_eq!(class, "CC-NBARC");
    }

    #[test]
    fn is_complete_nlr() {
        let d = def();
        let complete = MotifList::new(
            "x".into(),
            vec![
                protein_motif(1, 1, "P", 1e-6),  // P-loop
                protein_motif(9, 20, "L", 1e-6), // LRR
            ],
        );
        assert!(complete.is_complete_nlr(&d));

        let no_ploop = MotifList::new(
            "x".into(),
            vec![
                protein_motif(6, 1, "N", 1e-6),
                protein_motif(9, 20, "L", 1e-6),
            ],
        );
        assert!(!no_ploop.is_complete_nlr(&d));

        let no_lrr = MotifList::new("x".into(), vec![protein_motif(1, 1, "P", 1e-6)]);
        assert!(!no_lrr.is_complete_nlr(&d));
    }

    #[test]
    fn can_be_merged_with_rank_consistency() {
        let d = def();
        // Two same-strand loci, rank monotonic (1 < 6), and within distance.
        let a = MotifList::new("a".into(), vec![protein_motif(1, 1, "A", 1e-6)]);
        let b = MotifList::new("b".into(), vec![protein_motif(6, 2, "B", 1e-6)]);
        // Set DNA so they are on the same strand and close in distance.
        let mut am = a.motifs[0].clone();
        let mut bm = b.motifs[0].clone();
        am.set_dna("chr".into(), 0, 20000, 0, Strand::Forward);
        bm.set_dna("chr".into(), 100, 20000, 0, Strand::Forward);
        let a2 = MotifList::new("a".into(), vec![am]);
        let b2 = MotifList::new("b".into(), vec![bm]);
        assert!(a2.can_be_merged_with(&b2, 500, &d));
    }

    #[test]
    fn flexible_seed_rank_monotonic() {
        let d = def();
        let cfg = FlexibleSeedConfig {
            min_nbarc: 3,
            require_ploop: false,
        };
        // RNL 形状 [6,4,10,3,2]：rank 5,6,8,9,11 递增
        assert!(d.is_seed_flexible(&[6, 4, 10, 3, 2], &cfg));
        // 缺 P-loop，require_ploop=true 时不通过
        let cfg_ploop = FlexibleSeedConfig {
            min_nbarc: 3,
            require_ploop: true,
        };
        assert!(!d.is_seed_flexible(&[6, 4, 10, 3, 2], &cfg_ploop));
        // 含 P-loop 时通过
        assert!(d.is_seed_flexible(&[1, 6, 4], &cfg_ploop));
        // rank 反序（2,3,12,10 -> 11,9,10,8 非单调）
        assert!(!d.is_seed_flexible(&[2, 3, 12, 10], &cfg));
        // 数量不足
        assert!(!d.is_seed_flexible(&[1, 6], &cfg));
        // 回归：同一个 NB-ARC motif 重复出现（rank 相等）不算"按 rank 排列"，
        // 否则低复杂度区里连续三次 motif_2 会在基因间区造出假位点
        // （TAIR12 的 OZ408684.1_nlr2）。
        assert!(!d.is_seed_flexible(&[2, 2, 2], &cfg));
        assert!(!d.is_seed_flexible(&[2, 2, 2, 2], &cfg));
        // 出现等 rank 的重复（rank 4,6,6,8）即视为退化种子
        assert!(!d.is_seed_flexible(&[1, 4, 4, 10], &cfg));
        // 但片段级预过滤必须继续放行含重复的命中串：预过滤面对的是整个片段的命中列表，
        // 若一并收紧，片段里一次重复就会让该片段合法的种子前缀被整段丢掉
        // （实测会误删 TAIR12 的 CC-NBARC-LRR 位点）。
        assert!(d.is_seed_flexible_loose(&[1, 4, 4, 10], &cfg));
        assert!(d.has_signature_flexible(&[1, 4, 4, 10], &cfg));
        assert!(d.is_seed_flexible_loose(&[2, 2, 2], &cfg));
        // 严格递增的合法种子不受影响
        assert!(d.is_seed_flexible(&[1, 4, 10], &cfg));
    }

    #[test]
    fn flexible_signature_filter() {
        let d = def();
        let cfg = FlexibleSeedConfig {
            min_nbarc: 3,
            require_ploop: false,
        };
        // RNL 串不含既有 signature，但柔性预过滤应放行
        assert!(d.has_signature_flexible(&[6, 4, 10, 3, 2], &cfg));
        // 既有 signature 命中的仍保留
        assert!(d.has_signature_flexible(&[1, 6, 4, 5], &cfg));
    }

    #[test]
    fn remove_redundant_motifs_keeps_first() {
        // 两条 (id, dna_start, dna_end) 完全相同、仅 p 值不同的记录应视为重复。
        // position=1 时 dna_start 就等于 offset，便于直接断言坐标。
        let mut a = protein_motif(6, 1, "AAA", 1e-6);
        a.set_dna("chr1".into(), 100, 20000, 0, Strand::Forward);
        let mut b = a.clone();
        b.pvalue = 1e-3;
        let mut c = protein_motif(6, 1, "AAA", 1e-6);
        c.set_dna("chr1".into(), 200, 20000, 0, Strand::Forward);

        let mut list = MotifList::new("chr1_nlr1".to_string(), vec![a, b, c]);
        assert_eq!(list.motifs.len(), 3);

        list.remove_redundant_motifs();
        assert_eq!(list.motifs.len(), 2);
        // 稳定排序后保留先出现的那条。
        assert_eq!(list.motifs[0].dna_start, 100);
        assert_eq!(list.motifs[0].pvalue, 1e-6);
        assert_eq!(list.motifs[1].dna_start, 200);
    }

    #[test]
    fn same_start_motifs_have_deterministic_order() {
        let mut a = protein_motif(6, 1, "AAAA", 1e-6);
        a.set_dna("chr1".into(), 100, 20000, 0, Strand::Forward);
        let mut b = protein_motif(4, 1, "BBBB", 1e-7);
        b.set_dna("chr1".into(), 100, 20000, 0, Strand::Forward);

        let mut first = vec![a.clone(), b.clone()];
        let mut second = vec![b, a];
        first.sort();
        second.sort();
        let key = |v: &[Motif]| {
            v.iter()
                .map(|m| (m.id, m.dna_start, m.dna_end, m.frame))
                .collect::<Vec<_>>()
        };
        assert_eq!(key(&first), key(&second));
        assert_ne!(first[0].cmp(&first[1]), std::cmp::Ordering::Equal);
    }
}
