# 旧版索引 · 仅供追溯

[路线图](README.md) · [子定理](lemmas.md) · [受限下界](barriers.md) · [勘误](audit.md)

M 是原审计脚本的模块顺序，R 是历史报告编号。点击 M 查看原文，展开下方模块可直达声明行。R 链接需要原工作区。原注释与报告保留历史措辞，引用时以声明前提和本次勘误为准。

| 模块 | 报告 | 核心内容与限制 |
|---|---|---|
| [M01](proofs/M01_L1IPM_Witness.lean) | [R02](../../02_exact_m_o1_dissection.md) | 势垒单边界、见证比率、单步算术。另需势垒预算和 Taylor 上界。 |
| [M02](proofs/M02_LinearRouting_MinRatio.lean) | [R02](../../02_exact_m_o1_dissection.md) | 线性路由、环流分解、加权平均选边。查询开销另计。 |
| [M03](proofs/M03_RecursionTradeoff_Barriers.lean) | [R04](../../04_route_B_data_structure_barriers.md) | 同尺度递归和重频项模型的参数权衡。先证明模型适用。 |
| [M04](proofs/M04_ExpanderMatching_HopcroftKarp.lean) | [R05](../../05_route_C_non_L1_frameworks.md) | 扩展层增长与相交。匹配算法的分层构造另证。 |
| [M05](proofs/M05_FlatTrie_Linearity.lean) | [R03](../../03_route_A_interface_and_oblivious.md) | Trie 路由守恒、公共前缀消去。R10 已指出多尺度跳数缺口。 |
| [M06](proofs/M06_Round1_DualTrack_Theorems.lean) | [R06](../../06_round1_dual_track.md) | 星形分裂代价、精化、短路径计数。按各自模型使用。 |
| [M07](proofs/M07_M1_0_RandomWalkOverlay.lean) | [R07](../../07_M1_0_solved_random_walk_overlay.md) | 子树体积双计数、命中期望和提升守恒。核对条件分布。 |
| [M08](proofs/M08_M1_0_AuditClosure.lean) | [R08](../../08_round2_audit_closure_and_dual_track.md) | 固定对交换性、拆点、舍入。自适应更新需新论证。 |
| [M09](proofs/M09_Round2_Track1_Track2.lean) | [R08](../../08_round2_audit_closure_and_dual_track.md) | 梯度维护、单根负载和长路径权重。区分固定边与自选边。 |
| [M10](proofs/M10_Round3_Uncertainty_And_Proxy.lean) | [R09](../../09_round3_uncertainty_and_full_interface.md) | 稀疏度与负载乘积、长度代理、多尺度求和。需控制代理长度。 |
| [M11](proofs/M11_Stage2A_LazyOffset_Hodge.lean) | [R11](../../11_stage2A_lazy_offset_and_euler_shift.md) | 阈值、组堆和投影正交性。显式全部更新仍可能很贵。 |
| [M12](proofs/M12_Stage2A2_ShiftAndCutDichotomy.lean) | [R11](../../11_stage2A_lazy_offset_and_euler_shift.md) | 对称间隙、势差伸缩、Euler 偏移与割。查询结构另证。 |
| [M13](proofs/M13_Stage2A2b_HodgeL1_L2Sampling.lean) | [R12](../../12_stage2A2b_hodge_l1_and_l2_sampling.md) | Hodge 算子和抽样质量。核对混合与见证范数。 |
| [M14](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean) | [R13](../../13_stage2A2b_martingale_closure_and_next_plan.md) | 二阶矩、好边质量与命中概率。需实际随机过程满足矩条件。 |
| [M15](proofs/M15_Stage2A_EpochSnapshot_Complete.lean) | [R14](../../14_stage2A_complete_adaptive_epoch_snapshot.md) | 平方分布漂移、截断步与重建预算。仅适用于满足触发条件的轨迹。 |
| [M16](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean) | [R15](../../15_stage2B_weighted_barriers_and_architecture.md) | 归一化梯度冻结与两种抽样的标量坏例。图上可达性另证。 |
| [M17](proofs/M17_Stage2B_RecourseWall_And_Teleport.lean) | [R16](../../16_stage2B_universal_beta_d_wall_and_frontier.md) | 分层权衡、割信号抵消和翻倍。不能由单边推全程。 |
| [M18](proofs/M18_Stage2B_CoreCutDecomp_Positive.lean) | [R17](../../17_stage2B_core_external_positive_lemmas.md) | 核与外部分解后的二选一。构造及其维护成本另计。 |
| [M19](proofs/M19_Stage2B_MultiscaleUnfolding_Gap12.lean) | [R18](../../18_stage2B_multiscale_unfolding_closure.md) | 提升比率、多尺度直径递推和负载。要求每层直径可控。 |
| [M20](proofs/M20_Stage2B_BridgePromotion_WeightedShift.lean) | [R19](../../19_route1_autonomous_campaign_summary.md) | 球势、桥边与加权偏移。M23 给出双边割限制。 |
| [M21](proofs/M21_Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean) | [R19](../../19_route1_autonomous_campaign_summary.md) | MSF 级联上界、投影行和与预算。需实现投影和收费。 |
| [M22](proofs/M22_Stage2B_RealIPM_SnakeRefutation.lean) | [R19](../../19_route1_autonomous_campaign_summary.md) | 松弛长度数值和等差求和。未编码真实 IPM 状态演化。 |
| [M23](proofs/M23_Stage2B_2EdgeCut_Cancellation.lean) | [R20](../../20_stage3_bounded_breakthrough_and_route1_frontier.md) | 双边割及一般割的符号抵消。只限制该类割势。 |
| [M24](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean) | [R20](../../20_stage3_bounded_breakthrough_and_route1_frontier.md) | 冻结信号、反向 Markov、相对 Taylor 余项和重定心。注意指数。 |
| [M25](proofs/M25_Stage3_RackeSherman_BatchOracle.lean) | [R21](../../21_batch_linf_ipm_racke_sherman_breakthrough.md) | 伴随范数、行和、修正和误差预算。守恒修正的构造另证。 |
| [M26](proofs/M26_Stage3_BatchLinfIPM_UnboundedSlack.lean) | [R21](../../21_batch_linf_ipm_racke_sherman_breakthrough.md) | 批步下降、截断、振荡二次式与阈值。区分上界失效和真实反例。 |
| [M27](proofs/M27_Stage2B_DetourGuarded_Swap_Dichotomy.lean) | [R21](../../21_batch_linf_ipm_racke_sherman_breakthrough.md) | 绕路守卫与级联。只限相应交换规则。 |
| [M28](proofs/M28_Stage3_Hybrid_Sherman_Laplacian.lean) | [R22](../../22_hybrid_boxquad_fourway_separation_and_final_frontier.md) | 加权 Hodge 步和均衡振荡。未证明混合策略全局速率。 |
| [M29](proofs/M29_Stage3_BoxQuad_FourWaySeparation.lean) | [R22](../../22_hybrid_boxquad_fourway_separation_and_final_frontier.md) | 梯子衰减、BoxQuad 目标比较与逐点 Huber 恒等式。内层复杂度另计。 |
| [M30](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean) | [R23](../../23_boxquad_convergence_exact_integral_and_quadratic_rounding.md) | 射线最优性、活跃集预算与高信号修正。需单步下降、守恒和信号下限。 |
| [M31](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean) | [R24](../../24_hodge_truncated_static_boxquad_and_sqrt_m_floor.md) | 范数下界、二范数球包含与软阈值。缺原对偶迭代不变量。 |
| [M32](proofs/M32_Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean) | [R25](../../25_p0_p1_p2_p3_connected_wall_l1_overcharge_and_m13_frontier.md) | 软阈值和线性收费坏例、能量平衡、条件深度。图族参数需独立验证。 |
| [M33](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean) | [R26](../../26_p0_serial_bottleneck_refutes_boxquad_polylog.md) | 贴壁驻点、增长帽、分段计数。hslam 与 hcross 是输入。 |
| [M34](proofs/M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean) | [R27](../../27_routeA_routeB_asymmetric_residual_diode_domino_and_hysteresis_wall.md) | 单侧主控、线搜索挡板、二极管符号与蛇形平均值。参见新增收缩证明。 |
| [M35](proofs/M35_Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean) | [R28](../../28_atomic1_asymboxquad_equivalence_and_symmetric_oracle_walls.md) | 返回流比例、泄漏和内层标量障碍。未证精确双向等价。 |
| [M36](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean) | [R29](../../29_atomic2_dynamic_tree_localmin_voronoi_and_subpoly_wall.md) | 交换守卫、StarShift、Voronoi 和递归权衡。核对邻域及代价模型。 |
| [M37](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean) | [R30](../../30_track1_decremental_wall_and_track2_exact_sp_mincost_flow.md) | 冻结长度、SP 支撑线、小并大。总时间用到了假设的单轮开销。 |
| [M38](proofs/M38_Stage3_BoundedTreewidth_TropicalL1IPM.lean) | [R31](../../31_bounded_treewidth_tropical_l1_ipm.md) | 负圈阈值、门户预算和条件工作量。缺路径状态与重建证明。 |
| [M39](proofs/M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean) | [R32](../../32_single_scale_spt_treewidth_tau4_and_planar_barrier.md) | 单尺度见证和条件工作量。平面部分只证阈值等价。 |
| [M40](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean) | [R33](../../33_weapons_ABC_directed_precond_bourgain_and_blocking_flow_walls.md) | 对称泛函、DAG、距离坐标和阻断流。需限定表示和扫描方式。 |
| [M41](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean) | [R34](../../34_omv_monotonicity_impossibility_and_two_tier_tau3_logn_treewidth.md) | 四层图可达性、3/2 间隙、反对称性和匹配。时间下界依赖猜想。 |
| [M42](proofs/M42_Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean) | [R34](../../34_omv_monotonicity_impossibility_and_two_tier_tau3_logn_treewidth.md) | 双层漂移、触发次数与总成本。检查 hpack、hW1、hW2、hWg。 |
| [M43](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean) | [R35](../../35_tight_alpha_log2_rank1_tropical_and_apsp_tightness.md) | 下降算术、秩一更新、反单调与单项 min-plus 比较。未证 APSP 时间下界。 |
| [M44](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean) | [R36](../../36_johnson_pruning_and_end_to_end_executable_lean4_verification.md) | SP 递归可行性和 Johnson 不变量。没有通用最小费用流证书。 |
| [M45](proofs/M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean) | [R37](../../37_final_boss_subcritical_beta_and_dumbbell_expander.md) | 递归必要条件、剪枝上界和直径条件。报告把上界读反。 |
| [M46](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean) | [R38](../../38_spgraft_acyclicity_and_double_broom_kswap_wall.md) | 深度改挂、鸽巢和条件直径。割电导常数见修订。 |
| [M47](proofs/M47_Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean) | [R39](../../39_multitree_ensemble_adaptive_destruction_and_dp_wall.md) | 重心和多树条件推论、整批重建与副本开销。必须扣除重边。 |
| [M48](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean) | [R40](../../40_route1_mwu_decremental_dag_sssp_and_push_relabel.md) | 浅层预算、逐跳舍入和同步高度。重标号下界是前提。 |

## 逐条声明

原快照含 192 个 theorem、18 个公开 lemma。另一个 private lemma 随所在文件编译。新增 5 条独立列在 Repairs。[公理清单](evidence/axioms.tsv)

<details><summary>M01_L1IPM_Witness (3)</summary>

- theorem [edge_barrier_identity](proofs/M01_L1IPM_Witness.lean#L24)
- theorem [l1_ipm_witness_ratio](proofs/M01_L1IPM_Witness.lean#L58)
- theorem [l1_ipm_step_progress](proofs/M01_L1IPM_Witness.lean#L107)

</details>

<details><summary>M02_LinearRouting_MinRatio (7)</summary>

- lemma [expand_stdEdge](proofs/M02_LinearRouting_MinRatio.lean#L39)
- theorem [fundamental_circulation_conservation](proofs/M02_LinearRouting_MinRatio.lean#L51)
- lemma [sum_fundCirc_eq](proofs/M02_LinearRouting_MinRatio.lean#L60)
- theorem [exact_linear_circulation_decomp](proofs/M02_LinearRouting_MinRatio.lean#L83)
- theorem [exact_gradient_linearity](proofs/M02_LinearRouting_MinRatio.lean#L99)
- theorem [mediant_min_ratio_existence](proofs/M02_LinearRouting_MinRatio.lean#L130)
- theorem [non_splittability_identity](proofs/M02_LinearRouting_MinRatio.lean#L214)

</details>

<details><summary>M03_RecursionTradeoff_Barriers (4)</summary>

- theorem [same_scale_recursion_lower_bound](proofs/M03_RecursionTradeoff_Barriers.lean#L27)
- theorem [doubly_exponential_polylog_stretch](proofs/M03_RecursionTradeoff_Barriers.lean#L70)
- theorem [l2_heavy_hitter_tradeoff](proofs/M03_RecursionTradeoff_Barriers.lean#L84)
- theorem [elementwise_umv_gap_cap](proofs/M03_RecursionTradeoff_Barriers.lean#L142)

</details>

<details><summary>M04_ExpanderMatching_HopcroftKarp (2)</summary>

- theorem [expander_layer_growth](proofs/M04_ExpanderMatching_HopcroftKarp.lean#L33)
- theorem [expander_forced_intersection](proofs/M04_ExpanderMatching_HopcroftKarp.lean#L64)

</details>

<details><summary>M05_FlatTrie_Linearity (3)</summary>

- theorem [flat_trie_flow_conservation](proofs/M05_FlatTrie_Linearity.lean#L42)
- theorem [flat_trie_routes_uv](proofs/M05_FlatTrie_Linearity.lean#L71)
- theorem [flat_trie_lca_cancellation](proofs/M05_FlatTrie_Linearity.lean#L90)

</details>

<details><summary>M06_Round1_DualTrack_Theorems (4)</summary>

- theorem [merge_only_star_of_segments_obstruction](proofs/M06_Round1_DualTrack_Theorems.lean#L43)
- theorem [star_topological_recourse_flip](proofs/M06_Round1_DualTrack_Theorems.lean#L75)
- theorem [approx_to_exact_flow_rounds](proofs/M06_Round1_DualTrack_Theorems.lean#L91)
- theorem [short_path_pigeonhole_and_blocking](proofs/M06_Round1_DualTrack_Theorems.lean#L135)

</details>

<details><summary>M07_M1_0_RandomWalkOverlay (5)</summary>

- theorem [tree_subtree_volume_sum](proofs/M07_M1_0_RandomWalkOverlay.lean#L36)
- theorem [average_subtree_volume_bound](proofs/M07_M1_0_RandomWalkOverlay.lean#L73)
- theorem [stationary_edge_hit_expectation](proofs/M07_M1_0_RandomWalkOverlay.lean#L88)
- theorem [m1_0_expected_repair_work_bound](proofs/M07_M1_0_RandomWalkOverlay.lean#L111)
- theorem [overlay_lifted_routing_conservation](proofs/M07_M1_0_RandomWalkOverlay.lean#L136)

</details>

<details><summary>M08_M1_0_AuditClosure (3)</summary>

- theorem [sn_exchangeability_fixed_pair_bound](proofs/M08_M1_0_AuditClosure.lean#L42)
- theorem [vertex_splitting_conductance_preservation](proofs/M08_M1_0_AuditClosure.lean#L73)
- theorem [per_round_rounding_exact_unit_flow](proofs/M08_M1_0_AuditClosure.lean#L118)

</details>

<details><summary>M09_Round2_Track1_Track2 (4)</summary>

- theorem [m1_0_exact_gradient_update_work](proofs/M09_Round2_Track1_Track2.lean#L37)
- theorem [single_tree_root_pigeonhole_barrier](proofs/M09_Round2_Track1_Track2.lean#L53)
- theorem [directed_lc_expander_dilution_barrier](proofs/M09_Round2_Track1_Track2.lean#L72)
- theorem [mwu_long_path_weight_increment_bound](proofs/M09_Round2_Track1_Track2.lean#L85)

</details>

<details><summary>M10_Round3_Uncertainty_And_Proxy (4)</summary>

- lemma [sink_pigeonhole](proofs/M10_Round3_Uncertainty_And_Proxy.lean#L39)
- theorem [linear_routing_uncertainty_principle](proofs/M10_Round3_Uncertainty_And_Proxy.lean#L66)
- theorem [length_normalized_proxy_valid_and_complete](proofs/M10_Round3_Uncertainty_And_Proxy.lean#L97)
- theorem [scale_geometric_sum_no_blowup](proofs/M10_Round3_Uncertainty_And_Proxy.lean#L162)

</details>

<details><summary>M11_Stage2A_LazyOffset_Hodge (4)</summary>

- theorem [threshold_linearization_iff](proofs/M11_Stage2A_LazyOffset_Hodge.lean#L33)
- theorem [group_heap_top_equiv](proofs/M11_Stage2A_LazyOffset_Hodge.lean#L53)
- theorem [one_level_heavy_light_sqrt_tradeoff](proofs/M11_Stage2A_LazyOffset_Hodge.lean#L71)
- theorem [hodge_pythagorean_anti_cancellation](proofs/M11_Stage2A_LazyOffset_Hodge.lean#L93)

</details>

<details><summary>M12_Stage2A2_ShiftAndCutDichotomy (6)</summary>

- theorem [umv_symmetric_gap_bound](proofs/M12_Stage2A2_ShiftAndCutDichotomy.lean#L39)
- theorem [umv_gap_two_achievable](proofs/M12_Stage2A2_ShiftAndCutDichotomy.lean#L56)
- theorem [telescoping_sum_pigeonhole](proofs/M12_Stage2A2_ShiftAndCutDichotomy.lean#L79)
- theorem [ell_inf_shift_case1_approx](proofs/M12_Stage2A2_ShiftAndCutDichotomy.lean#L101)
- theorem [ell_inf_shift_case2_approx](proofs/M12_Stage2A2_ShiftAndCutDichotomy.lean#L131)
- theorem [cut_potential_l1_drop](proofs/M12_Stage2A2_ShiftAndCutDichotomy.lean#L151)

</details>

<details><summary>M13_Stage2A2b_HodgeL1_L2Sampling (5)</summary>

- theorem [hodge_linf_operator_bound](proofs/M13_Stage2A2b_HodgeL1_L2Sampling.lean#L34)
- lemma [geom_sum_le_inv](proofs/M13_Stage2A2b_HodgeL1_L2Sampling.lean#L56)
- theorem [lazy_walk_l1_tail_bound](proofs/M13_Stage2A2b_HodgeL1_L2Sampling.lean#L73)
- theorem [l1_ipm_hodge_l2_lower_bound](proofs/M13_Stage2A2b_HodgeL1_L2Sampling.lean#L122)
- theorem [l2_sampling_anti_noise_hit_prob](proofs/M13_Stage2A2b_HodgeL1_L2Sampling.lean#L155)

</details>

<details><summary>M14_Stage2A2b_MartingaleCycleExtraction (6)</summary>

- theorem [l1_ipm_end_to_end_hodge_l2_bound](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean#L42)
- theorem [scale_free_l2_sampling_mass](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean#L91)
- theorem [l2_weighted_markov_calm_edges](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean#L150)
- theorem [union_bound_good_and_calm_half_mass](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean#L176)
- theorem [signed_paley_zygmund_cycle_hit](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean#L194)
- theorem [martingale_orthogonality_second_moment](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean#L269)

</details>

<details><summary>M15_Stage2A_EpochSnapshot_Complete (7)</summary>

- lemma [abs_sum_mul_le_sqrt_mul_sqrt](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L37)
- lemma [l2_triangle_ineq](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L60)
- theorem [l2_prob_tv_drift_bound](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L92)
- theorem [snapshot_mass_preservation](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L209)
- theorem [holder_l2_sq_le_linf_mul_l1](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L245)
- theorem [clamped_ipm_step_relative_gap_bound](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L259)
- theorem [epoch_amortized_total_work](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L289)

</details>

<details><summary>M16_Stage2B_WeightedBarriers_And_Freezing (7)</summary>

- theorem [weighted_barrier_grad_bounded](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean#L40)
- lemma [barrier_deriv_ordered](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean#L56)
- theorem [weighted_barrier_derivative_freezes](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean#L101)
- theorem [stage2B_unweighted_l2_sampling_collapse](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean#L135)
- theorem [stage2B_length_weighted_sampling_collapse](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean#L161)
- theorem [weighted_expander_suppresses_heavy_edges](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean#L179)
- theorem [weighted_hodge_l1_norm_sqrt_n_separation](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean#L204)

</details>

<details><summary>M17_Stage2B_RecourseWall_And_Teleport (4)</summary>

- theorem [universal_beta_d_log_product_wall](proofs/M17_Stage2B_RecourseWall_And_Teleport.lean#L43)
- theorem [doubly_exp_rebuild_sqrt_wall](proofs/M17_Stage2B_RecourseWall_And_Teleport.lean#L77)
- theorem [cut_teleportation_signal_identity](proofs/M17_Stage2B_RecourseWall_And_Teleport.lean#L98)
- theorem [small_slack_length_doubling_steps](proofs/M17_Stage2B_RecourseWall_And_Teleport.lean#L123)

</details>

<details><summary>M18_Stage2B_CoreCutDecomp_Positive (3)</summary>

- theorem [witness_core_external_exact_decomp](proofs/M18_Stage2B_CoreCutDecomp_Positive.lean#L43)
- theorem [cut_routing_length_bound](proofs/M18_Stage2B_CoreCutDecomp_Positive.lean#L106)
- theorem [superscale_no_multiplicative_blowup](proofs/M18_Stage2B_CoreCutDecomp_Positive.lean#L122)

</details>

<details><summary>M19_Stage2B_MultiscaleUnfolding_Gap12 (3)</summary>

- theorem [lifted_circulation_exact_ratio](proofs/M19_Stage2B_MultiscaleUnfolding_Gap12.lean#L37)
- theorem [multiscale_unfolded_diameter_bound](proofs/M19_Stage2B_MultiscaleUnfolding_Gap12.lean#L54)
- theorem [multiscale_union_tree_witness_load](proofs/M19_Stage2B_MultiscaleUnfolding_Gap12.lean#L92)

</details>

<details><summary>M20_Stage2B_BridgePromotion_WeightedShift (4)</summary>

- theorem [weighted_ball_potential_bridge_promotion](proofs/M20_Stage2B_BridgePromotion_WeightedShift.lean#L44)
- theorem [weighted_telescoping_mediant_pigeonhole](proofs/M20_Stage2B_BridgePromotion_WeightedShift.lean#L76)
- theorem [weighted_euler_shift_case1_approx](proofs/M20_Stage2B_BridgePromotion_WeightedShift.lean#L103)
- theorem [weighted_euler_shift_case2_approx](proofs/M20_Stage2B_BridgePromotion_WeightedShift.lean#L141)

</details>

<details><summary>M21_Stage2B_MSFSwap_Cascade_And_L1Oblivious (3)</summary>

- theorem [msf_swap_stretch_cascade_bound](proofs/M21_Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean#L37)
- theorem [l1_oblivious_projection_optimality](proofs/M21_Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean#L55)
- theorem [ipm_total_length_doubling_budget](proofs/M21_Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean#L76)

</details>

<details><summary>M22_Stage2B_RealIPM_SnakeRefutation (2)</summary>

- theorem [central_path_length_separation](proofs/M22_Stage2B_RealIPM_SnakeRefutation.lean#L29)
- theorem [snake_mst_column_detour_sqrt_n](proofs/M22_Stage2B_RealIPM_SnakeRefutation.lean#L39)

</details>

<details><summary>M23_Stage2B_2EdgeCut_Cancellation (3)</summary>

- theorem [two_edge_cut_zero_potential_pairing](proofs/M23_Stage2B_2EdgeCut_Cancellation.lean#L31)
- theorem [short_loop_two_edge_cut_promotion_blowup](proofs/M23_Stage2B_2EdgeCut_Cancellation.lean#L43)
- theorem [general_cut_zero_net_flow_blindness](proofs/M23_Stage2B_2EdgeCut_Cancellation.lean#L68)

</details>

<details><summary>M24_Stage3_BoundedSlack_GeneralGraph_IPM (7)</summary>

- lemma [abs_inner_le_l2_mul_l2](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L48)
- theorem [frozen_circulation_signal_preservation](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L81)
- theorem [case1_case2_cost_ratio_dichotomy](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L155)
- theorem [reverse_markov_bounded_ratio_hit_prob](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L202)
- theorem [scale_free_relative_taylor_error_inv_sq](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L249)
- theorem [cycle_relative_taylor_error_hop_independent](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L297)
- theorem [amortized_relative_recenterings_budget](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L321)

</details>

<details><summary>M25_Stage3_RackeSherman_BatchOracle (4)</summary>

- theorem [racke_adjoint_dual_preconditioner](proofs/M25_Stage3_RackeSherman_BatchOracle.lean#L44)
- theorem [laminar_cut_matrix_unit_row_sum](proofs/M25_Stage3_RackeSherman_BatchOracle.lean#L63)
- theorem [exact_cancellation_rounding_three_quarters](proofs/M25_Stage3_RackeSherman_BatchOracle.lean#L90)
- theorem [sherman_area_convexity_polylog_iters](proofs/M25_Stage3_RackeSherman_BatchOracle.lean#L144)

</details>

<details><summary>M26_Stage3_BatchLinfIPM_UnboundedSlack (4)</summary>

- theorem [batch_linf_step_potential_drop](proofs/M26_Stage3_BatchLinfIPM_UnboundedSlack.lean#L42)
- theorem [cycle_capping_feasibility_and_no_escape_opt_bound](proofs/M26_Stage3_BatchLinfIPM_UnboundedSlack.lean#L73)
- theorem [equilibrium_oscillation_dilution_wall](proofs/M26_Stage3_BatchLinfIPM_UnboundedSlack.lean#L120)
- theorem [l1_threshold_restores_constant_step](proofs/M26_Stage3_BatchLinfIPM_UnboundedSlack.lean#L135)

</details>

<details><summary>M27_Stage2B_DetourGuarded_Swap_Dichotomy (3)</summary>

- theorem [strict_detour_guarded_swap_monotone](proofs/M27_Stage2B_DetourGuarded_Swap_Dichotomy.lean#L30)
- theorem [anisotropic_grid_strict_swap_deadlock](proofs/M27_Stage2B_DetourGuarded_Swap_Dichotomy.lean#L40)
- theorem [spiral_triangle_cascade_stretch_blowup](proofs/M27_Stage2B_DetourGuarded_Swap_Dichotomy.lean#L49)

</details>

<details><summary>M28_Stage3_Hybrid_Sherman_Laplacian (3)</summary>

- theorem [weighted_hodge_linf_strictly_above_alpha](proofs/M28_Stage3_Hybrid_Sherman_Laplacian.lean#L41)
- theorem [laplacian_step_constant_max_edge_speed_and_drop](proofs/M28_Stage3_Hybrid_Sherman_Laplacian.lean#L66)
- theorem [hybrid_kills_equilibrium_oscillation](proofs/M28_Stage3_Hybrid_Sherman_Laplacian.lean#L130)

</details>

<details><summary>M29_Stage3_BoxQuad_FourWaySeparation (4)</summary>

- theorem [resistive_ladder_exponential_voltage_decay](proofs/M29_Stage3_BoxQuad_FourWaySeparation.lean#L45)
- theorem [hybrid_simultaneous_failure_on_tail_ladder](proofs/M29_Stage3_BoxQuad_FourWaySeparation.lean#L77)
- theorem [boxquad_universal_dominance_over_all_circulations](proofs/M29_Stage3_BoxQuad_FourWaySeparation.lean#L118)
- theorem [boxquad_huber_pointwise_optimality_and_irls_identity](proofs/M29_Stage3_BoxQuad_FourWaySeparation.lean#L154)

</details>

<details><summary>M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding (5)</summary>

- theorem [boxquad_kkt_quadratic_lower_bound](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean#L45)
- theorem [boxquad_nonempty_clamped_witness_and_active_budget](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean#L118)
- theorem [boxquad_low_opt_escaping_concentration_and_voltage_wall](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean#L164)
- theorem [boxquad_exact_quadratic_cancellation_rounding](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean#L208)
- theorem [boxquad_static_polylog_high_signal_rounding_half_opt](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean#L299)

</details>

<details><summary>M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad (5)</summary>

- theorem [boxquad_sharp_witness_linf_drop_no_alpha_loss](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean#L51)
- theorem [ye_primal_dual_norm_floor_three_quarters](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean#L95)
- theorem [boxquad_contains_l2_ball_dominance](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean#L210)
- theorem [hodge_soft_threshold_exact_properties](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean#L232)
- theorem [hodge_truncated_boxquad_upper_and_lap_ratio](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean#L286)

</details>

<details><summary>M32_Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost (5)</summary>

- theorem [p0_connected_long_light_trap_kills_ht_sherman](proofs/M32_Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean#L43)
- theorem [p1_l1_toll_overcharges_small_y_spine_vs_boxquad](proofs/M32_Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean#L73)
- theorem [p2_dual_rayleigh_resistance_doubling_energy_increase](proofs/M32_Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean#L91)
- theorem [p2_m_one_third_smooth_boost_optimal_balance](proofs/M32_Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean#L125)
- theorem [p3_polylog_outer_bound_under_bounded_unlocking_depth](proofs/M32_Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean#L148)

</details>

<details><summary>M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog (4)</summary>

- theorem [serial_chain_premature_wall_slamming](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean#L48)
- theorem [trust_region_multiplicative_escape_cap](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean#L104)
- theorem [serial_bottleneck_disjoint_epochs_lower_bound](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean#L181)
- theorem [tight_refutation_of_polylog_outer_iterations_alpha_and_log](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean#L266)

</details>

<details><summary>M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis (4)</summary>

- theorem [asym_residual_majorizer_log_outer_iterations](proofs/M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean#L59)
- theorem [long_step_symmetric_boxquad_single_stage_cap](proofs/M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean#L108)
- theorem [diode_domino_chain_exact_single_flip_per_solve](proofs/M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean#L132)
- theorem [flat_dynamic_msf_decrease_restore_hysteresis_wall](proofs/M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean#L181)

</details>

<details><summary>M35_Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers (4)</summary>

- theorem [asym_boxquad_single_call_maxflow_equivalence](proofs/M35_Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean#L55)
- theorem [serial_fake_path_trap_kills_homosherman](proofs/M35_Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean#L97)
- theorem [huber_diode_dual_one_smooth_and_condition_number_wall](proofs/M35_Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean#L134)
- theorem [shifted_symmetric_box_backward_leakage_wall](proofs/M35_Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean#L186)

</details>

<details><summary>M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall (4)</summary>

- theorem [stretch_guarded_swap_no_fixed_point_under_max_stretch_wall](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean#L51)
- theorem [star_shift_strict_1swap_local_minimum_omega_sqrt_n](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean#L69)
- theorem [voronoi_mpx_single_edge_toggle_recourse_vs_stretch_wall](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean#L125)
- theorem [recursive_contraction_subpolynomial_barrier](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean#L145)

</details>

<details><summary>M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad (5)</summary>

- theorem [monotone_envelope_additive_crawling_wall](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L54)
- theorem [sp_series_parallel_exact_subdifferential_duality](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L120)
- lemma [SPTree.one_le_size](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L165)
- theorem [sp_small_to_large_merge_work_n_log_n](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L177)
- theorem [exact_sp_mincost_flow_m_log2_m_log_mUW](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L234)

</details>

<details><summary>M38_Stage3_BoundedTreewidth_TropicalL1IPM (4)</summary>

- theorem [tropical_negative_cycle_iff_min_ratio_below_lambda](proofs/M38_Stage3_BoundedTreewidth_TropicalL1IPM.lean#L46)
- theorem [lazy_portal_budget_slack_fidelity](proofs/M38_Stage3_BoundedTreewidth_TropicalL1IPM.lean#L76)
- theorem [lazy_portal_total_leaf_triggers_bound](proofs/M38_Stage3_BoundedTreewidth_TropicalL1IPM.lean#L112)
- theorem [bounded_treewidth_tropical_l1_ipm_polylog_total_work](proofs/M38_Stage3_BoundedTreewidth_TropicalL1IPM.lean#L133)

</details>

<details><summary>M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction (4)</summary>

- theorem [single_fixed_scale_alpha_quarter_always_has_neg_cycle](proofs/M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean#L50)
- theorem [spt_tree_portal_count_reduces_ancestors_to_tau_H](proofs/M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean#L76)
- theorem [single_scale_spt_treewidth_l1_ipm_tau4_work](proofs/M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean#L122)
- theorem [planar_exact_neg_cycle_reduces_to_distance_query](proofs/M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean#L138)

</details>

<details><summary>M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls (5)</summary>

- lemma [transGen_topo_lt](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean#L49)
- theorem [weaponA_linear_directed_preconditioner_impossibility_and_dag_scc](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean#L66)
- theorem [weaponB_bourgain_embedding_single_edge_toggle_omega_n](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean#L96)
- theorem [weaponC_dinic_goldberg_rao_sqrt_m_phase_wall](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean#L128)
- theorem [weaponC_relaxed_blocking_flow_braess_interference](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean#L173)

</details>

<details><summary>M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM (6)</summary>

- lemma [fwdEdge_rank_lt](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean#L63)
- lemma [fwdEdge_transGen_rank_lt](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean#L67)
- theorem [oumv_directed_min_ratio_cycle_infinite_gap_reduction](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean#L82)
- theorem [oumv_undirected_min_ratio_cycle_three_halves_gap](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean#L139)
- theorem [incremental_only_skew_symmetry_bypass_wall](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean#L162)
- theorem [monotone_split_alternating_cycle_blindness](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean#L182)

</details>

<details><summary>M42_Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN (4)</summary>

- theorem [two_tier_global_acc_exact_slack_fidelity](proofs/M42_Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean#L46)
- theorem [two_tier_heavy_triggers_independent_of_tau_and_H](proofs/M42_Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean#L74)
- theorem [two_tier_light_flushes_bound](proofs/M42_Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean#L97)
- theorem [two_tier_treewidth_tropical_l1_ipm_tau3_logn_work](proofs/M42_Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean#L122)

</details>

<details><summary>M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound (4)</summary>

- theorem [exact_alpha_order_step_drop_log2_iters](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L58)
- theorem [rank1_tropical_decrease_exact_tau2_update](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L81)
- theorem [l1_ipm_dual_arc_opposite_monotonicity](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L122)
- theorem [apsp_hardness_of_tropical_bag_merge](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L140)

</details>

<details><summary>M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable (8)</summary>

- lemma [sp_maxFlowCap_nonneg](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L85)
- theorem [sp_executable_route_feasible_and_exact](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L100)
- theorem [sp_executable_maxflow_equals_mincut](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L136)
- lemma [tropicalRelax_preserves_johnson](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L171)
- lemma [execFloydWarshallList_preserves_johnson](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L184)
- theorem [exec_floyd_warshall_johnson_soundness](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L203)
- lemma [execFloydWarshallList_le_init](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L223)
- theorem [exec_floyd_warshall_monotone_and_rank1_sound](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L243)

</details>

<details><summary>M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander (4)</summary>

- theorem [subcritical_beta_threshold_for_polylog](proofs/M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean#L51)
- theorem [boundary_linked_expander_pruning_beta_cancellation](proofs/M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean#L88)
- theorem [dumbbell_expander_omniscient_1swap_diameter_doubling](proofs/M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean#L128)
- theorem [hlt_diameter_cap_breaks_monotone_level_potential](proofs/M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean#L148)

</details>

<details><summary>M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall (5)</summary>

- lemma [parent_transGen_depth_lt](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean#L43)
- theorem [spgraft_depth_monotone_reparent_acyclic](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean#L60)
- theorem [double_broom_pigeonhole_untouched_tails](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean#L82)
- theorem [double_broom_kswap_diameter_doubling_wall](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean#L133)
- theorem [double_broom_polylog_conductance_valid_expander](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean#L161)

</details>

<details><summary>M47_Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall (4)</summary>

- theorem [expander_centroid_cut_load_omega_n](proofs/M47_Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean#L45)
- theorem [multitree_ensemble_adaptive_k_deletion_total_destruction](proofs/M47_Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean#L73)
- theorem [multitree_lazy_rebuild_zero_amortized_gain](proofs/M47_Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean#L90)
- theorem [dp_oblivious_reduction_m_three_halves_wall](proofs/M47_Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean#L104)

</details>

<details><summary>M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel (5)</summary>

- theorem [mwu_decremental_sssp_positive_shallow_bound](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean#L50)
- theorem [dag_hop_rounding_multiplicative_and_additive_wall](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean#L81)
- theorem [dag_topological_binary_rounding_sum_barrier](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean#L113)
- lemma [admissible_path_exact_height](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean#L124)
- theorem [push_relabel_deadend_quadratic_relabels_and_height_cap_wall](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean#L152)

</details>

<details><summary>Repairs (5)</summary>

- theorem [asym_gap_contraction](checks/Repairs.lean#L7)
- theorem [geometric_gap](checks/Repairs.lean#L18)
- theorem [pruning_premises_allow_zero](checks/Repairs.lean#L30)
- theorem [broom_cut_lt_claim](checks/Repairs.lean#L38)
- theorem [staggered_heights](checks/Repairs.lean#L46)

</details>

## 历史材料与实验

根目录的 [早期总览](../../00_MASTER_REPORT.md)、[末版总表](../../00_MASTER_THEOREM_MAP_39_MODULES.md) 与 [白板](../../route1/WHITEBOARD.md) 按时间保存。以下从报告正文抽取脚本名，同一脚本可出现多次。

- [R01 · frontier_and_barriers](../../01_frontier_and_barriers.md)
- [R02 · exact_m_o1_dissection](../../02_exact_m_o1_dissection.md)
- [R03 · route_A_interface_and_oblivious](../../03_route_A_interface_and_oblivious.md)
- [R04 · route_B_data_structure_barriers](../../04_route_B_data_structure_barriers.md)
- [R05 · route_C_non_L1_frameworks](../../05_route_C_non_L1_frameworks.md)
- [R06 · round1_dual_track](../../06_round1_dual_track.md)
- [R07 · M1_0_solved_random_walk_overlay](../../07_M1_0_solved_random_walk_overlay.md)
  - [verify_M1_0_random_walk_overlay](experiments/verify_M1_0_random_walk_overlay.py)
- [R08 · round2_audit_closure_and_dual_track](../../08_round2_audit_closure_and_dual_track.md)
  - [verify_round2_gradient_and_longpath](experiments/verify_round2_gradient_and_longpath.py)
- [R09 · round3_uncertainty_and_full_interface](../../09_round3_uncertainty_and_full_interface.md)
  - [verify_round3_full_ipm_interface](experiments/verify_round3_full_ipm_interface.py)
- [R10 · M1_1_2D_grid_barrier](../../10_M1_1_2D_grid_barrier.md)
- [R11 · stage2A_lazy_offset_and_euler_shift](../../11_stage2A_lazy_offset_and_euler_shift.md)
  - [verify_stage2A2_euler_shift](experiments/verify_stage2A2_euler_shift.py)
  - [verify_stage2A2_live_ipm](experiments/verify_stage2A2_live_ipm.py)
  - [verify_stage2A_lazy_offset](experiments/verify_stage2A_lazy_offset.py)
- [R12 · stage2A2b_hodge_l1_and_l2_sampling](../../12_stage2A2b_hodge_l1_and_l2_sampling.md)
  - [verify_stage2A2b_hodge_l2](experiments/verify_stage2A2b_hodge_l2.py)
- [R13 · stage2A2b_martingale_closure_and_next_plan](../../13_stage2A2b_martingale_closure_and_next_plan.md)
  - [verify_stage2A2b_full_sketch_oracle](experiments/verify_stage2A2b_full_sketch_oracle.py)
- [R14 · stage2A_complete_adaptive_epoch_snapshot](../../14_stage2A_complete_adaptive_epoch_snapshot.md)
  - [verify_stage2A_epoch_snapshot_end_to_end](experiments/verify_stage2A_epoch_snapshot_end_to_end.py)
- [R15 · stage2B_weighted_barriers_and_architecture](../../15_stage2B_weighted_barriers_and_architecture.md)
  - [verify_stage2B_weighted_barriers_and_collapse](experiments/verify_stage2B_weighted_barriers_and_collapse.py)
- [R16 · stage2B_universal_beta_d_wall_and_frontier](../../16_stage2B_universal_beta_d_wall_and_frontier.md)
  - [verify_stage2B_recourse_and_teleport](experiments/verify_stage2B_recourse_and_teleport.py)
- [R17 · stage2B_core_external_positive_lemmas](../../17_stage2B_core_external_positive_lemmas.md)
  - [verify_stage2B_core_cut_live_ipm](experiments/verify_stage2B_core_cut_live_ipm.py)
- [R18 · stage2B_multiscale_unfolding_closure](../../18_stage2B_multiscale_unfolding_closure.md)
  - [verify_stage2B_multiscale_dense_ipm](experiments/verify_stage2B_multiscale_dense_ipm.py)
- [R19 · route1_autonomous_campaign_summary](../../19_route1_autonomous_campaign_summary.md)
  - [verify_stage2B_deep_msf_stress](experiments/verify_stage2B_deep_msf_stress.py)
  - [verify_stage2B_degenerate_st_grid](experiments/verify_stage2B_degenerate_st_grid.py)
  - [verify_stage2B_dynamic_multiscale_and_grid](experiments/verify_stage2B_dynamic_multiscale_and_grid.py)
  - [verify_stage2B_real_ipm_snake_counterexample](experiments/verify_stage2B_real_ipm_snake_counterexample.py)
- [R20 · stage3_bounded_breakthrough_and_route1_frontier](../../20_stage3_bounded_breakthrough_and_route1_frontier.md)
  - [verify_stage2B_2edge_cut_ladder](experiments/verify_stage2B_2edge_cut_ladder.py)
  - [verify_stage2B_full_integrated_weighted_ipm](experiments/verify_stage2B_full_integrated_weighted_ipm.py)
  - [verify_stage3_bounded_general_graph_ipm](experiments/verify_stage3_bounded_general_graph_ipm.py)
- [R21 · batch_linf_ipm_racke_sherman_breakthrough](../../21_batch_linf_ipm_racke_sherman_breakthrough.md)
  - [verify_sprint7_real_sherman_end_to_end](experiments/verify_sprint7_real_sherman_end_to_end.py)
- [R22 · hybrid_boxquad_fourway_separation_and_final_frontier](../../22_hybrid_boxquad_fourway_separation_and_final_frontier.md)
  - [verify_sprint10c_verified_4way_separation](experiments/verify_sprint10c_verified_4way_separation.py)
  - [verify_sprint11_redteam_boxquad_and_real_lp_free](experiments/verify_sprint11_redteam_boxquad_and_real_lp_free.py)
- [R23 · boxquad_convergence_exact_integral_and_quadratic_rounding](../../23_boxquad_convergence_exact_integral_and_quadratic_rounding.md)
  - [verify_sprint12_zadeh_tropical_and_inner_boxquad](experiments/verify_sprint12_zadeh_tropical_and_inner_boxquad.py)
  - [verify_sprint13_exact_integral_boxquad](experiments/verify_sprint13_exact_integral_boxquad.py)
- [R24 · hodge_truncated_static_boxquad_and_sqrt_m_floor](../../24_hodge_truncated_static_boxquad_and_sqrt_m_floor.md)
  - [verify_sprint14_hodge_truncated_sherman_and_outer_attack](experiments/verify_sprint14_hodge_truncated_sherman_and_outer_attack.py)
  - [verify_sprint15_ht_boxquad_and_pd_boxquad](experiments/verify_sprint15_ht_boxquad_and_pd_boxquad.py)
- [R25 · p0_p1_p2_p3_connected_wall_l1_overcharge_and_m13_frontier](../../25_p0_p1_p2_p3_connected_wall_l1_overcharge_and_m13_frontier.md)
  - [verify_sprint16_p0_p1_ht_counterexample_and_multiscale](experiments/verify_sprint16_p0_p1_ht_counterexample_and_multiscale.py)
  - [verify_sprint17_p1_l1toll_p2_energy_boost_p3_depth](experiments/verify_sprint17_p1_l1toll_p2_energy_boost_p3_depth.py)
- [R26 · p0_serial_bottleneck_refutes_boxquad_polylog](../../26_p0_serial_bottleneck_refutes_boxquad_polylog.md)
  - [verify_sprint18_p0_serial_bottleneck_refutes_boxquad](experiments/verify_sprint18_p0_serial_bottleneck_refutes_boxquad.py)
  - [verify_sprint19_p0_alpha_vs_logbarrier_serial_chain](experiments/verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py)
- [R27 · routeA_routeB_asymmetric_residual_diode_domino_and_hysteresis_wall](../../27_routeA_routeB_asymmetric_residual_diode_domino_and_hysteresis_wall.md)
  - [verify_sprint20_routeB_asymmetric_and_longstep_boxquad](experiments/verify_sprint20_routeB_asymmetric_and_longstep_boxquad.py)
  - [verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm](experiments/verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm.py)
  - [verify_sprint22_redteam_routeB_sign_unclamp_and_routeA_flat_wall](experiments/verify_sprint22_redteam_routeB_sign_unclamp_and_routeA_flat_wall.py)
  - [verify_sprint23_true_adversary_routeB_general_graphs](experiments/verify_sprint23_true_adversary_routeB_general_graphs.py)
  - [verify_sprint24_diode_domino_kills_semismooth_newton](experiments/verify_sprint24_diode_domino_kills_semismooth_newton.py)
- [R28 · atomic1_asymboxquad_equivalence_and_symmetric_oracle_walls](../../28_atomic1_asymboxquad_equivalence_and_symmetric_oracle_walls.md)
  - [verify_sprint25_diode_network_global_solvers](experiments/verify_sprint25_diode_network_global_solvers.py)
  - [verify_sprint26_true_box_asym_and_all_on_redteam](experiments/verify_sprint26_true_box_asym_and_all_on_redteam.py)
  - [verify_sprint27_atomic1_threeway_separation_and_equivalence](experiments/verify_sprint27_atomic1_threeway_separation_and_equivalence.py)
- [R29 · atomic2_dynamic_tree_localmin_voronoi_and_subpoly_wall](../../29_atomic2_dynamic_tree_localmin_voronoi_and_subpoly_wall.md)
  - [verify_sprint28_atomic2_local_swaps_and_dynamic_ldd](experiments/verify_sprint28_atomic2_local_swaps_and_dynamic_ldd.py)
  - [verify_sprint29_atomic2_mpx_toggle_wall_and_weighted_1swap](experiments/verify_sprint29_atomic2_mpx_toggle_wall_and_weighted_1swap.py)
  - [verify_sprint30_star_shift_local_min](experiments/verify_sprint30_star_shift_local_min.py)
- [R30 · track1_decremental_wall_and_track2_exact_sp_mincost_flow](../../30_track1_decremental_wall_and_track2_exact_sp_mincost_flow.md)
  - [verify_sprint31_track1_decremental_only_ipm](experiments/verify_sprint31_track1_decremental_only_ipm.py)
  - [verify_sprint32_track2_exact_sp_asymboxquad_mincostflow](experiments/verify_sprint32_track2_exact_sp_asymboxquad_mincostflow.py)
- [R31 · bounded_treewidth_tropical_l1_ipm](../../31_bounded_treewidth_tropical_l1_ipm.md)
  - [verify_sprint33_bounded_treewidth_tropical_l1_ipm](experiments/verify_sprint33_bounded_treewidth_tropical_l1_ipm.py)
- [R32 · single_scale_spt_treewidth_tau4_and_planar_barrier](../../32_single_scale_spt_treewidth_tau4_and_planar_barrier.md)
  - [verify_sprint34_single_scale_spt_treewidth_ipm](experiments/verify_sprint34_single_scale_spt_treewidth_ipm.py)
- [R33 · weapons_ABC_directed_precond_bourgain_and_blocking_flow_walls](../../33_weapons_ABC_directed_precond_bourgain_and_blocking_flow_walls.md)
  - [verify_sprint35_weapons_ABC_stress_tests](experiments/verify_sprint35_weapons_ABC_stress_tests.py)
- [R34 · omv_monotonicity_impossibility_and_two_tier_tau3_logn_treewidth](../../34_omv_monotonicity_impossibility_and_two_tier_tau3_logn_treewidth.md)
  - [verify_sprint36_omv_and_monotonicity_walls](experiments/verify_sprint36_omv_and_monotonicity_walls.py)
  - [verify_sprint37_two_tier_tau3_logn_treewidth_ipm](experiments/verify_sprint37_two_tier_tau3_logn_treewidth_ipm.py)
- [R35 · tight_alpha_log2_rank1_tropical_and_apsp_tightness](../../35_tight_alpha_log2_rank1_tropical_and_apsp_tightness.md)
  - [verify_sprint38_tight_alpha_and_rank1_tropical](experiments/verify_sprint38_tight_alpha_and_rank1_tropical.py)
- [R36 · johnson_pruning_and_end_to_end_executable_lean4_verification](../../36_johnson_pruning_and_end_to_end_executable_lean4_verification.md)
  - [verify_sprint39_johnson_sparse_bag_update](experiments/verify_sprint39_johnson_sparse_bag_update.py)
- [R37 · final_boss_subcritical_beta_and_dumbbell_expander](../../37_final_boss_subcritical_beta_and_dumbbell_expander.md)
  - [verify_sprint40_final_boss_beta1_expander_1swap](experiments/verify_sprint40_final_boss_beta1_expander_1swap.py)
  - [verify_sprint41_minimax_adversary_vs_expander_1swap](experiments/verify_sprint41_minimax_adversary_vs_expander_1swap.py)
  - [verify_sprint42_final_boss_beta_threshold_and_dumbbell_expander](experiments/verify_sprint42_final_boss_beta_threshold_and_dumbbell_expander.py)
- [R38 · spgraft_acyclicity_and_double_broom_kswap_wall](../../38_spgraft_acyclicity_and_double_broom_kswap_wall.md)
  - [verify_sprint43_sp_root_grafting_vs_adversary](experiments/verify_sprint43_sp_root_grafting_vs_adversary.py)
  - [verify_sprint44_spgraft_windowed_adversary](experiments/verify_sprint44_spgraft_windowed_adversary.py)
  - [verify_sprint45_double_broom_kswap_wall](experiments/verify_sprint45_double_broom_kswap_wall.py)
- [R39 · multitree_ensemble_adaptive_destruction_and_dp_wall](../../39_multitree_ensemble_adaptive_destruction_and_dp_wall.md)
  - [verify_sprint46_multitree_ensemble_adaptive_destruction](experiments/verify_sprint46_multitree_ensemble_adaptive_destruction.py)
- [R40 · route1_mwu_decremental_dag_sssp_and_push_relabel](../../40_route1_mwu_decremental_dag_sssp_and_push_relabel.md)
  - [verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel](experiments/verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py)

### 其余脚本

- [verify_active_set_reversal](experiments/verify_active_set_reversal.py)
- [verify_constructions_and_barriers](experiments/verify_constructions_and_barriers.py)
- [verify_expander_matching](experiments/verify_expander_matching.py)
- [verify_sprint10_true_hybrid_killer_vs_boxquad](experiments/verify_sprint10_true_hybrid_killer_vs_boxquad.py)
- [verify_sprint10b_4way_separation](experiments/verify_sprint10b_4way_separation.py)
- [verify_sprint1_weighted_epoch_unbounded](experiments/verify_sprint1_weighted_epoch_unbounded.py)
- [verify_sprint2_redteam_weighted_epoch_and_swaps](experiments/verify_sprint2_redteam_weighted_epoch_and_swaps.py)
- [verify_sprint30_1swap_localmin_and_atomic2_synthesis](experiments/verify_sprint30_1swap_localmin_and_atomic2_synthesis.py)
- [verify_sprint3_batch_linf_ipm](experiments/verify_sprint3_batch_linf_ipm.py)
- [verify_sprint4_adversarial_batch_ipm](experiments/verify_sprint4_adversarial_batch_ipm.py)
- [verify_sprint5_phase1_directed_maxflow](experiments/verify_sprint5_phase1_directed_maxflow.py)
- [verify_sprint6_hardest_adversaries](experiments/verify_sprint6_hardest_adversaries.py)
- [verify_sprint8_hybrid_sherman_laplacian](experiments/verify_sprint8_hybrid_sherman_laplacian.py)
- [verify_sprint9_adversarial_hybrid_vs_boxquad](experiments/verify_sprint9_adversarial_hybrid_vs_boxquad.py)
- [verify_stage2B_full_dynamic_ipm_engine](experiments/verify_stage2B_full_dynamic_ipm_engine.py)
- [verify_stage2B_snake_shattered_by_bridge_promotion](experiments/verify_stage2B_snake_shattered_by_bridge_promotion.py)
