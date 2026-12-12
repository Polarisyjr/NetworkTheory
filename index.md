# 现行证明索引

[路线图](README.md) · [子定理](lemmas.md) · [受限反例](barriers.md) · [公理记录](evidence/axioms.tsv)

M 编号沿用来源。每一项只覆盖链接中的声明，图构造、轨迹可达性和时间界需要各自的证明。

## [M01](proofs/M01_Witness.lean)　势垒单边不等式、见证比率与给定余项时的下降。需另证势垒预算。

- theorem [edge_barrier_inequality](proofs/M01_Witness.lean#L11)
- theorem [l1_ipm_witness_ratio](proofs/M01_Witness.lean#L39)
- theorem [linear_plus_quadratic_step_bound](proofs/M01_Witness.lean#L83)

## [M02](proofs/M02_Routing.lean)　线性右逆与环流分解。不同路由拼接时的残差可能非零。

- lemma [expand_stdEdge](proofs/M02_Routing.lean#L19)
- theorem [fundamental_circulation_conservation](proofs/M02_Routing.lean#L29)
- lemma [sum_fundCirc_eq](proofs/M02_Routing.lean#L37)
- theorem [exact_linear_circulation_decomp](proofs/M02_Routing.lean#L57)
- theorem [exact_gradient_linearity](proofs/M02_Routing.lean#L70)
- theorem [mediant_min_ratio_existence](proofs/M02_Routing.lean#L96)
- theorem [split_routing_residual](proofs/M02_Routing.lean#L176)

## [M07](proofs/M07_Subtree.lean)　祖先集合双计数与同根路径散度。没有自适应维护时间界。

- theorem [tree_subtree_volume_sum](proofs/M07_Subtree.lean#L10)
- theorem [overlay_lifted_routing_conservation](proofs/M07_Subtree.lean#L47)

## [M10](proofs/M10_Proxy.lean)　支撑与负载乘积、逐边代理选边和几何求和。

- lemma [sink_pigeonhole](proofs/M10_Proxy.lean#L10)
- theorem [support_load_product](proofs/M10_Proxy.lean#L27)
- theorem [proxy_ratio_from_pointwise_bound](proofs/M10_Proxy.lean#L49)
- theorem [scale_geometric_sum_no_blowup](proofs/M10_Proxy.lean#L111)

## [M14](proofs/M14_Moments.lean)　有限分布的命中质量与二阶矩。实际过程必须满足矩条件。

- theorem [unit_width_witness_norm](proofs/M14_Moments.lean#L11)
- theorem [scale_free_l2_sampling_mass](proofs/M14_Moments.lean#L56)
- theorem [l2_weighted_markov_calm_edges](proofs/M14_Moments.lean#L111)
- theorem [union_bound_good_and_calm_half_mass](proofs/M14_Moments.lean#L134)
- theorem [hit_mass_from_moments](proofs/M14_Moments.lean#L147)
- theorem [martingale_orthogonality_second_moment](proofs/M14_Moments.lean#L217)

## [M15](proofs/M15_Snapshot.lean)　平方分布漂移、集合质量、截断步的费用变化。

- lemma [abs_sum_mul_le_sqrt_mul_sqrt](proofs/M15_Snapshot.lean#L11)
- lemma [l2_triangle_ineq](proofs/M15_Snapshot.lean#L32)
- theorem [l2_prob_tv_drift_bound](proofs/M15_Snapshot.lean#L60)
- theorem [snapshot_mass_preservation](proofs/M15_Snapshot.lean#L174)
- theorem [holder_l2_sq_le_linf_mul_l1](proofs/M15_Snapshot.lean#L208)
- theorem [clamped_ipm_step_relative_gap_bound](proofs/M15_Snapshot.lean#L219)

## [M16](proofs/M16_NormalizedBarrier.lean)　归一化障碍梯度界与单位宽导数估计。

- theorem [weighted_barrier_grad_bounded](proofs/M16_NormalizedBarrier.lean#L11)
- lemma [barrier_deriv_ordered](proofs/M16_NormalizedBarrier.lean#L25)
- theorem [weighted_barrier_derivative_freezes](proofs/M16_NormalizedBarrier.lean#L66)

## [M18](proofs/M18_SignalSplit.lean)　给定两部分信号和长度后选择高比率部分。

- theorem [ratio_from_two_signals](proofs/M18_SignalSplit.lean#L9)

## [M19](proofs/M19_Multiscale.lean)　多尺度展开递推、提升比率与见证加权负载。

- theorem [lifted_circulation_exact_ratio](proofs/M19_Multiscale.lean#L9)
- theorem [multiscale_unfolded_diameter_bound](proofs/M19_Multiscale.lean#L19)
- theorem [multiscale_union_tree_witness_load](proofs/M19_Multiscale.lean#L52)

## [M23](proofs/M23_CutPairing.lean)　净流为零时的常势配对。

- theorem [two_edge_cut_zero_potential_pairing](proofs/M23_CutPairing.lean#L9)
- theorem [constant_potential_pairing](proofs/M23_CutPairing.lean#L16)

## [M24](proofs/M24_FrozenSignal.lean)　冻结信号、抽样命中率与平方倒数的相对误差。

- lemma [abs_inner_le_l2_mul_l2](proofs/M24_FrozenSignal.lean#L11)
- theorem [frozen_circulation_signal_preservation](proofs/M24_FrozenSignal.lean#L38)
- theorem [case1_case2_cost_ratio_dichotomy](proofs/M24_FrozenSignal.lean#L106)
- theorem [reverse_markov_bounded_ratio_hit_prob](proofs/M24_FrozenSignal.lean#L149)
- theorem [scale_free_relative_taylor_error_inv_sq](proofs/M24_FrozenSignal.lean#L192)
- theorem [cycle_relative_taylor_error_hop_independent](proofs/M24_FrozenSignal.lean#L235)

## [M25](proofs/M25_Correction.lean)　伴随范数、行归一化与给定修正后的箱和目标界。守恒另证。

- theorem [l1_bound_from_adjoint_estimate](proofs/M25_Correction.lean#L9)
- theorem [laminar_cut_matrix_unit_row_sum](proofs/M25_Correction.lean#L24)
- theorem [box_and_score_after_correction](proofs/M25_Correction.lean#L42)

## [M26](proofs/M26_Truncation.lean)　给定分解的截断与阈值二次估计。

- theorem [capped_mass_and_signal](proofs/M26_Truncation.lean#L9)
- theorem [threshold_quadratic_estimate](proofs/M26_Truncation.lean#L51)

## [M29](proofs/M29_Quadratic.lean)　射线步幅和逐点截断二次最优解。

- theorem [bounded_ray_quadratic_gain](proofs/M29_Quadratic.lean#L9)
- theorem [clamped_quadratic_maximizer](proofs/M29_Quadratic.lean#L38)

## [M30](proofs/M30_Ray.lean)　沿射线最优时的能量界、扰动后的二次得分。

- theorem [energy_from_ray_optimality](proofs/M30_Ray.lean#L9)
- theorem [quadratic_score_after_correction](proofs/M30_Ray.lean#L76)

## [M31](proofs/M31_Norms.lean)　范数下界、球包含和软阈值恒等式。

- theorem [ye_primal_dual_norm_floor_three_quarters](proofs/M31_Norms.lean#L28)
- theorem [boxquad_contains_l2_ball_dominance](proofs/M31_Norms.lean#L141)
- theorem [hodge_soft_threshold_exact_properties](proofs/M31_Norms.lean#L153)

## [M33](proofs/M33_Escape.lean)　驻点不等式、乘法增长帽与给定不交区间的步数。区间存在性待证。

- theorem [slack_bound_if_stationary](proofs/M33_Escape.lean#L7)
- theorem [trust_region_multiplicative_escape_cap](proofs/M33_Escape.lean#L52)
- theorem [count_given_disjoint_escape_intervals](proofs/M33_Escape.lean#L114)

## [M34](proofs/M34_OneSided.lean)　四分之一步的松弛界与对数不等式、蛇形伸展算术。

- theorem [log_bounds_and_quarter_step](proofs/M34_OneSided.lean#L7)
- theorem [snake_average_arithmetic](proofs/M34_OneSided.lean#L47)

## [M36](proofs/M36_Exchange.lean)　StarShift 交换增量与两项递归代价的代数比较。

- theorem [star_shift_delta_and_ratio_arithmetic](proofs/M36_Exchange.lean#L8)
- theorem [max_of_two_recursion_costs](proofs/M36_Exchange.lean#L53)

## [M37](proofs/M37_SeriesParallel.lean)　冻结长度的逃逸时间、串并联支撑线、二叉树按小侧收费。

- theorem [fixed_length_escape_time](proofs/M37_SeriesParallel.lean#L7)
- theorem [supporting_lines_for_series_and_parallel](proofs/M37_SeriesParallel.lean#L58)
- lemma [SPTree.one_le_size](proofs/M37_SeriesParallel.lean#L100)
- theorem [sp_small_to_large_merge_work_n_log_n](proofs/M37_SeriesParallel.lean#L107)

## [M39](proofs/M39_Threshold.lean)　给定正长度环的比率与阈值符号。找环另证。

- theorem [threshold_for_given_cycle](proofs/M39_Threshold.lean#L6)

## [M40](proofs/M40_Symmetry.lean)　偶函数限制和严格拓扑序下的可达性。

- lemma [transGen_topo_lt](proofs/M40_Symmetry.lean#L8)
- theorem [even_function_obstruction_and_dag](proofs/M40_Symmetry.lean#L15)

## [M41](proofs/M41_LayeredGraph.lean)　四层图可达性、给定长度的比率差、斜对称偏移与匹配。

- lemma [fwdEdge_rank_lt](proofs/M41_LayeredGraph.lean#L27)
- lemma [fwdEdge_transGen_rank_lt](proofs/M41_LayeredGraph.lean#L31)
- theorem [layered_reachability_iff](proofs/M41_LayeredGraph.lean#L38)
- theorem [ratio_gap_if_length_at_least_six](proofs/M41_LayeredGraph.lean#L86)
- theorem [skew_shift_minimum](proofs/M41_LayeredGraph.lean#L100)
- theorem [two_steps_in_matching](proofs/M41_LayeredGraph.lean#L112)

## [M43](proofs/M43_Tropical.lean)　秩一更新保持对角线与三角不等式，双弧方向反单调。

- theorem [rank_one_preserves_diagonal_and_triangle](proofs/M43_Tropical.lean#L6)
- theorem [l1_ipm_dual_arc_opposite_monotonicity](proofs/M43_Tropical.lean#L37)

## [M44](proofs/M44_RecursiveFlow.lean)　串并联递归分配可行性与 Floyd–Warshall 的 Johnson 势不变量。

- lemma [sp_maxFlowCap_nonneg](proofs/M44_RecursiveFlow.lean#L41)
- theorem [recursive_route_feasible](proofs/M44_RecursiveFlow.lean#L49)
- lemma [tropicalRelax_preserves_johnson](proofs/M44_RecursiveFlow.lean#L93)
- lemma [execFloydWarshallList_preserves_johnson](proofs/M44_RecursiveFlow.lean#L106)
- theorem [exec_floyd_warshall_johnson_soundness](proofs/M44_RecursiveFlow.lean#L115)
- lemma [execFloydWarshallList_le_init](proofs/M44_RecursiveFlow.lean#L135)
- theorem [exec_floyd_warshall_monotone_and_rank1_sound](proofs/M44_RecursiveFlow.lean#L147)

## [M45](proofs/M45_Recursion.lean)　同时控制两项递归代价的必要条件，剪枝工作量上界。

- theorem [subcritical_beta_threshold_for_polylog](proofs/M45_Recursion.lean#L6)
- theorem [pruning_upper_bound](proofs/M45_Recursion.lean#L33)

## [M46](proofs/M46_Grafting.lean)　降深改挂时的可达性与两侧未触及尾的鸽巢引理。

- lemma [parent_transGen_depth_lt](proofs/M46_Grafting.lean#L9)
- theorem [no_ancestor_path_under_depth_guard](proofs/M46_Grafting.lean#L16)
- theorem [double_broom_pigeonhole_untouched_tails](proofs/M46_Grafting.lean#L31)

## [M49](proofs/M49_Deficit.lean)　辅助弧误差、截断、散度界、奇数舍入、失衡收缩和反向割。图算法为纸笔证明。

- theorem [connector_sum](proofs/M49_Deficit.lean#L7)
- theorem [clip_loss](proofs/M49_Deficit.lean#L16)
- theorem [arc_lipschitz](proofs/M49_Deficit.lean#L32)
- theorem [odd_abs](proofs/M49_Deficit.lean#L50)
- theorem [choose_orientation](proofs/M49_Deficit.lean#L60)
- theorem [deficit_step](proofs/M49_Deficit.lean#L70)
- theorem [opposite_cut](proofs/M49_Deficit.lean#L85)

## [M50](proofs/M50_Segments.lean)　大容量路径段的计量递推、距离上界及反向弧严格松弛。阻断算法为纸笔证明。

- theorem [volume_update](proofs/M50_Segments.lean#L6)
- theorem [distance_bound](proofs/M50_Segments.lean#L13)
- theorem [reverse_slack](proofs/M50_Segments.lean#L21)

## [M51](proofs/M51_Reference.lean)　免费容量与付费副本的逐弧不等式、累计付费量、分离不等式及逆弧松弛。

- theorem [signed_arc](proofs/M51_Reference.lean#L10)
- theorem [paid_history](proofs/M51_Reference.lean#L35)
- theorem [separate](proofs/M51_Reference.lean#L41)
- theorem [reverse_strict](proofs/M51_Reference.lean#L51)
- theorem [restored_strict](proofs/M51_Reference.lean#L54)

## [M52](proofs/M52_Interpolation.lean)　线段预测的分离余量、二分保留方向与短区间矛盾。

- theorem [separator_margin](proofs/M52_Interpolation.lean#L7)
- theorem [retain_side](proofs/M52_Interpolation.lean#L13)
- theorem [narrow_interval](proofs/M52_Interpolation.lean#L21)

## [M53](proofs/M53_Layers.lean)　按层逐弧界、低费用层计数和同奇偶层的顶点不交性。

- theorem [layer_arc](proofs/M53_Layers.lean#L15)
- theorem [sum_layer](proofs/M53_Layers.lean#L29)
- theorem [unique_fee](proofs/M53_Layers.lean#L40)
- theorem [many_layers](proofs/M53_Layers.lean#L52)
- theorem [parity_disjoint](proofs/M53_Layers.lean#L76)

## [M54](proofs/M54_Robust.lean)　舍入余量、正则杠杆值控制、鲁棒求和及给定行列式更新的下降。

- theorem [rounded_margin](proofs/M54_Robust.lean#L5)
- theorem [ridge_max_bound](proofs/M54_Robust.lean#L12)
- theorem [robust_sum](proofs/M54_Robust.lean#L21)
- theorem [ridge_determinant_drop](proofs/M54_Robust.lean#L40)

## [M55](proofs/M55_Reuse.lean)　完整残差的净额消去、凸组合、误差缩放及每尺度增广次数。

- theorem [residual_net](proofs/M55_Reuse.lean#L6)
- theorem [scaled_error](proofs/M55_Reuse.lean#L14)
- theorem [residual_template_mix](proofs/M55_Reuse.lean#L23)
- theorem [phase_cap](proofs/M55_Reuse.lean#L30)

## [M56](proofs/M56_Projection.lean)　盒投影的法向与能量、定点舍入和单行进展。

- theorem [clip_normal](proofs/M56_Projection.lean#L7)
- theorem [coordinate_energy](proofs/M56_Projection.lean#L20)
- theorem [sum_energy](proofs/M56_Projection.lean#L27)
- theorem [half_motion](proofs/M56_Projection.lean#L37)
- theorem [progress_from_row](proofs/M56_Projection.lean#L44)

## [M57](proofs/M57_Distance.lean)　双向距离比值及光滑方向的保证余量。

- theorem [ratio_step](proofs/M57_Distance.lean#L6)
- theorem [smooth_margin](proofs/M57_Distance.lean#L17)

## [M58](proofs/M58_Extension.lean)　饱和边的补全、总预算、累计移动给出小容量割的代数条件。

- theorem [inactive_forward](proofs/M58_Extension.lean#L5)
- theorem [inactive_reverse](proofs/M58_Extension.lean#L9)
- theorem [extend_budget](proofs/M58_Extension.lean#L13)
- theorem [excess_implies_cut](proofs/M58_Extension.lean#L17)

## [M59](proofs/M59_Prefix.lean)　前缀暴露的轮数账与后缀标签恒定条件。

- theorem [delayed_bound](proofs/M59_Prefix.lean#L5)
- theorem [flat_suffix](proofs/M59_Prefix.lean#L12)

## [M60](proofs/M60_Serial.lean)　串联段的剩余量次序、发送门槛与每轮一段时的计数。

- theorem [hidden_after_first](proofs/M60_Serial.lean#L5)
- theorem [stages_required](proofs/M60_Serial.lean#L8)
- theorem [unsent](proofs/M60_Serial.lean#L18)

## [M61](proofs/M61_Stars.lean)　双端费用、过松弛步长、盒截断进展与串联门的流量下界。

- theorem [adjacent_charge](proofs/M61_Stars.lean#L5)
- theorem [relaxed_step](proofs/M61_Stars.lean#L9)
- theorem [box_decrease](proofs/M61_Stars.lean#L13)
- theorem [blocked_gate](proofs/M61_Stars.lean#L19)

## [M62](proofs/M62_Averaging.lean)　滞后一轮的误差累加和缩放后的双侧越界量。

- theorem [old_error](proofs/M62_Averaging.lean#L5)
- theorem [upper_slack](proofs/M62_Averaging.lean#L10)
- theorem [lower_slack](proofs/M62_Averaging.lean#L16)

## [M63](proofs/M63_Hidden.lean)　倒数势构造中的修正容量和硬截断后的割值。

- theorem [signed_repair](proofs/M63_Hidden.lean#L5)
- theorem [lost_cut](proofs/M63_Hidden.lean#L11)

## [M64](proofs/M64_Sweep.lean)　单坐标光滑界、近似残差的有效步长与更新总量。

- theorem [boxed_smooth](proofs/M64_Sweep.lean#L5)
- theorem [sufficient_progress](proofs/M64_Sweep.lean#L12)
- theorem [work_charge](proofs/M64_Sweep.lean#L17)
- theorem [iteration_charge](proofs/M64_Sweep.lean#L21)

## [M65](proofs/M65_Recovery.lean)　对称修复的尺度、累计宽度与 M49 的最后误差预算。

- theorem [scaled_repair](proofs/M65_Recovery.lean#L5)
- theorem [envelope](proofs/M65_Recovery.lean#L10)
- theorem [weak_budget](proofs/M65_Recovery.lean#L14)

## [M66](proofs/M66_Reciprocal.lean)　倒数势的容量、质量和跨度上界，局部相对误差与对偶进展。

- theorem [level_budget](proofs/M66_Reciprocal.lean#L5)
- theorem [spread](proofs/M66_Reciprocal.lean#L14)
- theorem [stable](proofs/M66_Reciprocal.lean#L19)
- theorem [advance](proofs/M66_Reciprocal.lean#L35)

## [M67](proofs/M67_Static.lean)　相邻阶段的割宽度、总宽度和对称修正后的容量余量。

- theorem [aggregate_width](proofs/M67_Static.lean#L5)
- theorem [relative_to_old](proofs/M67_Static.lean#L8)
- theorem [correction](proofs/M67_Static.lean#L11)

## [M68](proofs/M68_Contraction.lean)　减半目标的对偶费用、真实上界、残差转移、截断倒数的步幅。

- theorem [upper_charge](proofs/M68_Contraction.lean#L5)
- theorem [real_cap](proofs/M68_Contraction.lean#L8)
- theorem [one_round_residual](proofs/M68_Contraction.lean#L13)
- theorem [shift_progress](proofs/M68_Contraction.lean#L19)

## [M69](proofs/M69_Price.lean)　倒数截断、价格望远镜求和、锚流和弱目标的标量预算。

- theorem [inverse_ceiling](proofs/M69_Price.lean#L5)
- theorem [telescope](proofs/M69_Price.lean#L12)
- theorem [price_bound](proofs/M69_Price.lean#L19)
- theorem [weak_flow](proofs/M69_Price.lean#L23)

## [M70](proofs/M70_Transport.lean)　二次对偶的比较点、历史剩余量、累计损失和弱流门槛。

- theorem [point_comparison](proofs/M70_Transport.lean#L5)
- theorem [carried_point](proofs/M70_Transport.lean#L21)
- theorem [previous_residual](proofs/M70_Transport.lean#L26)
- theorem [loss_budget](proofs/M70_Transport.lean#L31)
- theorem [terminal_fraction](proofs/M70_Transport.lean#L35)

## [M71](proofs/M71_Tail.lean)　首个损失超限阶段、相互作用下界及原边下端超额的必要量。

- theorem [first_crossing](proofs/M71_Tail.lean#L5)
- theorem [interaction_floor](proofs/M71_Tail.lean#L9)
- theorem [excess_required](proofs/M71_Tail.lean#L13)

## [M72](proofs/M72_Cut.lean)　首次超损的割平均余量、反向质量、阶段范围、整段负势差与例外容量。

- theorem [coarea_margin](proofs/M72_Cut.lean#L5)
- theorem [reverse_mass](proofs/M72_Cut.lean#L12)
- theorem [lost_prefix](proofs/M72_Cut.lean#L19)
- theorem [persistent_edge](proofs/M72_Cut.lean#L27)
- theorem [exceptional_mass](proofs/M72_Cut.lean#L40)

## [M73](proofs/M73_Masked.lean)　三点反例中的单步屏障、势差区间、关键弧增长与回流量上界。

- theorem [no_overshoot](proofs/M73_Masked.lean#L5)
- theorem [prefix_drop](proofs/M73_Masked.lean#L13)
- theorem [rectangle](proofs/M73_Masked.lean#L18)
- theorem [transition](proofs/M73_Masked.lean#L25)
- theorem [final_decay](proofs/M73_Masked.lean#L35)
- theorem [no_late_success](proofs/M73_Masked.lean#L40)

## [M74](proofs/M74_Kernel.lean)　局部图的割宽、修正容量、缓存移交和单轮路由。

- theorem [lift_demand](proofs/M74_Kernel.lean#L5)
- theorem [crossing_bound](proofs/M74_Kernel.lean#L12)
- theorem [remove_cache](proofs/M74_Kernel.lean#L16)
- theorem [correction_budget](proofs/M74_Kernel.lean#L20)

## [M75](proofs/M75_Local.lean)　局部联合更新的斜率和进展、末次修复宽度与越界。

- theorem [slope](proofs/M75_Local.lean#L5)
- theorem [gain](proofs/M75_Local.lean#L8)
- theorem [aggregate](proofs/M75_Local.lean#L17)
- theorem [repair](proofs/M75_Local.lean#L22)

## [M76](proofs/M76_Quotient.lean)　非热行的剩余误差、商图修正的总宽度界。

- theorem [cold_residual](proofs/M76_Quotient.lean#L5)
- theorem [checked_width](proofs/M76_Quotient.lean#L14)

## [M77](proofs/M77_Boxes.lean)　二元标签差、有效步计费和连续区间数量。

- theorem [lift_difference](proofs/M77_Boxes.lean#L5)
- theorem [active_width](proofs/M77_Boxes.lean#L11)
- theorem [count_runs](proofs/M77_Boxes.lean#L16)

## [M78](proofs/M78_Reuse.lean)　商图质量换算、二级时钟的通知界和对数计费。

- theorem [scale_stability](proofs/M78_Reuse.lean#L5)
- theorem [no_miss](proofs/M78_Reuse.lean#L11)
- theorem [residual_gap](proofs/M78_Reuse.lean#L17)
- theorem [amortized_wakeup](proofs/M78_Reuse.lean#L23)

## [M79](proofs/M79_Influence.lean)　省略行的残差和影响上界、分行最大值求和。

- theorem [omitted_row](proofs/M79_Influence.lean#L5)
- theorem [sum_max](proofs/M79_Influence.lean#L14)

## [M80](proofs/M80_Groups.lean)　共用宽度、分量之间的修正影响和搜索规模。

- theorem [coupling_budget](proofs/M80_Groups.lean#L5)
- theorem [interference](proofs/M80_Groups.lean#L9)
- theorem [common_count](proofs/M80_Groups.lean#L15)

## [M81](proofs/M81_Crossing.lean)　两段内弧下降、端部单点余量、中点旧宽度与当前残差。

- theorem [gate_drop](proofs/M81_Crossing.lean#L5)
- theorem [endpoint](proofs/M81_Crossing.lean#L10)
- theorem [hot_and_seed](proofs/M81_Crossing.lean#L21)

## [M82](proofs/M82_Pairs.lean)　二点违规、单点通过、控制点位移和反复扫描的费用。

- theorem [coupled_violation](proofs/M82_Pairs.lean#L5)
- theorem [single_pass](proofs/M82_Pairs.lean#L10)
- theorem [control](proofs/M82_Pairs.lean#L15)
- theorem [repeated_cost](proofs/M82_Pairs.lean#L20)

## [M83](proofs/M83_Forest.lean)　固定森林上双侧余量、单次缓存变化和修正流的尺度。

- theorem [slacks](proofs/M83_Forest.lean#L5)
- theorem [update](proofs/M83_Forest.lean#L10)
- theorem [scaled_repair](proofs/M83_Forest.lean#L15)

## [M84](proofs/M84_Deferred.lean)　按实际跨割质量下传的可加性、未传变化总量与触发工作上界。

- theorem [split_weight](proofs/M84_Deferred.lean#L5)
- theorem [pending_bound](proofs/M84_Deferred.lean#L8)
- theorem [work_bound](proofs/M84_Deferred.lean#L18)

## [M85](proofs/M85_Frontier.lean)　割得分可加性、补集界与修正余量。

- theorem [join_score](proofs/M85_Frontier.lean#L5)
- theorem [complement_bound](proofs/M85_Frontier.lean#L8)
- theorem [terminal_repair](proofs/M85_Frontier.lean#L14)

## [M86](proofs/M86_Prefix.lean)　最短前缀长度在单值增大后的变化、路径求和上界。

- theorem [prefix_size](proofs/M86_Prefix.lean#L5)
- theorem [path_charge](proofs/M86_Prefix.lean#L15)

## [M87](proofs/M87_Proxy.lean)　省略边负载、跨阶段修正和多份暂存上界。

- theorem [remaining_row](proofs/M87_Proxy.lean#L5)
- theorem [correction](proofs/M87_Proxy.lean#L8)
- theorem [pending_copies](proofs/M87_Proxy.lean#L16)

## [M88](proofs/M88_Dense.lean)　零势稠密反例的间隔、波动范围、中层总量和显式支撑下界。

- theorem [early_gap](proofs/M88_Dense.lean#L5)
- theorem [row_range](proofs/M88_Dense.lean#L9)
- theorem [three_layers](proofs/M88_Dense.lean#L19)
- theorem [forced_support](proofs/M88_Dense.lean#L24)

## [M89](proofs/M89_Absorb.lean)　吸收标签的割界、分层入出差和单点更新。

- theorem [cut_bound](proofs/M89_Absorb.lean#L5)
- theorem [layer](proofs/M89_Absorb.lean#L11)
- theorem [label_floor](proofs/M89_Absorb.lean#L21)

## [M90](proofs/M90_Promotion.lean)　终端留出的容量、剩余误差与阶段末修正预算。

- theorem [terminal_margin](proofs/M90_Promotion.lean#L5)
- theorem [remainder](proofs/M90_Promotion.lean#L9)
- theorem [final_bound](proofs/M90_Promotion.lean#L15)

## [M91](proofs/M91_Batches.lean)　分批边界、跨批割宽总和与统一修正换算。

- theorem [boundary](proofs/M91_Batches.lean#L5)
- theorem [assemble](proofs/M91_Batches.lean#L11)
- theorem [budget](proofs/M91_Batches.lean#L18)

## [M92](proofs/M92_Reserve.lean)　容量损失由旧树补足、按需求验算和边界余量。

- theorem [old_width](proofs/M92_Reserve.lean#L5)
- theorem [capacity](proofs/M92_Reserve.lean#L9)
- theorem [boundary](proofs/M92_Reserve.lean#L15)

## [M93](proofs/M93_Transfer.lean)　增长弧上的可用修正和叠加后逐弧上界。

- theorem [available](proofs/M93_Transfer.lean#L5)
- theorem [congestion](proofs/M93_Transfer.lean#L11)

## [M94](proofs/M94_Peel.lean)　永久安全的方向、单向饱和与同号绝对值。

- theorem [permanent](proofs/M94_Peel.lean#L5)
- theorem [saturate](proofs/M94_Peel.lean#L8)
- theorem [lost_orientation](proofs/M94_Peel.lean#L11)

## [M95](proofs/M95_Signed.lean)　跨分量的共同符号和修正合并。

- theorem [common_sign](proofs/M95_Signed.lean#L5)
- theorem [join](proofs/M95_Signed.lean#L10)

## [M96](proofs/M96_Stamped.lean)　历史修正的截断损失、双倍行余量和末次宽度。

- theorem [clipping](proofs/M96_Stamped.lean#L5)
- theorem [loss](proofs/M96_Stamped.lean#L20)
- theorem [reuse](proofs/M96_Stamped.lean#L26)
- theorem [final_budget](proofs/M96_Stamped.lean#L29)

## [M97](proofs/M97_Ordered.lean)　商图的双侧质量、端点移入小块的次数与分层改动量递推。

- theorem [quotient](proofs/M97_Ordered.lean#L5)
- theorem [stay_smaller](proofs/M97_Ordered.lean#L18)
- theorem [charge](proofs/M97_Ordered.lean#L27)
- theorem [count](proofs/M97_Ordered.lean#L38)

## [M98](proofs/M98_Relay.lean)　非负时钟的删线补偿、区间误差、工作量和刷新门槛。

- theorem [retiring](proofs/M98_Relay.lean#L5)
- theorem [window](proofs/M98_Relay.lean#L10)
- theorem [work](proofs/M98_Relay.lean#L15)
- theorem [trigger](proofs/M98_Relay.lean#L25)

## [M99](proofs/M99_Butterfly.lean)　配对平均的势差、端点差、逐层质量、割宽和剪枝的局部计费。

- theorem [pair](proofs/M99_Butterfly.lean#L5)
- theorem [endpoints](proofs/M99_Butterfly.lean#L13)
- theorem [one_layer](proofs/M99_Butterfly.lean#L19)
- theorem [cut](proofs/M99_Butterfly.lean#L22)
- theorem [residual](proofs/M99_Butterfly.lean#L28)
- theorem [prune](proofs/M99_Butterfly.lean#L35)
- theorem [jump](proofs/M99_Butterfly.lean#L38)

## [M100](proofs/M100_Escalation.lean)　随机升级的条件权重、一次存活期的收费、前缀期望递推与越界概率。

- theorem [reach](proofs/M100_Escalation.lean#L5)
- theorem [charge](proofs/M100_Escalation.lean#L8)
- theorem [sum_bound](proofs/M100_Escalation.lean#L18)
- theorem [exit_bound](proofs/M100_Escalation.lean#L32)

## [M101](proofs/M101_Tight.lean)　扰动余量、费用隔离的单边比较、字典序与共移取整。

- theorem [restore](proofs/M101_Tight.lean#L5)
- theorem [balance](proofs/M101_Tight.lean#L11)
- theorem [isolate](proofs/M101_Tight.lean#L17)
- theorem [lex](proofs/M101_Tight.lean#L20)
- theorem [round](proofs/M101_Tight.lean#L26)

## [M102](proofs/M102_Shift.lean)　远阶段见证、近阶段误差、一次有效步增益和最后缩放。

- theorem [witness](proofs/M102_Shift.lean#L5)
- theorem [early](proofs/M102_Shift.lean#L8)
- theorem [progress](proofs/M102_Shift.lean#L12)
- theorem [rescale](proofs/M102_Shift.lean#L35)

## [M103](proofs/M103_Rooted.lean)　两割上界、根投影的三角不等式与嵌套段代表。

- theorem [two_sides](proofs/M103_Rooted.lean#L5)
- theorem [project](proofs/M103_Rooted.lean#L9)
- theorem [nested](proofs/M103_Rooted.lean#L15)

## [M104](proofs/M104_Chain.lean)　单链总变差递推、安装期望的标量放缩和失败含义。

- theorem [propagate](proofs/M104_Chain.lean#L5)
- theorem [sample](proofs/M104_Chain.lean#L19)
- theorem [fail](proofs/M104_Chain.lean#L25)

## [M105](proofs/M105_Scale.lean)　压缩残项、窗口计费中的比例约消和三级幂指数。

- theorem [residual](proofs/M105_Scale.lean#L5)
- theorem [edit](proofs/M105_Scale.lean#L13)
- theorem [exponent](proofs/M105_Scale.lean#L23)

## [M106](proofs/M106_Diffusion.lean)　扫描阈值、保留的平方和、平均下降和修剪余量。

- theorem [threshold](proofs/M106_Diffusion.lean#L5)
- theorem [sweep](proofs/M106_Diffusion.lean#L10)
- theorem [decrease](proofs/M106_Diffusion.lean#L14)
- theorem [trim](proofs/M106_Diffusion.lean#L22)

## [M107](proofs/M107_Balls.lean)　逐档幸存边、直径递推、例外计数及向上取整成本。

- theorem [survive](proofs/M107_Balls.lean#L5)
- theorem [diameter](proofs/M107_Balls.lean#L14)
- theorem [all_scales](proofs/M107_Balls.lean#L24)
- theorem [excess](proofs/M107_Balls.lean#L40)
- theorem [round_cost](proofs/M107_Balls.lean#L45)

## [M108](proofs/M108_Game.lean)　有限自适应博弈中的逐层升级、后缀重置与越过顶层的概率界。

- theorem [bounds](proofs/M108_Game.lean#L30)
- theorem [fee_nonneg](proofs/M108_Game.lean#L40)
- theorem [average](proofs/M108_Game.lean#L54)
- theorem [cascade_bound](proofs/M108_Game.lean#L81)
- theorem [replace](proofs/M108_Game.lean#L133)
- theorem [adaptive](proofs/M108_Game.lean#L163)
- theorem [escape](proofs/M108_Game.lean#L177)

## [M109](proofs/M109_Ledger.lean)　按层电路的欠量、换线补偿、任意区间保证与累计工作。

- theorem [forward](proofs/M109_Ledger.lean#L20)
- theorem [bounded](proofs/M109_Ledger.lean#L30)
- theorem [step](proofs/M109_Ledger.lean#L70)
- theorem [one_cost](proofs/M109_Ledger.lean#L94)
- theorem [interval](proofs/M109_Ledger.lean#L132)
- theorem [total](proofs/M109_Ledger.lean#L142)

## [M110](proofs/M110_Closure.lean)　有限割基的得分与总变差传递、多层递推及无候选失败条件。

- theorem [gain](proofs/M110_Closure.lean#L8)
- theorem [quotient](proofs/M110_Closure.lean#L32)
- theorem [advance](proofs/M110_Closure.lean#L62)
- theorem [no_move](proofs/M110_Closure.lean#L94)

## [M111](proofs/M111_ClockDepth.lean)　配对平均、端口均分、真实边出口与多层时钟的加性误差界。

- theorem [butterfly](proofs/M111_ClockDepth.lean#L6)
- theorem [spread](proofs/M111_ClockDepth.lean#L15)
- theorem [ports](proofs/M111_ClockDepth.lean#L24)
- theorem [chain](proofs/M111_ClockDepth.lean#L33)

## [M112](proofs/M112_Grid.lean)　整数时钟、重放舍入误差与扩散两种操作的下降量。

- theorem [even_send](proofs/M112_Grid.lean#L6)
- theorem [replay](proofs/M112_Grid.lean#L10)
- theorem [projection](proofs/M112_Grid.lean#L18)
- theorem [average](proofs/M112_Grid.lean#L24)
- theorem [sweep](proofs/M112_Grid.lean#L30)

## [M113](proofs/M113_Cones.lean)　分段增量、锥半径、逐点拼接、分层费用和乘权行界。

- theorem [sweep](proofs/M113_Cones.lean#L6)
- theorem [radii](proofs/M113_Cones.lean#L21)
- theorem [stitch](proofs/M113_Cones.lean#L30)
- theorem [recurse](proofs/M113_Cones.lean#L38)
- theorem [weighted](proofs/M113_Cones.lean#L48)

## [M114](proofs/M114_Windows.lean)　安装窗口的溢出收费、前缀规模增长与任意深度的总安装界。

- theorem [overflow](proofs/M114_Windows.lean#L8)
- theorem [step](proofs/M114_Windows.lean#L19)
- theorem [all_windows](proofs/M114_Windows.lean#L35)

## [M115](proofs/M115_CubeChain.lean)　两组副本的扩展率、扫描排除、单点割放大与多项式量级。

- theorem [gap](proofs/M115_CubeChain.lean#L6)
- theorem [no_scan](proofs/M115_CubeChain.lean#L12)
- theorem [ratio](proofs/M115_CubeChain.lean#L22)
- theorem [growth](proofs/M115_CubeChain.lean#L34)

## [M116](proofs/M116_Transfer.lean)　固定非负传递的双端计费、支撑重叠及多层放大。

- theorem [two_ends](proofs/M116_Transfer.lean#L8)
- theorem [overlap](proofs/M116_Transfer.lean#L40)
- theorem [many](proofs/M116_Transfer.lean#L51)

## [M117](proofs/M117_Blocks.lean)　整数平移、跨界偏移计数、子块限制和无报告区间的净差。

- theorem [same](proofs/M117_Blocks.lean#L6)
- theorem [shifts](proofs/M117_Blocks.lean#L19)
- theorem [reports](proofs/M117_Blocks.lean#L40)
- theorem [restrictBlock](proofs/M117_Blocks.lean#L55)
- theorem [interval](proofs/M117_Blocks.lean#L64)

## [M118](proofs/M118_Lift.lean)　森林连通关系的提升、选中侧与时间块的真实加权变化。

- theorem [extend](proofs/M118_Lift.lean#L10)
- theorem [constant](proofs/M118_Lift.lean#L18)
- theorem [lift](proofs/M118_Lift.lean#L28)
- theorem [local_side](proofs/M118_Lift.lean#L50)
- theorem [block_cost](proofs/M118_Lift.lean#L62)

## [M119](proofs/M119_Refresh.lean)　最后刷新时间、度数见证的分离、割恒等式与扩展率误差。

- theorem [alive](proofs/M119_Refresh.lean#L6)
- theorem [distinct](proofs/M119_Refresh.lean#L10)
- theorem [incidence](proofs/M119_Refresh.lean#L14)
- theorem [cut_error](proofs/M119_Refresh.lean#L20)
- theorem [expand](proofs/M119_Refresh.lean#L30)

## [M120](proofs/M120_Witness.lean)　割的拉回、弱边计数、局部误差合并、失败见证分离和重抽预算。

- theorem [pullback](proofs/M120_Witness.lean#L6)
- theorem [weak](proofs/M120_Witness.lean#L13)
- theorem [compose](proofs/M120_Witness.lean#L22)
- theorem [fresh](proofs/M120_Witness.lean#L33)
- theorem [repair](proofs/M120_Witness.lean#L41)

## [M121](proofs/M121_Pack.lean)　森林割投影的唯一性、短描述、档大小及修复代价。

- theorem [project](proofs/M121_Pack.lean#L9)
- theorem [short_code](proofs/M121_Pack.lean#L25)
- theorem [grade_size](proofs/M121_Pack.lean#L36)
- theorem [price](proofs/M121_Pack.lean#L41)

## [M122](proofs/M122_Snapshot.lean)　根请求转发、跨步累积、割侧原像和真实宽度不变。

- theorem [forward](proofs/M122_Snapshot.lean#L14)
- theorem [accumulate](proofs/M122_Snapshot.lean#L31)
- theorem [unchanged](proofs/M122_Snapshot.lean#L43)
- theorem [frozen](proofs/M122_Snapshot.lean#L55)

## [M123](proofs/M123_Streams.lean)　边表编辑的独立递推、末图两倍余量、远阶段与局部费用。

- theorem [tables](proofs/M123_Streams.lean#L6)
- theorem [terminal](proofs/M123_Streams.lean#L17)
- theorem [far](proofs/M123_Streams.lean#L21)
- theorem [local_bill](proofs/M123_Streams.lean#L31)

## [M124](proofs/M124_Rows.lean)　端口上限、复制体积、整行扫描与显式编辑的分别计费。

- theorem [copies](proofs/M124_Rows.lean#L7)
- theorem [volume](proofs/M124_Rows.lean#L16)
- theorem [scans](proofs/M124_Rows.lean#L21)
- theorem [edits](proofs/M124_Rows.lean#L27)

## [M125](proofs/M125_Bank.lean)　真实森林代价、单次失败与更新后缀的联合概率界。

- theorem [bounds](proofs/M125_Bank.lean#L36)
- theorem [geometric](proofs/M125_Bank.lean#L48)
- theorem [trace](proofs/M125_Bank.lean#L65)
- theorem [moment](proofs/M125_Bank.lean#L73)
- theorem [expensive](proofs/M125_Bank.lean#L79)
- theorem [threshold](proofs/M125_Bank.lean#L93)
- theorem [expectation](proofs/M125_Bank.lean#L118)
- theorem [from_laws](proofs/M125_Bank.lean#L139)
- theorem [toss](proofs/M125_Bank.lean#L172)
- theorem [reset](proofs/M125_Bank.lean#L194)
- theorem [adaptive](proofs/M125_Bank.lean#L231)
- theorem [escape](proofs/M125_Bank.lean#L249)

## [M126](proofs/M126_Local.lean)　局部激活的两次换根减半、旧代表请求计数和全部窗口的加性费用。

- theorem [pair](proofs/M126_Local.lean#L7)
- theorem [switches](proofs/M126_Local.lean#L10)
- theorem [transfer](proofs/M126_Local.lean#L26)
- theorem [requests](proofs/M126_Local.lean#L47)
- theorem [installs](proofs/M126_Local.lean#L63)
- theorem [windows](proofs/M126_Local.lean#L86)

## [M127](proofs/M127_Pending.lean)　推迟删边的最后刷新、带符号的联合见证、虚拟割误差与收费。

- theorem [latest](proofs/M127_Pending.lean#L7)
- theorem [separated](proofs/M127_Pending.lean#L12)
- theorem [joint](proofs/M127_Pending.lean#L16)
- theorem [capital](proofs/M127_Pending.lean#L30)
- theorem [tail](proofs/M127_Pending.lean#L36)
- theorem [cut](proofs/M127_Pending.lean#L40)
- theorem [charged](proofs/M127_Pending.lean#L52)

## [M128](proofs/M128_TwoWay.lean)　有符号剪枝的扩展率、累计跨边、双向推送和高度反转的势。

- theorem [residual](proofs/M128_TwoWay.lean#L6)
- theorem [trim](proofs/M128_TwoWay.lean#L13)
- theorem [lifetime](proofs/M128_TwoWay.lean#L19)
- theorem [rare](proofs/M128_TwoWay.lean#L24)
- theorem [push](proofs/M128_TwoWay.lean#L35)
- theorem [pull](proofs/M128_TwoWay.lean#L39)
- theorem [rise](proofs/M128_TwoWay.lean#L43)
- theorem [fall](proofs/M128_TwoWay.lean#L48)
- theorem [adjust](proofs/M128_TwoWay.lean#L53)
- theorem [shift](proofs/M128_TwoWay.lean#L59)

## [M129](proofs/M129_Cohorts.lean)　固定副本划分的跨边、回流、重抽样本和重开费用。

- theorem [crossings](proofs/M129_Cohorts.lean#L14)
- theorem [returned](proofs/M129_Cohorts.lean#L27)
- theorem [redraws](proofs/M129_Cohorts.lean#L38)
- theorem [samples](proofs/M129_Cohorts.lean#L46)
- theorem [extra](proofs/M129_Cohorts.lean#L58)
- theorem [epochs](proofs/M129_Cohorts.lean#L63)

## [M130](proofs/M130_Anchors.lean)　锚点代换、两处区间边界、前缀换名上界与全链新增身份总数。

- theorem [boundary](proofs/M130_Anchors.lean#L9)
- theorem [unique](proofs/M130_Anchors.lean#L16)
- theorem [two](proofs/M130_Anchors.lean#L27)
- theorem [once](proofs/M130_Anchors.lean#L45)
- theorem [substitute](proofs/M130_Anchors.lean#L51)
- theorem [compose](proofs/M130_Anchors.lean#L65)
- theorem [prefix_bound](proofs/M130_Anchors.lean#L85)
- theorem [evictions](proofs/M130_Anchors.lean#L101)
- theorem [level](proofs/M130_Anchors.lean#L113)
- theorem [growth](proofs/M130_Anchors.lean#L121)
- theorem [all_levels](proofs/M130_Anchors.lean#L137)

## [M131](proofs/M131_Triangles.lean)　串联三角形的严格切边、例外行界、末割阈值和多项式损失。

- theorem [split](proofs/M131_Triangles.lean#L6)
- theorem [trigger](proofs/M131_Triangles.lean#L14)
- theorem [row](proofs/M131_Triangles.lean#L19)
- theorem [terminal](proofs/M131_Triangles.lean#L33)
- theorem [far](proofs/M131_Triangles.lean#L39)
- theorem [missed](proofs/M131_Triangles.lean#L43)
- theorem [scale](proofs/M131_Triangles.lean#L54)

## [M132](proofs/M132_Pins.lean)　输入点与树点同势、单边漂移、根数失效、逐层请求与三角形选割。

- theorem [tether](proofs/M132_Pins.lean#L6)
- theorem [residual](proofs/M132_Pins.lean#L10)
- theorem [one_edge](proofs/M132_Pins.lean#L13)
- theorem [expired](proofs/M132_Pins.lean#L18)
- theorem [forward](proofs/M132_Pins.lean#L26)
- theorem [chain](proofs/M132_Pins.lean#L29)
- theorem [triangle](proofs/M132_Pins.lean#L43)

## [M133](proofs/M133_Cross.lean)　辅助树跨边清理、端点请求数、相对桶合并与轻边干扰。

- theorem [stable](proofs/M133_Cross.lean#L5)
- theorem [removed](proofs/M133_Cross.lean#L10)
- theorem [endpoints](proofs/M133_Cross.lean#L16)
- theorem [offset](proofs/M133_Cross.lean#L24)
- theorem [merge](proofs/M133_Cross.lean#L26)
- theorem [prune](proofs/M133_Cross.lean#L31)
- theorem [pad](proofs/M133_Cross.lean#L35)

## [M134](proofs/M134_Parallel.lean)　并联三角形的主链切边、支链负载、未切分支数及步幅阈值。

- theorem [bridge](proofs/M134_Parallel.lean#L5)
- theorem [load](proofs/M134_Parallel.lean#L9)
- theorem [untouched](proofs/M134_Parallel.lean#L14)
- theorem [miss](proofs/M134_Parallel.lean#L20)
- theorem [exponent](proofs/M134_Parallel.lean#L28)

## [M135](proofs/M135_FirstHop.lean)　乘权倍增预算、支链绕行、首跳距离及主链价格。

- theorem [budget](proofs/M135_FirstHop.lean#L6)
- theorem [round](proofs/M135_FirstHop.lean#L12)
- theorem [skip](proofs/M135_FirstHop.lean#L22)
- theorem [detour](proofs/M135_FirstHop.lean#L26)
- theorem [lift](proofs/M135_FirstHop.lean#L29)
- theorem [price](proofs/M135_FirstHop.lean#L32)

## [M136](proofs/M136_Frozen.lean)　静态割误差、任意退点次序的三角和、额外剪枝收费与割精度。

- theorem [between](proofs/M136_Frozen.lean#L7)
- theorem [unsigned](proofs/M136_Frozen.lean#L14)
- theorem [join](proofs/M136_Frozen.lean#L36)
- theorem [ordered](proofs/M136_Frozen.lean#L59)
- theorem [isolated](proofs/M136_Frozen.lean#L100)
- theorem [rare](proofs/M136_Frozen.lean#L105)
- theorem [absorb](proofs/M136_Frozen.lean#L112)
- theorem [cut](proofs/M136_Frozen.lean#L122)

## [M137](proofs/M137_Attempt.lean)　首错截停的条件计费、单次平移、超时、单次期望成本和独立重试。

- theorem [account](proofs/M137_Attempt.lean#L16)
- theorem [once](proofs/M137_Attempt.lean#L42)
- theorem [restarts](proofs/M137_Attempt.lean#L88)

## [M138](proofs/M138_CutGraph.lean)　物理割的逐层宽度偏差、无候选转移、合并图双边界与删边期间的保证。

- theorem [deviation](proofs/M138_CutGraph.lean#L12)
- theorem [sandwich](proofs/M138_CutGraph.lean#L20)
- theorem [transfer](proofs/M138_CutGraph.lean#L27)
- theorem [survive](proofs/M138_CutGraph.lean#L33)
- theorem [uniform](proofs/M138_CutGraph.lean#L38)

## [M139](proofs/M139_Deadline.lean)　几何时限、单档失败概率、有限次独立重试和确定性后备的期望代价。

- theorem [trial](proofs/M139_Deadline.lean#L5)
- theorem [batch](proofs/M139_Deadline.lean#L15)
- theorem [power](proofs/M139_Deadline.lean#L24)
- theorem [doubling](proofs/M139_Deadline.lean#L31)
- theorem [tail](proofs/M139_Deadline.lean#L39)

## [M140](proofs/M140_Fan.lean)　分层扇出图的中心球、短锥、乘权范围、请求窗口与少跨边障碍。

- theorem [center](proofs/M140_Fan.lean#L6)
- theorem [singleton](proofs/M140_Fan.lean#L10)
- theorem [bridge](proofs/M140_Fan.lean#L16)
- theorem [growth](proofs/M140_Fan.lean#L23)
- theorem [window](proofs/M140_Fan.lean#L28)
- theorem [obstruct](proofs/M140_Fan.lean#L33)

## [M141](proofs/M141_Components.lean)　前缀分量度数与漂移、局部注入、扇出图和重叶变体。

- theorem [incident](proofs/M141_Components.lean#L6)
- theorem [stable](proofs/M141_Components.lean#L11)
- theorem [injection](proofs/M141_Components.lean#L14)
- theorem [detect](proofs/M141_Components.lean#L19)
- theorem [heavy](proofs/M141_Components.lean#L28)

## [M142](proofs/M142_Rank.lean)　近紧边的弦误差、权阈值、秩亏概率求和与有界半径收缩。

- theorem [chord](proofs/M142_Rank.lean#L6)
- theorem [weight](proofs/M142_Rank.lean#L12)
- theorem [count](proofs/M142_Rank.lean#L23)
- theorem [sum_bound](proofs/M142_Rank.lean#L29)
- theorem [minor](proofs/M142_Rank.lean#L40)
- theorem [contraction](proofs/M142_Rank.lean#L45)

## [M143](proofs/M143_Slack.lean)　正树流松弛总量、末段倍率门槛、原始松弛分离及隔离区间。

- theorem [absolute](proofs/M143_Slack.lean#L6)
- theorem [budget](proofs/M143_Slack.lean#L18)
- theorem [classify](proofs/M143_Slack.lean#L28)
- theorem [isolate](proofs/M143_Slack.lean#L37)

## [M144](proofs/M144_Coarea.lean)　有限值分层、从逐割测试到实向量对偶界及两图总变差比较。

- theorem [extend](proofs/M144_Coarea.lean#L19)
- theorem [split_tv](proofs/M144_Coarea.lean#L77)
- theorem [dual](proofs/M144_Coarea.lean#L88)
- theorem [comparison](proofs/M144_Coarea.lean#L113)

## [M145](proofs/M145_Forest.lean)　由递降父指针推出森林基底，由冻结快照推出当前负载与得分。

- theorem [down](proofs/M145_Forest.lean#L27)
- theorem [avoid](proofs/M145_Forest.lean#L37)
- theorem [split_side](proofs/M145_Forest.lean#L43)
- theorem [basis](proofs/M145_Forest.lean#L63)
- theorem [cut_width](proofs/M145_Forest.lean#L81)
- theorem [current](proofs/M145_Forest.lean#L107)
- theorem [load](proofs/M145_Forest.lean#L114)
- theorem [score](proofs/M145_Forest.lean#L122)

## [M146](proofs/M146_Quiet.lean)　边松弛、远阶段梯度、祖先投影、末图检测及逐边均值到失败判据。

- theorem [size](proofs/M146_Quiet.lean#L33)
- theorem [start](proofs/M146_Quiet.lean#L38)
- theorem [gradient](proofs/M146_Quiet.lean#L47)
- theorem [far](proofs/M146_Quiet.lean#L68)
- theorem [project](proofs/M146_Quiet.lean#L83)
- theorem [debit_nonpos](proofs/M146_Quiet.lean#L102)
- theorem [one_failure](proofs/M146_Quiet.lean#L111)
- theorem [draw_moment](proofs/M146_Quiet.lean#L122)

## [M147](proofs/M147_Stage.lean)　由有限抽轮与升级分布构造博弈，直接界定有事件数上限的阶段越界率。

- theorem [certify](proofs/M147_Stage.lean#L27)
- theorem [weighted](proofs/M147_Stage.lean#L56)
- theorem [simulate](proofs/M147_Stage.lean#L64)
- theorem [leakage](proofs/M147_Stage.lean#L93)

## [M148](proofs/M148_Weights.lean)　给定截断行界及整数更新误差，证明跨轮逐列均值和均匀抽轮价格。

- theorem [floor_weight](proofs/M148_Weights.lean#L26)
- theorem [growth](proofs/M148_Weights.lean#L35)
- theorem [log_lower](proofs/M148_Weights.lean#L45)
- theorem [telescoping](proofs/M148_Weights.lean#L54)
- theorem [column](proofs/M148_Weights.lean#L63)
- theorem [rows](proofs/M148_Weights.lean#L100)

## [M149](proofs/M149_Prices.lean)　由两个安装基本割的表示和显式图支配关系构造价格快照。

- theorem [two](proofs/M149_Prices.lean#L9)

## [M150](proofs/M150_Trial.lean)　从阶段入口混合、静态错误和报告总账推出尝试期望、重试率及单档界。

- theorem [mixture](proofs/M150_Trial.lean#L21)
- theorem [once](proofs/M150_Trial.lean#L36)
- theorem [limit](proofs/M150_Trial.lean#L57)

## [M151](proofs/M151_Moments.lean)　对自适应选行的四阶矩界、舍入误差与静态分解的单轮条件下降。

- theorem [clip](proofs/M151_Moments.lean#L9)
- theorem [select](proofs/M151_Moments.lean#L35)
- theorem [averaging](proofs/M151_Moments.lean#L49)
- theorem [removing](proofs/M151_Moments.lean#L55)
- theorem [progress](proofs/M151_Moments.lean#L62)

## [M152](proofs/M152_Flat.lean)　由剪枝寿命界控制退回量，归纳单缓冲区重建次数、输出编辑与扫描量。

- theorem [release](proofs/M152_Flat.lean#L25)
- theorem [all_blocks](proofs/M152_Flat.lean#L34)
- theorem [balance_trace](proofs/M152_Flat.lean#L52)
- theorem [local_cost](proofs/M152_Flat.lean#L78)
- theorem [layer](proofs/M152_Flat.lean#L98)

## [M153](proofs/M153_FlatChain.lean)　由逐层换根界和单缓冲表记录推出任意深度的表工作及安装预算。

- theorem [price](proofs/M153_FlatChain.lean#L22)
- theorem [scale](proofs/M153_FlatChain.lean#L39)
- theorem [windows](proofs/M153_FlatChain.lean#L63)

## [M154](proofs/M154_Boundary.lean)　按树边寿命记录首次切开，由块末势和一个锚点唯一恢复净变化。

- theorem [start](proofs/M154_Boundary.lean#L26)
- theorem [cut](proofs/M154_Boundary.lean#L31)
- theorem [link](proofs/M154_Boundary.lean#L37)
- theorem [move](proofs/M154_Boundary.lean#L42)
- theorem [recorded](proofs/M154_Boundary.lean#L49)
- theorem [uniform](proofs/M154_Boundary.lean#L70)
- theorem [connected](proofs/M154_Boundary.lean#L86)
- theorem [consistent](proofs/M154_Boundary.lean#L113)
- theorem [recover](proofs/M154_Boundary.lean#L122)

## [M155](proofs/M155_Marks.lean)　代表同色、异色行走见证、删边后的队列覆盖、完整输出及探测数。

- theorem [begin_query](proofs/M155_Marks.lean#L21)
- theorem [quiet](proofs/M155_Marks.lean#L28)
- theorem [witness](proofs/M155_Marks.lean#L43)
- theorem [split](proofs/M155_Marks.lean#L65)
- theorem [skip](proofs/M155_Marks.lean#L94)
- theorem [push](proofs/M155_Marks.lean#L105)
- theorem [exact_output](proofs/M155_Marks.lean#L127)

## [M156](proofs/M156_Reports.lean)　共享均匀平移的边际概率、整块报告数与条件期望计费。

- theorem [row](proofs/M156_Reports.lean#L14)
- theorem [marginal](proofs/M156_Reports.lean#L33)
- theorem [count](proofs/M156_Reports.lean#L82)
- theorem [per_edge](proofs/M156_Reports.lean#L94)
- theorem [average](proofs/M156_Reports.lean#L111)
- theorem [ledger](proofs/M156_Reports.lean#L122)

## [M157](proofs/M157_Readout.lean)　从未报告推出同色，用两棵半区时间树控制无通知区间的加权净差。

- theorem [absent](proofs/M157_Readout.lean#L12)
- theorem [one](proofs/M157_Readout.lean#L23)
- theorem [quiet_tree](proofs/M157_Readout.lean#L38)
- theorem [interval_bound](proofs/M157_Readout.lean#L60)

## [M158](proofs/M158_Cache.lean)　截断倒数的短段界、无通知的缓存精度和两次实际换权之间的收费。

- theorem [clipped](proofs/M158_Cache.lean#L9)
- theorem [short](proofs/M158_Cache.lean#L14)
- theorem [from_blocks](proofs/M158_Cache.lean#L33)
- theorem [install](proofs/M158_Cache.lean#L46)

## [M159](proofs/M159_Windows.lean)　从各时间层的未结步数构造整次报告总账，允许全读、提前停止和自适应分支。

- theorem [advance](proofs/M159_Windows.lean#L12)
- theorem [consume](proofs/M159_Windows.lean#L16)
- theorem [wraps](proofs/M159_Windows.lean#L31)
- theorem [pay](proofs/M159_Windows.lean#L64)
- theorem [run_all](proofs/M159_Windows.lean#L88)
- theorem [expected](proofs/M159_Windows.lean#L94)

## [M160](proofs/M160_Ranked.lean)　锥形分区按质量分档的面积、停机、递归势差与加权树行界。

- theorem [area](proofs/M160_Ranked.lean#L10)
- theorem [band](proofs/M160_Ranked.lean#L25)
- theorem [group](proofs/M160_Ranked.lean#L42)
- theorem [sweep](proofs/M160_Ranked.lean#L51)
- theorem [drop](proofs/M160_Ranked.lean#L64)
- theorem [recurse](proofs/M160_Ranked.lean#L74)
- theorem [root](proofs/M160_Ranked.lean#L92)

## [M161](proofs/M161_Routes.lean)　树上行走支配基本割距离，交换求和、例外数、截断行和整数乘权接口。

- theorem [triangle](proofs/M161_Routes.lean#L18)
- theorem [route](proofs/M161_Routes.lean#L36)
- theorem [swap](proofs/M161_Routes.lean#L56)
- theorem [invoice](proofs/M161_Routes.lean#L68)
- theorem [positive](proofs/M161_Routes.lean#L97)
- theorem [full](proofs/M161_Routes.lean#L103)
- theorem [row_bound](proofs/M161_Routes.lean#L106)
- theorem [exceptions](proofs/M161_Routes.lean#L126)
- theorem [priced](proofs/M161_Routes.lean#L168)

## [M162](proofs/M162_Paths.lean)　由根处相等和保留边方向得到带符号的两基本侧表示、冻结得分与定价接口。

- theorem [sign](proofs/M162_Paths.lean#L24)
- theorem [opposite](proofs/M162_Paths.lean#L27)
- theorem [edge](proofs/M162_Paths.lean#L34)
- theorem [retired](proofs/M162_Paths.lean#L70)
- theorem [signed](proofs/M162_Paths.lean#L79)
- theorem [absolute](proofs/M162_Paths.lean#L96)
- theorem [score](proofs/M162_Paths.lean#L102)
- theorem [representation](proofs/M162_Paths.lean#L117)

## [M163](proofs/M163_Spine.lean)　根路径并的延伸、路径段上根的成员关系及两基本侧见证。

- theorem [start](proofs/M163_Spine.lean#L17)
- theorem [grow](proofs/M163_Spine.lean#L35)
- theorem [ancestor](proofs/M163_Spine.lean#L65)
- theorem [off_path](proofs/M163_Spine.lean#L72)
- theorem [consecutive](proofs/M163_Spine.lean#L80)
- theorem [same](proofs/M163_Spine.lean#L104)
- theorem [pair](proofs/M163_Spine.lean#L118)

## [M164](proofs/M164_Selector.lean)　两个区间极值、违反条件搜索、投影不变量及拆分后的质量守恒。

- theorem [extremum](proofs/M164_Selector.lean#L26)
- theorem [search](proofs/M164_Selector.lean#L49)
- theorem [margin](proofs/M164_Selector.lean#L63)
- theorem [unchanged](proofs/M164_Selector.lean#L75)
- theorem [detach](proofs/M164_Selector.lean#L99)

## [M165](proofs/M165_Coins.lean)　独立边币的有限乘积分布、中心化指数矩及偏差尾界。

- theorem [nonneg](proofs/M165_Coins.lean#L14)
- theorem [total](proofs/M165_Coins.lean#L23)
- theorem [coin](proofs/M165_Coins.lean#L30)
- theorem [product](proofs/M165_Coins.lean#L45)
- theorem [tail](proofs/M165_Coins.lean#L70)
- theorem [scale](proofs/M165_Coins.lean#L101)

## [M166](proofs/M166_Targets.lean)　首个端点分配、带符号行的平方和、固定顺序与符号的失败率。

- theorem [assign](proofs/M166_Targets.lean#L18)
- theorem [norm](proofs/M166_Targets.lean#L28)
- theorem [bounded](proofs/M166_Targets.lean#L40)
- theorem [exact_sum](proofs/M166_Targets.lean#L47)
- theorem [word](proofs/M166_Targets.lean#L63)
- theorem [cover](proofs/M166_Targets.lean#L86)

## [M167](proofs/M167_Orders.lean)　对所有长度、顺序及三值符号同时成立的概率界。

- theorem [size](proofs/M167_Orders.lean#L12)
- theorem [count](proofs/M167_Orders.lean#L17)
- theorem [simultaneous](proofs/M167_Orders.lean#L36)
- theorem [test](proofs/M167_Orders.lean#L70)

## [M168](proofs/M168_Departures.lean)　最早退点的当前行、事后任选位置的绝对误差、误差退点数与寿命接口。

- theorem [active](proofs/M168_Departures.lean#L26)
- theorem [current](proofs/M168_Departures.lean#L58)
- theorem [selected](proofs/M168_Departures.lean#L74)
- theorem [rare](proofs/M168_Departures.lean#L97)

## [M169](proofs/M169_Interior.lean)　触边一次计数、内部边误差、稳定割精度及每块概率预算。

- theorem [once](proofs/M169_Interior.lean#L17)
- theorem [amount](proofs/M169_Interior.lean#L35)
- theorem [twice](proofs/M169_Interior.lean#L48)
- theorem [bound](proofs/M169_Interior.lean#L66)
- theorem [stable](proofs/M169_Interior.lean#L79)
- theorem [budget](proofs/M169_Interior.lean#L97)

## [M170](proofs/M170_Projection.lean)　从分量两次减半界到关联边扫描、投影编辑次数及 M153 的层记录。

- theorem [still](proofs/M170_Projection.lean#L27)
- theorem [step](proofs/M170_Projection.lean#L35)
- theorem [ends](proofs/M170_Projection.lean#L61)
- theorem [per_id](proofs/M170_Projection.lean#L70)
- theorem [cap_from_pairs](proofs/M170_Projection.lean#L83)
- theorem [visits](proofs/M170_Projection.lean#L96)
- theorem [switches](proofs/M170_Projection.lean#L108)

## [M171](proofs/M171_Certificate.lean)　入容量供给解码、流割恒等式、容量上界、饱和割与最优性证书。

- theorem [value](proofs/M171_Certificate.lean#L37)
- theorem [weak](proofs/M171_Certificate.lean#L44)
- theorem [saturated](proofs/M171_Certificate.lean#L52)
- theorem [optimal](proofs/M171_Certificate.lean#L67)
- theorem [decode](proofs/M171_Certificate.lean#L80)

## [M172](proofs/M172_Threshold.lean)　半开区间取阈值、残量势差、回边已满的边界及扰动宽度。

- theorem [gap](proofs/M172_Threshold.lean#L14)
- theorem [residual](proofs/M172_Threshold.lean#L61)
- theorem [full](proofs/M172_Threshold.lean#L71)
- theorem [extract](proofs/M172_Threshold.lean#L85)
- theorem [early](proofs/M172_Threshold.lean#L140)
- theorem [scale](proofs/M172_Threshold.lean#L147)

## [M173](proofs/M173_ReadCut.lean)　正支撑松弛与阶段门槛、原始势的误差余量和只读左侧势的割证书。

- theorem [support](proofs/M173_ReadCut.lean#L9)
- theorem [readout](proofs/M173_ReadCut.lean#L40)

## [M174](proofs/M174_Heights.lean)　截断斜率的变分式、非负势和单行整度下降。

- theorem [sign](proofs/M174_Heights.lean#L14)
- theorem [range](proofs/M174_Heights.lean#L18)
- theorem [saturated](proofs/M174_Heights.lean#L22)
- theorem [unit](proofs/M174_Heights.lean#L27)
- theorem [even](proofs/M174_Heights.lean#L31)
- theorem [project](proofs/M174_Heights.lean#L36)
- theorem [nonneg](proofs/M174_Heights.lean#L48)
- theorem [smooth](proofs/M174_Heights.lean#L53)
- theorem [change](proofs/M174_Heights.lean#L69)
- theorem [descent](proofs/M174_Heights.lean#L82)
- theorem [cap](proofs/M174_Heights.lean#L90)

## [M175](proofs/M175_Bands.lean)　连续高度带的倍增、提前剪枝判据和边界短缺。

- theorem [thin](proofs/M175_Bands.lean#L9)
- theorem [shortcut](proofs/M175_Bands.lean#L39)
- theorem [hole](proofs/M175_Bands.lean#L47)
- theorem [charge](proofs/M175_Bands.lean#L55)

## [M176](proofs/M176_HeightCut.lean)　多重图余量抵消、端口总量、稳定割和薄带剪枝界。

- theorem [cancel](proofs/M176_HeightCut.lean#L35)
- theorem [mass](proofs/M176_HeightCut.lean#L41)
- theorem [ports](proofs/M176_HeightCut.lean#L47)
- theorem [upper](proofs/M176_HeightCut.lean#L54)
- theorem [stable](proofs/M176_HeightCut.lean#L60)
- theorem [edge](proofs/M176_HeightCut.lean#L74)
- theorem [loss](proofs/M176_HeightCut.lean#L90)
- theorem [trim](proofs/M176_HeightCut.lean#L97)

## [M177](proofs/M177_HeightTrace.lean)　删边、升降和剪枝历史的两个前缀预算及局部操作接口。

- theorem [bills](proofs/M177_HeightTrace.lean#L23)
- theorem [price](proofs/M177_HeightTrace.lean#L31)
- theorem [scarce](proofs/M177_HeightTrace.lean#L41)
- theorem [shift](proofs/M177_HeightTrace.lean#L53)
- theorem [remove](proofs/M177_HeightTrace.lean#L64)

## [M178](proofs/M178_BlockBill.lean)　把剪枝前缀接入 M168 退点寿命及 M106 外端口修剪。

- theorem [mass](proofs/M178_BlockBill.lean#L13)
- theorem [outside](proofs/M178_BlockBill.lean#L47)

## [M179](proofs/M179_EarlyBuffer.lean)　单缓冲提前刷新时的静态重建量和输出寿命数。

- theorem [shadow](proofs/M179_EarlyBuffer.lean#L17)
- theorem [costs](proofs/M179_EarlyBuffer.lean#L26)
- theorem [third](proofs/M179_EarlyBuffer.lean#L39)

## [M180](proofs/M180_Signs.lean)　有限符号向量的翻转对合、二阶和四阶矩。

- theorem [involution](proofs/M180_Signs.lean#L14)
- theorem [untouched](proofs/M180_Signs.lean#L20)
- theorem [symm](proofs/M180_Signs.lean#L27)
- theorem [two](proofs/M180_Signs.lean#L33)
- theorem [four](proofs/M180_Signs.lean#L51)
- theorem [positive](proofs/M180_Signs.lean#L71)

## [M181](proofs/M181_Probe.lean)　居中行的平方投影、安静事件及大势时的检出概率。

- theorem [total](proofs/M181_Probe.lean#L20)
- theorem [unit](proofs/M181_Probe.lean#L24)
- theorem [second](proofs/M181_Probe.lean#L30)
- theorem [fourth](proofs/M181_Probe.lean#L35)
- theorem [detects](proofs/M181_Probe.lean#L43)

## [M182](proofs/M182_Checkpoints.lean)　多次独立检查、各检查点的几何预算及末轮风险合并。

- theorem [repeated](proofs/M182_Checkpoints.lean#L12)
- theorem [dyadic](proofs/M182_Checkpoints.lean#L19)
- theorem [scale](proofs/M182_Checkpoints.lean#L32)
- theorem [geometric](proofs/M182_Checkpoints.lean#L45)
- theorem [combined](proofs/M182_Checkpoints.lean#L55)

## [M183](proofs/M183_Terminal.lean)　需求推前与流散度的伴随式、运输证书到 M146 末端条件及违反割。

- theorem [projected](proofs/M183_Terminal.lean#L12)
- theorem [adjoint](proofs/M183_Terminal.lean#L22)
- theorem [feasible](proofs/M183_Terminal.lean#L29)
- theorem [quiet](proofs/M183_Terminal.lean#L37)
- theorem [violation](proofs/M183_Terminal.lean#L45)

## [M184](proofs/M184_Layers.lean)　反向残量弧、最短路层数单调及同向再次饱和的次数。

- theorem [arc](proofs/M184_Layers.lean#L9)
- theorem [monotone](proofs/M184_Layers.lean#L19)
- theorem [again](proofs/M184_Layers.lean#L39)
- theorem [count](proofs/M184_Layers.lean#L42)

## [M185](proofs/M185_Expansion.lean)　带取整的等参数剪枝保留原扩展率的八分之三。

- theorem [same](proofs/M185_Expansion.lean#L7)
- theorem [live](proofs/M185_Expansion.lean#L13)

## [M186](proofs/M186_Changes.lean)　从逐弧真实响应、上次安装和截断倒数运动量推出任意前缀最多 32 倍步数的改缓存次数。

- theorem [nonneg](proofs/M186_Changes.lean#L20)
- theorem [pay](proofs/M186_Changes.lean#L34)
- theorem [batch](proofs/M186_Changes.lean#L57)
- theorem [changes](proofs/M186_Changes.lean#L66)

## [M187](proofs/M187_Tickets.lean)　从旧点与新点分流的批记录、全读、祖先安装和自建计数帽推出窗口和安装不等式。

- theorem [forward](proofs/M187_Tickets.lean#L20)
- theorem [ordinary](proofs/M187_Tickets.lean#L44)
- theorem [counters](proofs/M187_Tickets.lean#L57)
- theorem [installs](proofs/M187_Tickets.lean#L71)
- theorem [tickets](proofs/M187_Tickets.lean#L89)

## [M188](proofs/M188_PrefixWork.lean)　顶层读写预算、安装总量与单缓冲全链工作，覆盖空链及只执行一部分的窗口。

- theorem [limit](proofs/M188_PrefixWork.lean#L30)
- theorem [installs](proofs/M188_PrefixWork.lean#L59)
- theorem [monotone](proofs/M188_PrefixWork.lean#L76)
- theorem [ceiling](proofs/M188_PrefixWork.lean#L85)
- theorem [decisions](proofs/M188_PrefixWork.lean#L95)
- theorem [frequency](proofs/M188_PrefixWork.lean#L99)
- theorem [physical](proofs/M188_PrefixWork.lean#L107)

## [M189](proofs/M189_Stopping.lean)　分项工作单价、首错与硬时限，结合 M159 和 M150 得到单次重试及期望工作界。

- theorem [bounded](proofs/M189_Stopping.lean#L49)
- theorem [once](proofs/M189_Stopping.lean#L81)

## [M190](proofs/M190_AdaptiveRound.lean)　由有限符号投影和逐次分支证书证明自适应精确平均与移出的单轮期望下降。

- theorem [selection](proofs/M190_AdaptiveRound.lean#L26)
- theorem [progress](proofs/M190_AdaptiveRound.lean#L38)

## [M191](proofs/M191_DiffusionRisk.lean)　静态结点的条件分支树、独立检查、末轮指数衰减与单结点错误预算。

- theorem [risk](proofs/M191_DiffusionRisk.lean#L29)
- theorem [decay](proofs/M191_DiffusionRisk.lean#L59)
- theorem [node](proofs/M191_DiffusionRisk.lean#L83)

## [M192](proofs/M192_StaticCalls.lean)　按开块历史合并分解结点与带符号顺序事件的错误预算，允许自适应调用和中途停止。

- theorem [item](proofs/M192_StaticCalls.lean#L26)
- theorem [ledger](proofs/M192_StaticCalls.lean#L52)

## [M193](proofs/M193_Combined.lean)　代入静态规模、硬时限和阶段误差，连接 M189 与 M192 的条件单次定理。

- theorem [scale](proofs/M193_Combined.lean#L7)
- theorem [rare](proofs/M193_Combined.lean#L14)
- theorem [trial](proofs/M193_Combined.lean#L44)

## [M194](proofs/M194_Lazy.lean)　由多重图端口上界与同时平均公式证明列和守恒、平方下降及投影平均能量界。

- theorem [incidence](proofs/M194_Lazy.lean#L22)
- theorem [upper](proofs/M194_Lazy.lean#L35)
- theorem [pairing](proofs/M194_Lazy.lean#L48)
- theorem [preserve](proofs/M194_Lazy.lean#L57)
- theorem [descent](proofs/M194_Lazy.lean#L63)
- theorem [mean](proofs/M194_Lazy.lean#L87)

## [M195](proofs/M195_Decision.lean)　移出后的重新中心化，用真实图平均或扫描证书构造 M190 的单轮记录。

- theorem [recenter](proofs/M195_Decision.lean#L11)
- theorem [nonneg](proofs/M195_Decision.lean#L47)
- theorem [decrease](proofs/M195_Decision.lean#L110)

## [M196](proofs/M196_Size.lean)　较小末图门槛下的窗口、缓冲和收缩条件，末图工作及单缓冲主指数系数的平衡。

- theorem [room](proofs/M196_Size.lean#L7)
- theorem [terminal](proofs/M196_Size.lean#L41)
- theorem [balance](proofs/M196_Size.lean#L50)

## [M197](proofs/M197_Levels.lean)　按相邻水平剥离变差，给出有限有重值的扫描证书。

- theorem [positive](proofs/M197_Levels.lean#L16)
- theorem [peel](proofs/M197_Levels.lean#L19)
- theorem [scan](proofs/M197_Levels.lean#L59)

## [M198](proofs/M198_Capture.lean)　截断平方的逐边界，低能量和较重一侧推出合格水平及捕获量。

- theorem [contraction](proofs/M198_Capture.lean#L10)
- theorem [edge](proofs/M198_Capture.lean#L18)
- theorem [bound](proofs/M198_Capture.lean#L35)
- theorem [capture](proofs/M198_Capture.lean#L51)

## [M199](proofs/M199_SweepCut.lean)　用平移后的平方和控制割大小，最小合格阈值满足完整移出条件。

- theorem [sides](proofs/M199_SweepCut.lean#L8)
- theorem [first](proofs/M199_SweepCut.lean#L53)

## [M200](proofs/M200_Projected.lean)　把实际符号投影、正负侧选择与并集掩码接到 M195 的移出分支。

- theorem [heavier](proofs/M200_Projected.lean#L11)
- theorem [sq](proofs/M200_Projected.lean#L23)
- theorem [projectedEnergy](proofs/M200_Projected.lean#L30)
- theorem [remove](proofs/M200_Projected.lean#L40)

## [M201](proofs/M201_Kernel.lean)　由度数和端口和证明同步平均的区间保持、线性及逐割流出界。

- theorem [step](proofs/M201_Kernel.lean#L12)
- theorem [lower](proofs/M201_Kernel.lean#L18)
- theorem [linear](proofs/M201_Kernel.lean#L33)
- theorem [unit](proofs/M201_Kernel.lean#L56)
- theorem [crossing](proofs/M201_Kernel.lean#L67)

## [M202](proofs/M202_Replay.lean)　按每轮真实活点集诱导子图，重放任意平均历史并累计割的净流出量。

- theorem [restrict](proofs/M202_Replay.lean#L12)
- theorem [project](proofs/M202_Replay.lean#L35)
- theorem [walk](proofs/M202_Replay.lean#L44)

## [M203](proofs/M203_Centered.lean)　中心化和线性组合交换，重放符号等式与子矩阵方差界。

- theorem [total](proofs/M203_Centered.lean#L13)
- theorem [combine](proofs/M203_Centered.lean#L21)
- theorem [signs](proofs/M203_Centered.lean#L29)
- theorem [rectangle](proofs/M203_Centered.lean#L38)

## [M204](proofs/M204_EscapeMass.lean)　由真实平均历史的低势推出含已移出点边界的原图割下界。

- theorem [escaped](proofs/M204_EscapeMass.lean#L9)
- theorem [original](proofs/M204_EscapeMass.lean#L35)

## [M205](proofs/M205_OuterPorts.lean)　按原始多重边构造剪后子图，计算丢失端口和内外割分解。

- theorem [degree](proofs/M205_OuterPorts.lean#L13)
- theorem [inner](proofs/M205_OuterPorts.lean#L45)
- theorem [ports](proofs/M205_OuterPorts.lean#L51)
- theorem [split](proofs/M205_OuterPorts.lean#L70)

## [M206](proofs/M206_CoreExpansion.lean)　给定静止点高，直接从低势推出最终输出块的扩展率以及反向错误条件。

- theorem [output](proofs/M206_CoreExpansion.lean#L10)
- theorem [fault](proofs/M206_CoreExpansion.lean#L30)

## [M207](proofs/M207_ActiveRows.lean)　诱导图平均与中心化交换，移出后重新中心化及势单调。

- theorem [ends](proofs/M207_ActiveRows.lean#L10)
- theorem [unchanged](proofs/M207_ActiveRows.lean#L15)
- theorem [commute](proofs/M207_ActiveRows.lean#L21)
- theorem [average](proofs/M207_ActiveRows.lean#L45)
- theorem [after](proofs/M207_ActiveRows.lean#L51)
- theorem [monotone](proofs/M207_ActiveRows.lean#L59)

## [M208](proofs/M208_Evolve.lean)　从历史、活点和实际符号确定两分支的状态转移，构造 M190 单轮记录。

- theorem [length](proofs/M208_Evolve.lean#L25)
- theorem [take](proofs/M208_Evolve.lean#L29)
- theorem [decision](proofs/M208_Evolve.lean#L61)
- theorem [down](proofs/M208_Evolve.lean#L74)

## [M209](proofs/M209_NodeLaw.lean)　静态结点的递归错误概率定义、低势排错、检查概率和初始势。

- theorem [safe](proofs/M209_NodeLaw.lean#L23)
- theorem [prob](proofs/M209_NodeLaw.lean#L29)
- theorem [seed](proofs/M209_NodeLaw.lean#L61)

## [M210](proofs/M210_NodeBound.lean)　从图上的递归概率构造 M191 风险上界与 M192 收费记录，保留拒绝分支。

- theorem [cover](proofs/M210_NodeBound.lean#L9)
- theorem [charge](proofs/M210_NodeBound.lean#L65)
- theorem [node](proofs/M210_NodeBound.lean#L72)

## [M211](proofs/M211_CutChange.lean)　逐边证明移出集合前后的边界变化，单轮保留量和累计割宽。

- theorem [orig](proofs/M211_CutChange.lean#L12)
- theorem [current](proofs/M211_CutChange.lean#L20)
- theorem [change](proofs/M211_CutChange.lean#L29)
- theorem [start](proofs/M211_CutChange.lean#L44)
- theorem [keep](proofs/M211_CutChange.lean#L47)

## [M212](proofs/M212_Trims.lean)　从实际剪掉的高度带序列推出外边界不增与留存过半，无需初图扩展。

- theorem [account](proofs/M212_Trims.lean#L19)
- theorem [large](proofs/M212_Trims.lean#L35)

## [M213](proofs/M213_Split.lean)　可达活点集的边界和大小不变量，分割与修剪两类递归的收费。

- theorem [invariant](proofs/M213_Split.lean#L17)
- theorem [bill](proofs/M213_Split.lean#L32)
- theorem [recurse](proofs/M213_Split.lean#L43)
- theorem [output](proofs/M213_Split.lean#L54)

## [M214](proofs/M214_Recursion.lean)　通过较小侧计费界定递归树总切边与结点规模和。

- theorem [cost](proofs/M214_Recursion.lean#L16)
- theorem [total](proofs/M214_Recursion.lean#L63)

## [M215](proofs/M215_StaticNode.lean)　代入精确版参数得到单结点错误界，连接分割和输出两类递归。

- theorem [range](proofs/M215_StaticNode.lean#L12)
- theorem [bound](proofs/M215_StaticNode.lean#L17)
- theorem [fork](proofs/M215_StaticNode.lean#L41)
- theorem [emit](proofs/M215_StaticNode.lean#L63)

## [M216](proofs/M216_ParentCuts.lean)　从森林父指针和原边编号推出基本割指示函数在各树边上的精确取值。

- theorem [unique](proofs/M216_ParentCuts.lean#L22)
- theorem [slot](proofs/M216_ParentCuts.lean#L39)
- theorem [identity](proofs/M216_ParentCuts.lean#L48)
- theorem [fundamental](proofs/M216_ParentCuts.lean#L66)
- theorem [off](proofs/M216_ParentCuts.lean#L70)
- theorem [traverse](proofs/M216_ParentCuts.lean#L75)

## [M217](proofs/M217_Star.lean)　分区前的关联质量、分区后内部质量和按最早端点支付的割宽。

- theorem [nonneg](proofs/M217_Star.lean#L45)
- theorem [mass](proofs/M217_Star.lean#L51)
- theorem [all](proofs/M217_Star.lean#L54)
- theorem [sumParts](proofs/M217_Star.lean#L60)
- theorem [sub](proofs/M217_Star.lean#L67)
- theorem [first](proofs/M217_Star.lean#L87)
- theorem [total](proofs/M217_Star.lean#L92)

## [M218](proofs/M218_Predecessors.lean)　从带顺序的锥前驱与子图可行距离推出半径收缩，允许零长约化弧。

- theorem [trace](proofs/M218_Predecessors.lean#L25)
- theorem [central](proofs/M218_Predecessors.lean#L65)
- theorem [centerBound](proofs/M218_Predecessors.lean#L70)
- theorem [bounds](proofs/M218_Predecessors.lean#L75)

## [M219](proofs/M219_Stitch.lean)　用真实桥边和子树行走拼出逐点路径及经过中心的两端行走。

- theorem [single](proofs/M219_Stitch.lean#L15)
- theorem [extend](proofs/M219_Stitch.lean#L21)
- theorem [through](proofs/M219_Stitch.lean#L54)

## [M220](proofs/M220_FirstSplit.lean)　每条原边在首次分开的结点付费，未分开的边沿唯一子问题递归。

- theorem [within](proofs/M220_FirstSplit.lean#L15)
- theorem [pay](proofs/M220_FirstSplit.lean#L24)
- theorem [combine](proofs/M220_FirstSplit.lean#L39)

## [M221](proofs/M221_PartitionRow.lean)　递归构造 M161 所需的树上行走，证明全行费用上界。

- theorem [assemble](proofs/M221_PartitionRow.lean#L27)
- theorem [recur](proofs/M221_PartitionRow.lean#L45)
- theorem [row](proofs/M221_PartitionRow.lean#L82)

## [M222](proofs/M222_RootScale.lean)　由紧前驱的顺序、容量比与点数推出初始半径和深度余量。

- theorem [radius](proofs/M222_RootScale.lean#L18)
- theorem [contract](proofs/M222_RootScale.lean#L35)
- theorem [room](proofs/M222_RootScale.lean#L39)

## [M223](proofs/M223_BallPrefix.lean)　中心球内的前驱记录与剩余图上桥的存在条件。

- theorem [positive](proofs/M223_BallPrefix.lean#L8)
- theorem [distances](proofs/M223_BallPrefix.lean#L14)
- theorem [frontier](proofs/M223_BallPrefix.lean#L46)

## [M224](proofs/M224_Intervals.lean)　用端点入球时刻证明中心面积和任意一档的末球面积上界。

- theorem [span](proofs/M224_Intervals.lean#L29)
- theorem [center](proofs/M224_Intervals.lean#L45)
- theorem [bucket](proofs/M224_Intervals.lean#L55)

## [M225](proofs/M225_RankedStop.lean)　用有限刻度上的分组宽度推出中心和锥各有合格的停止刻度。

- theorem [cover](proofs/M225_RankedStop.lean#L14)
- theorem [center](proofs/M225_RankedStop.lean#L37)
- theorem [cone](proofs/M225_RankedStop.lean#L46)

## [M226](proofs/M226_Bins.lean)　按整数对数给质量档分组并推出实际的分档停止式。

- theorem [order](proofs/M226_Bins.lean#L11)
- theorem [charge](proofs/M226_Bins.lean#L17)
- theorem [undo](proofs/M226_Bins.lean#L34)
- theorem [stop](proofs/M226_Bins.lean#L39)

## [M227](proofs/M227_ConeRecord.lean)　从各结点的前驱、分区、桥、停止比较和质量档生成递归行记录。

- theorem [small](proofs/M227_ConeRecord.lean#L34)
- theorem [ranks](proofs/M227_ConeRecord.lean#L38)
- theorem [convert](proofs/M227_ConeRecord.lean#L65)

## [M228](proofs/M228_CertifiedRow.lean)　从根记录推出基本割负载、截断行界和例外数上界。

- theorem [certify](proofs/M228_CertifiedRow.lean#L28)
- theorem [exceptions](proofs/M228_CertifiedRow.lean#L44)
- theorem [account](proofs/M228_CertifiedRow.lean#L51)

## [M229](proofs/M229_FamilyBill.lean)　从逐轮记录和向上取整更新推出保留边的均匀抽样期望费用。

- theorem [uniform](proofs/M229_FamilyBill.lean#L66)

## [M230](proofs/M230_Postorder.lean)　由最近公共祖先的子树判据和后序差分等式推出基本割负载。

- theorem [gather](proofs/M230_Postorder.lean#L13)
- theorem [subtotal](proofs/M230_Postorder.lean#L20)
- theorem [load](proofs/M230_Postorder.lean#L39)

## [M231](proofs/M231_Install.lean)　把重定根后森林的安装费用按边重排，构造 M147 的抽轮步骤，另覆盖空边表。

- theorem [reindex](proofs/M231_Install.lean#L10)
- theorem [coin](proofs/M231_Install.lean#L37)
- theorem [empty](proofs/M231_Install.lean#L62)

## [M232](proofs/M232_Drift.lean)　按同一原边编号比较删边、换根与单边势差变化前后的森林总变差。

- theorem [decrease](proofs/M232_Drift.lean#L12)
- theorem [step](proofs/M232_Drift.lean#L35)
- theorem [bound](proofs/M232_Drift.lean#L69)

## [M233](proofs/M233_StableLayer.lean)　从真实改动保护、静态路径极值与势差历史构造 M146 的一层前缀。

- theorem [local_test](proofs/M233_StableLayer.lean#L23)
- theorem [prefix_step](proofs/M233_StableLayer.lean#L45)
- theorem [isolated](proofs/M233_StableLayer.lean#L72)

## [M234](proofs/M234_OneCut.lean)　从局部子树割及层内恒定的移势得到单边漂移，按日期合并各层预算。

- theorem [free](proofs/M234_OneCut.lean#L12)
- theorem [local_move](proofs/M234_OneCut.lean#L23)
- theorem [budget](proofs/M234_OneCut.lean#L48)

## [M235](proofs/M235_Credit.lean)　升级硬币两侧的费用恒等式、自建分支的条件均价与逐个中间状态的非负性。

- theorem [ge](proofs/M235_Credit.lean#L15)
- theorem [positive](proofs/M235_Credit.lean#L17)
- theorem [split](proofs/M235_Credit.lean#L23)
- theorem [pick_pos](proofs/M235_Credit.lean#L30)
- theorem [relax](proofs/M235_Credit.lean#L40)
- theorem [nonneg](proofs/M235_Credit.lean#L47)
- theorem [sample](proofs/M235_Credit.lean#L55)

## [M236](proofs/M236_Reserve.lean)　按尚待恢复的层数预留费用，逐步支付升级、抽轮、恢复、超窗和越界。

- theorem [ready](proofs/M236_Reserve.lean#L17)
- theorem [mono](proofs/M236_Reserve.lean#L20)
- theorem [pop](proofs/M236_Reserve.lean#L26)
- theorem [push](proofs/M236_Reserve.lean#L39)
- theorem [redraw](proofs/M236_Reserve.lean#L50)
- theorem [cancel](proofs/M236_Reserve.lean#L59)
- theorem [overflow](proofs/M236_Reserve.lean#L69)
- theorem [escape](proofs/M236_Reserve.lean#L74)

## [M237](proofs/M237_Fresh.lean)　从分档树族和实际保留森林推出自建均价，核对初始硬币与计数翻倍。

- theorem [empty](proofs/M237_Fresh.lean#L14)
- theorem [ranked](proofs/M237_Fresh.lean#L20)
- theorem [small](proofs/M237_Fresh.lean#L45)
- theorem [counter](proofs/M237_Fresh.lean#L55)

## [M238](proofs/M238_Phase.lean)　阶段开始、普通重装、无候选、强制升级和结束等确定性转移的局部费用界。

- theorem [nonneg](proofs/M238_Phase.lean#L24)
- theorem [change](proofs/M238_Phase.lean#L52)

## [M239](proofs/M239_Accounts.lean)　在同一状态中记录阶段、静态调用、剩余步、各层时间块和报告数。

- theorem [cash](proofs/M239_Accounts.lean#L39)
- theorem [baseline](proofs/M239_Accounts.lean#L44)
- theorem [damage](proofs/M239_Accounts.lean#L50)
- theorem [open_score](proofs/M239_Accounts.lean#L59)
- theorem [shift](proofs/M239_Accounts.lean#L66)
- theorem [step](proofs/M239_Accounts.lean#L74)
- theorem [read](proofs/M239_Accounts.lean#L78)

## [M240](proofs/M240_LocalDraw.lean)　升级、自建、静态出错及时间块平移的四种条件期望不等式。

- theorem [linear](proofs/M240_LocalDraw.lean#L9)
- theorem [coin](proofs/M240_LocalDraw.lean#L31)
- theorem [sample](proofs/M240_LocalDraw.lean#L39)
- theorem [static](proofs/M240_LocalDraw.lean#L48)
- theorem [close](proofs/M240_LocalDraw.lean#L64)

## [M241](proofs/M241_Experiment.lean)　从首错前工作和末端覆盖给同一叶的工作量与超时重试联合定价。

- theorem [mono](proofs/M241_Experiment.lean#L26)
- theorem [center](proofs/M241_Experiment.lean#L34)
- theorem [recover](proofs/M241_Experiment.lean#L48)
- theorem [charged](proofs/M241_Experiment.lean#L61)
- theorem [good](proofs/M241_Experiment.lean#L73)
- theorem [bad](proofs/M241_Experiment.lean#L76)

## [M242](proofs/M242_Execution.lean)　在单一执行树上按事件归纳，同时控制工作量与重试，无需分别给出边际历史。

- theorem [coupled](proofs/M242_Execution.lean#L46)

## [M243](proofs/M243_Fibers.lean)　用单坐标交换给有限均匀扰动的坏集合计数。

- theorem [twice](proofs/M243_Fibers.lean#L14)
- theorem [bit_pos](proofs/M243_Fibers.lean#L21)
- theorem [fiber](proofs/M243_Fibers.lean#L23)
- theorem [union](proofs/M243_Fibers.lean#L47)

## [M244](proofs/M244_Isolation.lean)　对每条弧固定其余费用，证明正用与不用并列至多对应一个费用值。

- theorem [support](proofs/M244_Isolation.lean#L18)
- theorem [delta](proofs/M244_Isolation.lean#L36)
- theorem [order](proofs/M244_Isolation.lean#L46)
- theorem [bound](proofs/M244_Isolation.lean#L57)

## [M245](proofs/M245_TransportTie.lean)　在非负实数转运可行域沿等价方向走至零坐标，推出隔离后的最优解至多一个。

- theorem [along](proofs/M245_TransportTie.lean#L13)
- theorem [edge](proofs/M245_TransportTie.lean#L30)
- theorem [different](proofs/M245_TransportTie.lean#L54)
- theorem [unique](proofs/M245_TransportTie.lean#L70)

## [M246](proofs/M246_OneTree.lean)　在统一扰动空间上平均同一执行树的工作与重试，允许后续历史依赖完整扰动。

- theorem [integrate](proofs/M246_OneTree.lean#L8)
- theorem [average_le](proofs/M246_OneTree.lean#L18)
- theorem [solve](proofs/M246_OneTree.lean#L29)
- theorem [trial](proofs/M246_OneTree.lean#L42)

## [M247](proofs/M247_SingleTrial.lean)　代入显式时限与错误预算，推出统一执行记录下单次尝试的期望工作和重试界。

- theorem [rare](proofs/M247_SingleTrial.lean#L52)
- theorem [finish](proofs/M247_SingleTrial.lean#L63)
- theorem [once](proofs/M247_SingleTrial.lean#L70)

## [M248](proofs/M248_Cutoff.lean)　对同一叶上的拒绝和外部中断联合计费，足够长的单档失败率至多八分之三。

- theorem [pointwise](proofs/M248_Cutoff.lean#L10)
- theorem [truncated](proofs/M248_Cutoff.lean#L23)
- theorem [group](proofs/M248_Cutoff.lean#L37)

## [M249](proofs/M249_FlatLaw.lean)　有限分布按依赖分支展平，保留不同索引与不同后继。

- theorem [sum](proofs/M249_FlatLaw.lean#L16)
- theorem [point](proofs/M249_FlatLaw.lean#L24)
- theorem [mass](proofs/M249_FlatLaw.lean#L32)
- theorem [nested](proofs/M249_FlatLaw.lean#L40)

## [M250](proofs/M250_Used.lean)　仅给实际使用的坏结果记错，从独立边币构造静态块的执行分支。

- theorem [call](proofs/M250_Used.lean#L13)
- theorem [prob](proofs/M250_Used.lean#L34)
- theorem [edges](proofs/M250_Used.lean#L39)

## [M251](proofs/M251_ProbeLaw.lean)　由完整独立符号向量构造检查分布及接受和拒绝两项期望。

- theorem [average](proofs/M251_ProbeLaw.lean#L12)
- theorem [success](proofs/M251_ProbeLaw.lean#L22)
- theorem [mixture](proofs/M251_ProbeLaw.lean#L45)

## [M252](proofs/M252_NodeTape.lean)　从图上平均历史和停止规则生成有限结点分布，证明坏结果均值等于 M209 风险。

- theorem [bit](proofs/M252_NodeTape.lean#L29)
- theorem [exact_risk](proofs/M252_NodeTape.lean#L37)

## [M253](proofs/M253_NodeCall.lean)　将分解结点的实际符号分布按显式参数接入同一执行树。

- theorem [item](proofs/M253_NodeCall.lean#L11)
- theorem [attach](proofs/M253_NodeCall.lean#L34)

## [M254](proofs/M254_SpanCut.lean)　从唯一最优性排除支撑内的非零环流，用删边后能实现的散度定义基本割。

- theorem [extNet](proofs/M254_SpanCut.lean#L13)
- theorem [rigid](proofs/M254_SpanCut.lean#L23)
- theorem [step](proofs/M254_SpanCut.lean#L70)
- theorem [cut](proofs/M254_SpanCut.lean#L88)

## [M255](proofs/M255_CutBasis.lean)　由非空真子集失衡推出连通性，按基本割构造任意零和供需的树流和任意费用的树势。

- theorem [restrictSum](proofs/M255_CutBasis.lean#L19)
- theorem [tight](proofs/M255_CutBasis.lean#L52)
- theorem [integrate](proofs/M255_CutBasis.lean#L62)
- theorem [flow](proofs/M255_CutBasis.lean#L71)
- theorem [recover](proofs/M255_CutBasis.lean#L93)

## [M256](proofs/M256_Exchange.lean)　由基本割构造单位环流，推出无并列条件下整数费用的非树边间隔。

- theorem [value](proofs/M256_Exchange.lean#L15)
- theorem [small](proofs/M256_Exchange.lean#L22)
- theorem [error](proofs/M256_Exchange.lean#L27)
- theorem [integer](proofs/M256_Exchange.lean#L39)
- theorem [gap](proofs/M256_Exchange.lean#L48)

## [M257](proofs/M257_Scan.lean)　由末倍率误差与违反量直接识别最优支撑，使用 M244 同一个并列事件。

- theorem [account](proofs/M257_Scan.lean#L16)
- theorem [debt](proofs/M257_Scan.lean#L35)
- theorem [exactSet](proofs/M257_Scan.lean#L45)

## [M258](proofs/M258_Prior.lean)　用全部弧数界定扰动对每个基本环的影响，推出原费用的对偶可行性和最优性。

- theorem [bound](proofs/M258_Prior.lean#L11)
- theorem [remove](proofs/M258_Prior.lean#L29)
- theorem [dual](proofs/M258_Prior.lean#L50)
- theorem [best](proofs/M258_Prior.lean#L55)

## [M259](proofs/M259_Demand.lean)　从中心供需扰动恢复原供需，推出正树边流量下界和还原后非负整数性。

- theorem [subset](proofs/M259_Demand.lean#L14)
- theorem [sep](proofs/M259_Demand.lean#L33)
- theorem [unshift](proofs/M259_Demand.lean#L48)

## [M260](proofs/M260_Decode.lean)　由实际扰动和末轮松弛推出扫描边集上原供需解的唯一性、整数性和全局最优性。

- theorem [determined](proofs/M260_Decode.lean#L17)
- theorem [lexSize](proofs/M260_Decode.lean#L31)
- theorem [decode](proofs/M260_Decode.lean#L42)

## [M261](proofs/M261_Endpoint.lean)　从末阶段目标、对数和与负松弛界导出恢复预算，另证阶段步数帽的算术。

- theorem [total](proofs/M261_Endpoint.lean#L22)
- theorem [steps](proofs/M261_Endpoint.lean#L63)

## [M262](proofs/M262_Normal.lean)　将未超时的拒绝归因于转运解码失败时，推出 M247 的正常叶证明。

- theorem [finish](proofs/M262_Normal.lean#L22)

## [M263](proofs/M263_EditSet.lean)　按投影前后可见编号计算撤添费用，用单值归属限制外删，用净差守恒限制发布数。

- theorem [charge](proofs/M263_EditSet.lean#L11)
- theorem [single](proofs/M263_EditSet.lean#L24)
- theorem [released](proofs/M263_EditSet.lean#L36)
- theorem [flux](proofs/M263_EditSet.lean#L43)
- theorem [conservation](proofs/M263_EditSet.lean#L51)

## [M264](proofs/M264_Publication.lean)　对保留旧表和刷新整表两种集合转移构造 M152 的缓冲前缀。

- theorem [reserve](proofs/M264_Publication.lean#L17)
- theorem [next](proofs/M264_Publication.lean#L31)
- theorem [trace](proofs/M264_Publication.lean#L63)

## [M265](proofs/M265_TableLog.lean)　由逐批通知和释放记录构造单次森林安装的 Install，推出发布和扫描费用。

- theorem [split](proofs/M265_TableLog.lean#L17)
- theorem [owner](proofs/M265_TableLog.lean#L20)
- theorem [arrivals](proofs/M265_TableLog.lean#L25)
- theorem [billed](proofs/M265_TableLog.lean#L51)

## [M266](proofs/M266_Epoch.lean)　从输入编号的存活区间和两次换根减半推出每次安装的投影编辑和探访量。

- theorem [born](proofs/M266_Epoch.lean#L33)
- theorem [cap](proofs/M266_Epoch.lean#L62)
- theorem [project](proofs/M266_Epoch.lean#L65)
- theorem [touch](proofs/M266_Epoch.lean#L79)

## [M267](proofs/M267_Channel.lean)　由父子批次的单射与前后编号匹配，证明接收的全部编辑可由父层净发布支付。

- theorem [view](proofs/M267_Channel.lean#L18)
- theorem [route](proofs/M267_Channel.lean#L56)

## [M268](proofs/M268_RowCost.lean)　合并每层所有安装的实际投影、传出、探访和扫描记录，构造 M153 的 Layer。

- theorem [budget](proofs/M268_RowCost.lean#L13)
- theorem [switch](proofs/M268_RowCost.lean#L17)
- theorem [probes](proofs/M268_RowCost.lean#L22)
- theorem [cost](proofs/M268_RowCost.lean#L39)

## [M269](proofs/M269_Stack.lean)　用相邻层发布映射和 M187 窗口记录构造 M188 的 Plan，额外覆盖换根端口探访。

- theorem [matchRow](proofs/M269_Stack.lean#L31)
- theorem [incidents](proofs/M269_Stack.lean#L52)
- theorem [total](proofs/M269_Stack.lean#L65)

## [M270](proofs/M270_PortCounts.lean)　按退出点的固定关联行计外删、清行和释放，预算退点按两个端口计费。

- theorem [degree](proofs/M270_PortCounts.lean#L10)
- theorem [volume](proofs/M270_PortCounts.lean#L17)
- theorem [twice](proofs/M270_PortCounts.lean#L22)
- theorem [forced](proofs/M270_PortCounts.lean#L42)
- theorem [actual](proofs/M270_PortCounts.lean#L54)
- theorem [moved](proofs/M270_PortCounts.lean#L60)

## [M271](proofs/M271_BlockLog.lean)　把静态误差、清行顺序、实际删除集合和点高轨迹接到块的退出与扫描总界。

- theorem [rare](proofs/M271_BlockLog.lean#L53)
- theorem [erasedCount](proofs/M271_BlockLog.lean#L70)
- theorem [rowsBill](proofs/M271_BlockLog.lean#L97)
- theorem [prune](proofs/M271_BlockLog.lean#L100)
- theorem [scansBill](proofs/M271_BlockLog.lean#L108)

## [M272](proofs/M272_Ownership.lean)　按时间和边编号匹配块的外删与退回，用双射导出 M265 的块账及整表剪枝费用。

- theorem [tally](proofs/M272_Ownership.lean#L18)
- theorem [deleted](proofs/M272_Ownership.lean#L33)
- theorem [released](proofs/M272_Ownership.lean#L38)
- theorem [total](proofs/M272_Ownership.lean#L48)
- theorem [retired](proofs/M272_Ownership.lean#L52)
- theorem [internal](proofs/M272_Ownership.lean#L57)
- theorem [height](proofs/M272_Ownership.lean#L64)

## [M273](proofs/M273_TableWork.lean)　从每份块记录推出整链剪枝、投影、扫描费用，额外单价只乘一次。

- theorem [perInstall](proofs/M273_TableWork.lean#L13)
- theorem [extras](proofs/M273_TableWork.lean#L36)
- theorem [full](proofs/M273_TableWork.lean#L50)

## [M274](proofs/M274_TopFeed.lean)　把顶层输入寿命的撤旧添新分别单射到当次真实缓存修改。

- theorem [half](proofs/M274_TopFeed.lean#L19)
- theorem [both](proofs/M274_TopFeed.lean#L31)
- theorem [bound](proofs/M274_TopFeed.lean#L42)

## [M275](proofs/M275_Transmit.lean)　从顶层映射、跨层发布、窗口、实际块及原子单价构造 M189 的 Charges。

- theorem [covered](proofs/M275_Transmit.lean#L47)
- theorem [transmit](proofs/M275_Transmit.lean#L75)
- theorem [fixedBill](proofs/M275_Transmit.lean#L96)

## [M276](proofs/M276_NormalBill.lean)　给定时限、分类与单价，将逐批表账和 M262 的转运恢复接到同一个正常叶。

- theorem [leaf](proofs/M276_NormalBill.lean#L26)

## [M277](proofs/M277_SampleCap.lean)　从全顺序好事件的单点行及实际独立币导出样本大小，单独核算全保留档。

- theorem [count](proofs/M277_SampleCap.lean#L12)
- theorem [cap](proofs/M277_SampleCap.lean#L25)
- theorem [all](proofs/M277_SampleCap.lean#L35)
- theorem [block](proofs/M277_SampleCap.lean#L44)

## [M278](proofs/M278_TableCap.lean)　由每轮副本与直接边数推导单缓冲容量的显式充分条件及稳定图规模。

- theorem [caps](proofs/M278_TableCap.lean#L27)
- theorem [buffer](proofs/M278_TableCap.lean#L38)
- theorem [raw](proofs/M278_TableCap.lean#L46)
- theorem [fit](proofs/M278_TableCap.lean#L52)

## [M279](proofs/M279_WeightBands.lean)　从稳定单点割、初始权重下界和二次幂重采样推导与深度无关的权重档数。

- theorem [one](proofs/M279_WeightBands.lean#L13)
- theorem [index](proofs/M279_WeightBands.lean#L24)
- theorem [count](proofs/M279_WeightBands.lean#L35)
- theorem [top](proofs/M279_WeightBands.lean#L46)
- theorem [promote](proofs/M279_WeightBands.lean#L63)

## [M280](proofs/M280_Packing.lean)　从档内减半和副本总量给出每次全建的轮数、静态表容量与根数上界。

- theorem [rounds](proofs/M280_Packing.lean#L14)
- theorem [total](proofs/M280_Packing.lean#L29)
- theorem [fit](proofs/M280_Packing.lean#L43)

## [M281](proofs/M281_Tangent.lean)　由截断对数的切线确定单弧增益，跨截断点时仍给出二次损失上界。

- theorem [gain](proofs/M281_Tangent.lean#L11)
- theorem [short](proofs/M281_Tangent.lean#L36)
- theorem [loss](proofs/M281_Tangent.lean#L53)
- theorem [arc](proofs/M281_Tangent.lean#L70)

## [M282](proofs/M282_StepGain.lean)　从每条弧的实际松弛变化、缓存误差、总运动量和通过的得分推出一步势增益。

- theorem [fromMotion](proofs/M282_StepGain.lean#L14)
- theorem [gain](proofs/M282_StepGain.lean#L33)

## [Repairs](proofs/Repairs.lean)　差距收缩及归纳、剪枝的零成本标量例、割比比较与分时高度关系。

- theorem [asym_gap_contraction](proofs/Repairs.lean#L7)
- theorem [geometric_gap](proofs/Repairs.lean#L18)
- theorem [pruning_premises_allow_zero](proofs/Repairs.lean#L30)
- theorem [broom_cut_lt_claim](proofs/Repairs.lean#L38)
- theorem [staggered_heights](proofs/Repairs.lean#L46)
