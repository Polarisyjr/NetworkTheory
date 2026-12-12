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
- theorem [diameter](proofs/M107_Balls.lean#L13)
- theorem [excess](proofs/M107_Balls.lean#L19)
- theorem [round_cost](proofs/M107_Balls.lean#L24)

## [M108](proofs/M108_Game.lean)　有限自适应博弈中的逐层升级、后缀重置与越过顶层的概率界。

- theorem [bounds](proofs/M108_Game.lean#L30)
- theorem [fee_nonneg](proofs/M108_Game.lean#L40)
- theorem [average](proofs/M108_Game.lean#L54)
- theorem [cascade_bound](proofs/M108_Game.lean#L81)
- theorem [replace](proofs/M108_Game.lean#L133)
- theorem [adaptive](proofs/M108_Game.lean#L163)
- theorem [escape](proofs/M108_Game.lean#L177)

## [Repairs](proofs/Repairs.lean)　差距收缩及归纳、剪枝的零成本标量例、割比比较与分时高度关系。

- theorem [asym_gap_contraction](proofs/Repairs.lean#L7)
- theorem [geometric_gap](proofs/Repairs.lean#L18)
- theorem [pruning_premises_allow_zero](proofs/Repairs.lean#L30)
- theorem [broom_cut_lt_claim](proofs/Repairs.lean#L38)
- theorem [staggered_heights](proofs/Repairs.lean#L46)
