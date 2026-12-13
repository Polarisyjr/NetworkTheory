# 圣杯研究 · $O(m\,\mathrm{polylog}\,n)$ 精确最大流

[仓库入口](../README.md) · [路线图](../ROADMAP.md) · [复核说明](../reproduce.md)

**目标仍然开放。** 这里是 `research/low-slack` 分支上的全部探索：条件归约、受限模型里的正结果、针对具体算法变体的下界。每篇笔记开头写明了自己的结论等级和适用范围，引用时不要越过那个范围。[路线图](../ROADMAP.md)前半部分按时间给出了各条线的综述和换向理由。

## 按方向分组

**静态消元与全局筛选（流的情形）。** 把流问题写成光滑障碍路径后，困难在于提前找出大幅移动的弧。
[barrier_root_chain.md](barrier_root_chain.md) · [barrier_damping.md](barrier_damping.md) · [barrier_diagonal.md](barrier_diagonal.md) · [barrier_coupling.md](barrier_coupling.md) · [barrier_voltage.md](barrier_voltage.md) · [barrier_voltage_cases.md](barrier_voltage_cases.md) · [barrier_centered.md](barrier_centered.md) · [barrier_patches.md](barrier_patches.md) · [barrier_patch_rules.md](barrier_patch_rules.md) · [barrier_patch_grid.md](barrier_patch_grid.md) · [barrier_boundary.md](barrier_boundary.md) · [barrier_reflect.md](barrier_reflect.md) · [barrier_ports.md](barrier_ports.md) · [barrier_leverage.md](barrier_leverage.md) · [barrier_grid_gap.md](barrier_grid_gap.md)
顶点变量的情形已经闭合，单独放在 [ICML A](../icml_A_box_sdd_qp/README.md)。顺次选集的轮数上下界（原 `barrier_chain`、`barrier_fast_chain`、`barrier_true_tail`、`barrier_retries`）也已移到那里，合并成它的[限制一节](../icml_A_box_sdd_qp/selection_rounds.md)。

**随机分段二次障碍的全局路径。** 全程切换次数的期望为 $O(mP^{3/2})$，缺的是不扫描全图就定位下一次切换。路径本身的计数定理、有限精度版本、切换影响界、小影响反例和通用接口的条件下界（原 `random_curve`、`curve_events`、`curve_locality`、`curve_tail`、`curve_online`）已拆到[单独的目录](../note_random_flow_path/README.md)。这里留下的是围绕"怎样定位下一次切换"的各种尝试。
[curve_batches.md](curve_batches.md) · [curve_batch_bits.md](curve_batch_bits.md) · [curve_variation.md](curve_variation.md) · [curve_time.md](curve_time.md) · [curve_guard.md](curve_guard.md) · [curve_ranges.md](curve_ranges.md) · [curve_anchor.md](curve_anchor.md) · [curve_chords.md](curve_chords.md) · [curve_packets.md](curve_packets.md) · [curve_duplex.md](curve_duplex.md) · [curve_pair.md](curve_pair.md) · [curve_ladder.md](curve_ladder.md) · [curve_stream.md](curve_stream.md) · [curve_frame.md](curve_frame.md) · [curve_separator.md](curve_separator.md) · [curve_skew.md](curve_skew.md) · [curve_draw.md](curve_draw.md) · [curve_draw_barrier.md](curve_draw_barrier.md)

**共享游走的打包与单阈值最短路。** 已收束，重遇有向减边最短路的维护成本。
[walk_pack.md](walk_pack.md) · [walk_trees.md](walk_trees.md) · [walk_labels.md](walk_labels.md) · [walk_gap.md](walk_gap.md) · [walk_slots.md](walk_slots.md) · [walk_height.md](walk_height.md) · [walk_regions.md](walk_regions.md) · [walk_waves.md](walk_waves.md) · [walk_meet.md](walk_meet.md)

**组合式分割、收缩与合并。**
[pivot.md](pivot.md) · [pivot_examples.md](pivot_examples.md) · [hall_split.md](hall_split.md) · [hall_limits.md](hall_limits.md) · [budget_shore.md](budget_shore.md) · [budget_examples.md](budget_examples.md) · [local_reversal.md](local_reversal.md) · [shore.md](shore.md) · [scale_merge.md](scale_merge.md) · [scale_limits.md](scale_limits.md) · [reversal.md](reversal.md) · [cut_factors.md](cut_factors.md) · [cut_batches.md](cut_batches.md) · [cut_obstruction.md](cut_obstruction.md)

**失衡修复与随机轮数。**
[price_repair.md](price_repair.md) · [price_batch.md](price_batch.md) · [price_barrier.md](price_barrier.md) · [price_radius.md](price_radius.md) · [price_series.md](price_series.md) · [multi_price.md](multi_price.md) · [wide_guards.md](wide_guards.md)

**静态判别和归约。**
[light.md](light.md) · [direct.md](direct.md)

## 2026-12-13 并入的笔记

下面各组来自上游分支 `d89af28` 之后的提交和当天尚未提交的工作稿（见文末状态）。分组是按文件名和主题粗分的，每组的综述在[路线图](../ROADMAP.md)里按时间顺序给出。

**单套电导与固定权重。** 存在一套电导使电流路由有对数拥塞竞争比；存在一组固定障碍权重使中心路径很短。都是存在性结果，评估见[潜力评估](../POTENTIAL.md)第 2、8 条。
[curve_balance.md](curve_balance.md) · [curve_balance_path.md](curve_balance_path.md) · [curve_balance_stability.md](curve_balance_stability.md) · [curve_balance_fold.md](curve_balance_fold.md) · [curve_balance_ray.md](curve_balance_ray.md) · [curve_balance_ladder.md](curve_balance_ladder.md) · [curve_soft_balance.md](curve_soft_balance.md) · [curve_soft_ports.md](curve_soft_ports.md) · [curve_soft_scale.md](curve_soft_scale.md) · [curve_soft_turns.md](curve_soft_turns.md) · [curve_portal_balance.md](curve_portal_balance.md)

**逆的稀疏因子与终端图。** 逐行稀疏的逆因子、从因子或黑盒乘法恢复显式图、任选终端的近似 Schur 补图，以及乘积图和有符号情形的延伸。评估见[潜力评估](../POTENTIAL.md)第 5 条，另一个代理的审计在 `misc/p3_resolvent_audit`。
[curve_resolvent_frame.md](curve_resolvent_frame.md) · [curve_harmonic_records.md](curve_harmonic_records.md) · [curve_hidden_graph.md](curve_hidden_graph.md) · [curve_hidden_matvec.md](curve_hidden_matvec.md) · [curve_terminal_graph.md](curve_terminal_graph.md) · [curve_product_frame.md](curve_product_frame.md) · [curve_product_inverse.md](curve_product_inverse.md) · [curve_product_failures.md](curve_product_failures.md) · [curve_frame_lifts.md](curve_frame_lifts.md) · [curve_frame_bands.md](curve_frame_bands.md) · [curve_frame_execute.md](curve_frame_execute.md) · [curve_frame_mix.md](curve_frame_mix.md) · [curve_signed_block.md](curve_signed_block.md) · [curve_signed_fit.md](curve_signed_fit.md) · [curve_signed_mass.md](curve_signed_mass.md)

**改边后修树。** 评估见[潜力评估](../POTENTIAL.md)第 6 条。
[curve_tree_repair.md](curve_tree_repair.md) · [curve_tree_energy.md](curve_tree_energy.md) · [curve_forest_cycle.md](curve_forest_cycle.md)

**远场低秩表示。** 完整网格上的正结果、任意分区下的下界、按输入能量抽样。评估见[潜力评估](../POTENTIAL.md)第 10 条。
[curve_far.md](curve_far.md) · [curve_far_batch.md](curve_far_batch.md) · [curve_far_ground.md](curve_far_ground.md) · [curve_far_ports.md](curve_far_ports.md) · [curve_far_sample.md](curve_far_sample.md)

**环割表与短环分解的互推。** 评估见[潜力评估](../POTENTIAL.md)第 7 条。
[curve_catalog.md](curve_catalog.md) · [curve_verify.md](curve_verify.md) · [curve_bridge.md](curve_bridge.md) · [curve_bridge_reverse.md](curve_bridge_reverse.md) · [curve_one_bit.md](curve_one_bit.md)

**独立端点随机图上的短环打包。** 上一组归约剩下的目标：近线性时间在随机图上打包短环。这里是各种受限模型里的上下界，没有得到目标。
[curve_forest_pack.md](curve_forest_pack.md) · [curve_prefix_pack.md](curve_prefix_pack.md) · [curve_correlated.md](curve_correlated.md) · [curve_lookahead.md](curve_lookahead.md) · [curve_layered.md](curve_layered.md) · [curve_layered_messages.md](curve_layered_messages.md) · [curve_layered_dialogue.md](curve_layered_dialogue.md) · [curve_sieve.md](curve_sieve.md) · [curve_requests.md](curve_requests.md) · [curve_replay.md](curve_replay.md) · [curve_block_stream.md](curve_block_stream.md) · [curve_chrono.md](curve_chrono.md) · [curve_predict.md](curve_predict.md) · [curve_router.md](curve_router.md) · [curve_overlay.md](curve_overlay.md) · [curve_palette.md](curve_palette.md) · [curve_signal.md](curve_signal.md) · [curve_probes.md](curve_probes.md) · [curve_hessian.md](curve_hessian.md) · [curve_endpoint_rank.md](curve_endpoint_rank.md) · [curve_interval_norm.md](curve_interval_norm.md) · [curve_interval_rank.md](curve_interval_rank.md) · [curve_marks.md](curve_marks.md) · [curve_stagger.md](curve_stagger.md) · [curve_feature.md](curve_feature.md) · [curve_switch.md](curve_switch.md) · [curve_switch_tree.md](curve_switch_tree.md) · [curve_corridor.md](curve_corridor.md) · [curve_chord_switch.md](curve_chord_switch.md) · [curve_ring_batch.md](curve_ring_batch.md) · [curve_circle_walk.md](curve_circle_walk.md) · [curve_fold.md](curve_fold.md) · [curve_seam.md](curve_seam.md) · [curve_suffix.md](curve_suffix.md) · [curve_monochrome.md](curve_monochrome.md) · [curve_reuse.md](curve_reuse.md) · [curve_midpoint_bits.md](curve_midpoint_bits.md) · [curve_color_routes.md](curve_color_routes.md) · [curve_frontier.md](curve_frontier.md) · [curve_separated.md](curve_separated.md) · [curve_edge_load.md](curve_edge_load.md) · [curve_open_spectrum.md](curve_open_spectrum.md) · [curve_bit_batches.md](curve_bit_batches.md) · [curve_many_switches.md](curve_many_switches.md) · [curve_row_weight.md](curve_row_weight.md) · [curve_slot_probes.md](curve_slot_probes.md) · [curve_pair_index.md](curve_pair_index.md) · [curve_slot_span.md](curve_slot_span.md)

**网格上的抽样路由与换档。**
[curve_draw_rails.md](curve_draw_rails.md) · [curve_split.md](curve_split.md) · [curve_split_rails.md](curve_split_rails.md) · [curve_boxes.md](curve_boxes.md) · [curve_aspect.md](curve_aspect.md) · [curve_axes.md](curve_axes.md) · [curve_slices.md](curve_slices.md) · [curve_slices_updates.md](curve_slices_updates.md) · [curve_detours.md](curve_detours.md) · [curve_joint.md](curve_joint.md) · [curve_joint_slow.md](curve_joint_slow.md) · [curve_pivot.md](curve_pivot.md) · [curve_pivot_blocks.md](curve_pivot_blocks.md) · [curve_pivot_sweep.md](curve_pivot_sweep.md)

**割费用分摊与点序。** 评估见[潜力评估](../POTENTIAL.md)第 11 条，基准程序在 `misc/flow_order_bench`。
[flow_order.md](flow_order.md) · [flow_order_cost.md](flow_order_cost.md) · [flow_order_share.md](flow_order_share.md) · [flow_order_strip.md](flow_order_strip.md) · [flow_march.md](flow_march.md) · [flow_cut_groups.md](flow_cut_groups.md) · [flow_cut_lift.md](flow_cut_lift.md) · [flow_box_angle.md](flow_box_angle.md)

**其余。**
[curve_demand_sample.md](curve_demand_sample.md) · [curve_expander_cancel.md](curve_expander_cancel.md) · [curve_feedback.md](curve_feedback.md) · [curve_greedy_read.md](curve_greedy_read.md) · [curve_oblique.md](curve_oblique.md) · [curve_read_grid.md](curve_read_grid.md) · [curve_transport.md](curve_transport.md)

## 可以拆出去的独立结果

2026-12-13 把本目录过了一遍，按是否值得单独成文分档。前两项已经拆走。全库的排序见[潜力评估](../POTENTIAL.md)。

| 结果 | 去向 | 判断 |
|---|---|---|
| 顺次选集的轮数 $\widetilde\Theta(\delta\sqrt k)$，与全局筛选的分离 | 已并入 [ICML A](../icml_A_box_sdd_qp/selection_rounds.md) | 作为 A 的限制一节，不单独成文 |
| 随机分段二次流路径的折点计数、影响界、通用接口的 OMv 下界 | 已拆到 [note_random_flow_path](../note_random_flow_path/README.md) | 可写一篇短文，不给出更快的算法 |
| [cut_factors.md](cut_factors.md)　宽度 $w$ 的消元序加 $k$ 条额外弧的精确最大流 | 留在这里 | 可捡可不捡。对 $w$ 指数依赖，需与有界树宽流的已有工作逐项对比，原稿不主张首创性 |
| [walk_pack.md](walk_pack.md)　电路表示的游走族上的分数打包 | 留在这里 | 工具本身干净，但没有一般图上的电路构造可用，单独发缺应用 |
| `curve_anchor`、`curve_pair`、`curve_draw`、`curve_skew` 等条件归约 | 留在这里 | 都归约到一个尚未实现的动态抽样接口，接口的通用版本是 OMv 难的，做出来才有价值 |
| `walk_waves`、`scale_limits`、`price_barrier` 等下界 | 留在这里 | 每条只针对一个具体的算法变体 |
| `local_reversal`、`budget_shore`、`hall_split`、`pivot` | 留在这里 | 特定图族上的改进，没有一般保证 |
| 2026-12-13 并入的各组（单套电导、逆的稀疏因子、改边修树、短环互推、远场低秩、割费用分摊） | 留在这里 | 逐项判断和排序见[潜力评估](../POTENTIAL.md)。都还没有拆成单独目录 |

## 状态

本目录没有 Lean 证明。`checks/` 里一部分是有理数精确检查，一部分是需要 NumPy 的浮点诊断，后者的运行方式见[复核说明](../reproduce.md)。约定的试金石是单位容量三维网格子图。上游分支 `research/low-slack` 仍在更新。本目录目前对应它的提交 `7a23742`，外加 2026-12-13 从它的工作目录取的一份未提交文件快照（139 个新文件、6 个改动）。快照里的稿子是作者的在写版本，上游正式提交后以上游为准，同步方法见[仓库入口](../README.md)。
