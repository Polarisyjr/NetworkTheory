# 圣杯研究 · $O(m\,\mathrm{polylog}\,n)$ 精确最大流

[仓库入口](../README.md) · [路线图](../ROADMAP.md) · [复核说明](../reproduce.md)

**目标仍然开放。** 这里是 `research/low-slack` 分支上的全部探索：条件归约、受限模型里的正结果、针对具体算法变体的下界。每篇笔记开头写明了自己的结论等级和适用范围，引用时不要越过那个范围。[路线图](../ROADMAP.md)前半部分按时间给出了各条线的综述和换向理由。

## 按方向分组

**静态消元与全局筛选（流的情形）。** 把流问题写成光滑障碍路径后，困难在于提前找出大幅移动的弧。
[barrier_root_chain.md](barrier_root_chain.md) · [barrier_damping.md](barrier_damping.md) · [barrier_diagonal.md](barrier_diagonal.md) · [barrier_coupling.md](barrier_coupling.md) · [barrier_voltage.md](barrier_voltage.md) · [barrier_voltage_cases.md](barrier_voltage_cases.md) · [barrier_centered.md](barrier_centered.md) · [barrier_patches.md](barrier_patches.md) · [barrier_patch_rules.md](barrier_patch_rules.md) · [barrier_patch_grid.md](barrier_patch_grid.md) · [barrier_boundary.md](barrier_boundary.md) · [barrier_reflect.md](barrier_reflect.md) · [barrier_ports.md](barrier_ports.md) · [barrier_leverage.md](barrier_leverage.md) · [barrier_grid_gap.md](barrier_grid_gap.md)
顶点变量的情形已经闭合，单独放在 [paper_box_sdd_qp](../paper_box_sdd_qp/README.md)。顺次选集的轮数上下界（原 `barrier_chain`、`barrier_fast_chain`、`barrier_true_tail`、`barrier_retries`）也已移到那里，合并成它的[限制一节](../paper_box_sdd_qp/selection_rounds.md)。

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

**混合残差与例外弧。** 一轮内允许暂时失去守恒的混合残差方法、把少数大幅改权的弧单独保留、两个反例（容量作参考时的小响应、全一权重下的谱漂移）和一个森林分布引理。单套电导和固定权重的两个存在性定理已拆到 [note_single_conductance](../note_single_conductance/README.md)。
[curve_soft_balance.md](curve_soft_balance.md) · [curve_soft_ports.md](curve_soft_ports.md) · [curve_soft_scale.md](curve_soft_scale.md) · [curve_soft_turns.md](curve_soft_turns.md) · [curve_portal_balance.md](curve_portal_balance.md)

**逆的稀疏因子的延伸。** 主定理已拆到 [paper_inverse_frame](../paper_inverse_frame/README.md)，恢复显式图拆到 [paper_graph_recovery](../paper_graph_recovery/README.md)，投影的加性稀疏化拆到 [paper_terminal_operator](../paper_terminal_operator/README.md)。这里留下的是乘积图上的版本、事后指定改动边的近似投影，以及为最大流改权维护服务的几条条件结论。
[curve_product_frame.md](curve_product_frame.md) · [curve_product_inverse.md](curve_product_inverse.md) · [curve_product_failures.md](curve_product_failures.md) · [curve_frame_lifts.md](curve_frame_lifts.md) · [curve_frame_bands.md](curve_frame_bands.md) · [curve_frame_execute.md](curve_frame_execute.md) · [curve_frame_mix.md](curve_frame_mix.md) · [curve_signed_block.md](curve_signed_block.md)

**按真实能量收费的在线报告。** 点需求一侧和环流一侧各一篇。单批修树定理已拆到 [paper_tree_repair](../paper_tree_repair/README.md)。
[curve_tree_energy.md](curve_tree_energy.md) · [curve_forest_cycle.md](curve_forest_cycle.md)

**远场低秩表示。** 五篇全部拆到 [note_far_field_lower_bound](../note_far_field_lower_bound/README.md)。

**环割表。** 短环分解与随机图打包的双向归约已拆到 [note_cycle_reduction](../note_cycle_reduction/README.md)。这里留下环割表的存在性与验收，以及再归约到一位弱预测。
[curve_catalog.md](curve_catalog.md) · [curve_verify.md](curve_verify.md) · [curve_one_bit.md](curve_one_bit.md)

**独立端点随机图上的短环打包。** 上一组归约剩下的目标：近线性时间在随机图上打包短环。这里是各种受限模型里的上下界，没有得到目标。
[curve_forest_pack.md](curve_forest_pack.md) · [curve_prefix_pack.md](curve_prefix_pack.md) · [curve_correlated.md](curve_correlated.md) · [curve_lookahead.md](curve_lookahead.md) · [curve_layered.md](curve_layered.md) · [curve_layered_messages.md](curve_layered_messages.md) · [curve_layered_dialogue.md](curve_layered_dialogue.md) · [curve_sieve.md](curve_sieve.md) · [curve_requests.md](curve_requests.md) · [curve_replay.md](curve_replay.md) · [curve_block_stream.md](curve_block_stream.md) · [curve_chrono.md](curve_chrono.md) · [curve_predict.md](curve_predict.md) · [curve_router.md](curve_router.md) · [curve_overlay.md](curve_overlay.md) · [curve_palette.md](curve_palette.md) · [curve_signal.md](curve_signal.md) · [curve_probes.md](curve_probes.md) · [curve_hessian.md](curve_hessian.md) · [curve_endpoint_rank.md](curve_endpoint_rank.md) · [curve_interval_norm.md](curve_interval_norm.md) · [curve_interval_rank.md](curve_interval_rank.md) · [curve_marks.md](curve_marks.md) · [curve_stagger.md](curve_stagger.md) · [curve_feature.md](curve_feature.md) · [curve_switch.md](curve_switch.md) · [curve_switch_tree.md](curve_switch_tree.md) · [curve_corridor.md](curve_corridor.md) · [curve_chord_switch.md](curve_chord_switch.md) · [curve_ring_batch.md](curve_ring_batch.md) · [curve_circle_walk.md](curve_circle_walk.md) · [curve_fold.md](curve_fold.md) · [curve_seam.md](curve_seam.md) · [curve_suffix.md](curve_suffix.md) · [curve_monochrome.md](curve_monochrome.md) · [curve_reuse.md](curve_reuse.md) · [curve_midpoint_bits.md](curve_midpoint_bits.md) · [curve_color_routes.md](curve_color_routes.md) · [curve_frontier.md](curve_frontier.md) · [curve_separated.md](curve_separated.md) · [curve_edge_load.md](curve_edge_load.md) · [curve_open_spectrum.md](curve_open_spectrum.md) · [curve_bit_batches.md](curve_bit_batches.md) · [curve_many_switches.md](curve_many_switches.md) · [curve_row_weight.md](curve_row_weight.md) · [curve_slot_probes.md](curve_slot_probes.md) · [curve_pair_index.md](curve_pair_index.md) · [curve_slot_span.md](curve_slot_span.md)

**网格上的抽样路由与换档。**
[curve_draw_rails.md](curve_draw_rails.md) · [curve_split.md](curve_split.md) · [curve_split_rails.md](curve_split_rails.md) · [curve_boxes.md](curve_boxes.md) · [curve_aspect.md](curve_aspect.md) · [curve_axes.md](curve_axes.md) · [curve_slices.md](curve_slices.md) · [curve_slices_updates.md](curve_slices_updates.md) · [curve_detours.md](curve_detours.md) · [curve_joint.md](curve_joint.md) · [curve_joint_slow.md](curve_joint_slow.md) · [curve_pivot.md](curve_pivot.md) · [curve_pivot_blocks.md](curve_pivot_blocks.md) · [curve_pivot_sweep.md](curve_pivot_sweep.md)

**点序与割族的其他做法。** 前缀扫描和分摊定理已拆到 [paper_order_scan](../paper_order_scan/README.md)。这里留下逐点预算的行进法、容量平均分组和由越界流发现势差的方法。
[flow_march.md](flow_march.md) · [flow_cut_groups.md](flow_cut_groups.md) · [flow_cut_lift.md](flow_cut_lift.md) · [flow_box_angle.md](flow_box_angle.md)

**2026-12-14 并入、没有拆走的四篇。** 这一天并入的其余稿子都拆到了 [paper_resistance_basis](../paper_resistance_basis/README.md)、[paper_terminal_operator](../paper_terminal_operator/README.md)、[paper_resistance_transport](../paper_resistance_transport/README.md) 和 [paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md)。前三篇是电阻捷径图的早期版本，已被 `paper_inverse_frame` 里的 `curve_single_paths` 取代；第四篇只对乘积图成立。
[curve_resistance_paths.md](curve_resistance_paths.md) · [curve_price_paths.md](curve_price_paths.md) · [curve_schur_trees.md](curve_schur_trees.md) · [curve_cross_energy.md](curve_cross_energy.md)

**其余。**
[curve_demand_sample.md](curve_demand_sample.md) · [curve_expander_cancel.md](curve_expander_cancel.md) · [curve_feedback.md](curve_feedback.md) · [curve_greedy_read.md](curve_greedy_read.md) · [curve_oblique.md](curve_oblique.md) · [curve_read_grid.md](curve_read_grid.md) · [curve_transport.md](curve_transport.md)

## 可以拆出去的独立结果

2026-12-13 把本目录过了一遍，按是否值得单独成文分档。标"已拆到"的各项都有了自己的目录。全库的排序见[潜力评估](../POTENTIAL.md)。

| 结果 | 去向 | 判断 |
|---|---|---|
| 顺次选集的轮数 $\widetilde\Theta(\delta\sqrt k)$，与全局筛选的分离 | 已并入 [paper_box_sdd_qp](../paper_box_sdd_qp/selection_rounds.md) | 作为该文的限制一节，不单独成文 |
| 随机分段二次流路径的折点计数、影响界、通用接口的 OMv 下界 | 已拆到 [note_random_flow_path](../note_random_flow_path/README.md) | 可写一篇短文，不给出更快的算法 |
| [cut_factors.md](cut_factors.md)　宽度 $w$ 的消元序加 $k$ 条额外弧的精确最大流 | 留在这里 | 可捡可不捡。对 $w$ 指数依赖，需与有界树宽流的已有工作逐项对比，原稿不主张首创性 |
| [walk_pack.md](walk_pack.md)　电路表示的游走族上的分数打包 | 留在这里 | 工具本身干净，但没有一般图上的电路构造可用，单独发缺应用 |
| `curve_anchor`、`curve_pair`、`curve_draw`、`curve_skew` 等条件归约 | 留在这里 | 都归约到一个尚未实现的动态抽样接口，接口的通用版本是 OMv 难的，做出来才有价值 |
| `walk_waves`、`scale_limits`、`price_barrier` 等下界 | 留在这里 | 每条只针对一个具体的算法变体 |
| `local_reversal`、`budget_shore`、`hall_split`、`pivot` | 留在这里 | 特定图族上的改进，没有一般保证 |
| 单套电导的电流路由、固定权重的短中心路径 | 已拆到 [note_single_conductance](../note_single_conductance/README.md) | 短文候选，待彻底查重 |
| 拉普拉斯逆的逐行稀疏因子、电阻捷径图 | 已拆到 [paper_inverse_frame](../paper_inverse_frame/README.md) | 论文候选，依赖最浅，先核 |
| 从逆因子或黑盒乘法恢复显式图 | 已拆到 [paper_graph_recovery](../paper_graph_recovery/README.md) | 论文候选，可能并入终端算子一篇 |
| 反向访问分解、能量与运输费的公共坐标 | 已拆到 [paper_resistance_basis](../paper_resistance_basis/README.md) | 论文候选，依赖最浅，先核 |
| 事后任选终端的 $1\pm\epsilon$ 算子 | 已拆到 [paper_terminal_operator](../paper_terminal_operator/README.md) | 论文候选，上限最高、依赖最深 |
| 固定稀疏图上的能量与运输费送流 | 已拆到 [paper_resistance_transport](../paper_resistance_transport/README.md) | 论文候选，目前最弱 |
| 静态环表、切段递归、指数 $3/4$ 的最大流 | 已拆到 [paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md) | 论文候选，卖点是简单 |
| 改写一批边后只换少量树边 | 已拆到 [paper_tree_repair](../paper_tree_repair/README.md) | 论文候选，待逐行核对 |
| 短环分解与随机图短环打包的互推 | 已拆到 [note_cycle_reduction](../note_cycle_reduction/README.md) | 短文候选 |
| 分层低秩表示的下界 | 已拆到 [note_far_field_lower_bound](../note_far_field_lower_bound/README.md) | 短文候选 |
| 按点序一次扫描的对偶步 | 已拆到 [paper_order_scan](../paper_order_scan/README.md) | 论文候选，取决于对照实验 |

## 状态

本目录没有 Lean 证明。`checks/` 里一部分是有理数精确检查，一部分是需要 NumPy 的浮点诊断，后者的运行方式见[复核说明](../reproduce.md)。约定的试金石是单位容量三维网格子图。上游分支 `research/low-slack` 仍在更新。本目录目前对应它的提交 `7a23742`，外加从它的工作目录取的三份未提交文件快照（2026-12-13 一份、2026-12-14 两份，合计 286 个新文件）。快照里的稿子是作者的在写版本，上游正式提交后以上游为准，同步方法见[仓库入口](../README.md)。
