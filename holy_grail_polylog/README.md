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

## 可以拆出去的独立结果

2026-12-13 把本目录过了一遍，按是否值得单独成文分档。前两项已经拆走。

| 结果 | 去向 | 判断 |
|---|---|---|
| 顺次选集的轮数 $\widetilde\Theta(\delta\sqrt k)$，与全局筛选的分离 | 已并入 [ICML A](../icml_A_box_sdd_qp/selection_rounds.md) | 作为 A 的限制一节，不单独成文 |
| 随机分段二次流路径的折点计数、影响界、通用接口的 OMv 下界 | 已拆到 [note_random_flow_path](../note_random_flow_path/README.md) | 可写一篇短文，不给出更快的算法 |
| [cut_factors.md](cut_factors.md)　宽度 $w$ 的消元序加 $k$ 条额外弧的精确最大流 | 留在这里 | 可捡可不捡。对 $w$ 指数依赖，需与有界树宽流的已有工作逐项对比，原稿不主张首创性 |
| [walk_pack.md](walk_pack.md)　电路表示的游走族上的分数打包 | 留在这里 | 工具本身干净，但没有一般图上的电路构造可用，单独发缺应用 |
| `curve_anchor`、`curve_pair`、`curve_draw`、`curve_skew` 等条件归约 | 留在这里 | 都归约到一个尚未实现的动态抽样接口，接口的通用版本是 OMv 难的，做出来才有价值 |
| `walk_waves`、`scale_limits`、`price_barrier` 等下界 | 留在这里 | 每条只针对一个具体的算法变体 |
| `local_reversal`、`budget_shore`、`hall_split`、`pivot` | 留在这里 | 特定图族上的改进，没有一般保证 |

## 状态

本目录没有 Lean 证明。`checks/` 里一部分是有理数精确检查，一部分是需要 NumPy 的浮点诊断，后者的运行方式见[复核说明](../reproduce.md)。约定的试金石是单位容量三维网格子图。上游分支 `research/low-slack` 仍在更新，本目录目前对应它的提交 `d89af28`，同步方法见[仓库入口](../README.md)。
