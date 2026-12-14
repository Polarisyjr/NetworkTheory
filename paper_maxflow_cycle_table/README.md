# 静态环表、切段递归与最大流 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 16、17 条） · [路线图](../ROADMAP.md)

**一句话。** 建一张对**所有**环流同时有效的静态简单环表；边一改，就把旧环在被删处切开，在一张小图上递归。这样得到任意自适应增删边下的近似最小比值环维护，不调用动态扩展图分解或外部动态结构。接上已发表的内点法框架，候选结论是一般有向图精确最大流的 $(m+n)\exp(O((\log N)^{3/4}(\log\log N)^{1/4}))$ 算法。

**定位。** 指数 $3/4$ 与已发表的最好随机结果（arXiv 2407.10830）同一量级，不如本仓库 [单链算法](../paper_maxflow_single_chain/README.md)的 $1/2$。卖点是数据结构简单得多，不是复杂度。这条线独立于逆因子那几个目录，也独立于单链算法。

**这条线已经收尾。** 作者在 2026-12-14 02:28 到 05:58 之间写了 26 篇，中途换过几次路线，最后一篇写明"精确最大流仍未达到多对数额外时间，本轮在这里收尾"。下面按路线分组。**能写成论文的是第一组**，其余三组是它的加强、替代和后续。

## 一　核心路线：静态表加切段（随机，指数 $3/4$）

- [curve_cycle_chain.md](curve_cycle_chain.md)　静态收缩链：每层一片低伸展森林加一张带拥塞界的稀疏子图。对任意事先固定的环流，抽一条链就能以常数概率控制分解总长。
- [curve_cube_cycles.md](curve_cube_cycles.md)　扩展块里用超立方体的四边形分解表示整个环流空间，把链的参数从 $\exp(O(p^{2/3}\log^{1/3}p))$ 改进到 $\exp(O(\sqrt{p\log p}))$。
- [curve_all_cycles.md](curve_all_cycles.md)　**同时覆盖的引理**：只要表覆盖 $n^3+m$ 个固定见证（最短路三角形和单边见证），就以多一个对数的代价覆盖所有环流。于是取对数条独立的链，梯度任意自适应改写都无需重抽样。
- [curve_broken_cycles.md](curve_broken_cycles.md)　**切段递归**：改边长当作删旧边加新边。当前图的任一环，把旧路段换成旧图里的树路，差额是旧图的环流，可由旧表分解；被删边上净流为零，可整体去掉；剩下的是一张大小为修改次数 $A$ 倍的小图上的同一问题。第 7 节是与具体静态构造无关的静态到动态推论。
- [curve_cycle_flow.md](curve_cycle_flow.md)　接内点法：对数目标差与小负幂障碍（Chen 等，arXiv 2203.00671），缓存误差，拼接节点的失效与清账，整数恢复。只做了最大流。
- [curve_sample_retire.md](curve_sample_retire.md)　推流记账的随机替代：每步按展开长度抽查少数原边并立即换版，不再限制单边的祖先数和拼接深度。把"方向算法"抽象成一个接口，给出从该接口到精确最大流的条件推论。
- [curve_cut_product.md](curve_cut_product.md)　**反例**：按切段规则，即使每层的静态表都很好，最佳比值也能逐层乘三，损失 $3^h$。所以这个框架的指数压不到多对数。

## 二　把静态表加强到多对数（确定性）

- [curve_short_local.md](curve_short_local.md)　带权环表归约到无权小直径图上的短环。
- [curve_nested_cubes.md](curve_nested_cubes.md)　嵌套删边集合上的整数填充：一般带权图的静态环表同时有多对数的单边负载和分解费用，整数环流用整数系数。确定性，建表 $N^3\cdot\mathrm{polylog}$。
- [curve_nested_online.md](curve_nested_online.md)　改用只分裂的分区，建表只需近线性次删边短路操作；调用外部的删边距离结构（arXiv 2402.18541）后是确定性 $N^{1+o(1)}$。
- [curve_linear_fill.md](curve_linear_fill.md)　固定的稀疏线性系数映射，即一范数算子范数为多对数的环流投影。
- [curve_permutation.md](curve_permutation.md)　与"两种次序下的区间和"问题等价。
- [curve_distance_flow.md](curve_distance_flow.md)　条件推论：唯一的外部动态结构是无向删边距离时，确定性精确最大流的时间为任意固定 $\epsilon$ 下的 $N^{1+\epsilon}$，或 $N^{1+o(1)}$。稿子写明没有改进已有指数。

## 三　全动态版本（多数只计改写量，不计时间）

- [curve_timed_fill.md](curve_timed_fill.md)、[curve_timed_router.md](curve_timed_router.md)、[curve_bucket_cover.md](curve_bucket_cover.md)　任意增删边下的短环表：负载、分解费用和记录改写量都是多对数；算上找路的时间是 $(N+q)N^{o(1)}$。
- [curve_time_steiner.md](curve_time_steiner.md)　一般带权图的全动态低拥塞捷径：伸长、负载和捷径编号的增撤量都是多对数。按编号计，未解决快速建造长路。
- [curve_forest_rope.md](curve_forest_rope.md)　动态森林上把树路精确拆成 $O(\log^2N)$ 个稳定编号。
- [curve_decremental_trees.md](curve_decremental_trees.md)、[curve_terminal_subgraph.md](curve_terminal_subgraph.md)、[curve_fragment_forest.md](curve_fragment_forest.md)、[curve_path_carve.md](curve_path_carve.md)　只删边图上的短距离森林、按终端数压缩短路的真实子图、从静态环表到全动态带权森林覆盖、长路相交时只保留少量原路片段。
- [curve_tier_hops.md](curve_tier_hops.md)、[curve_batch_mask.md](curve_batch_mask.md)、[curve_credit_cover.md](curve_credit_cover.md)　多轮压缩：实际找路的步数只付一次；去掉颜色数；任意长路的总伸长降到 $(\log N)^{o(1)}$，时间和负载仍是 $N^{o(1)}$。

## 四　替代的归约

- [curve_voltage.md](curve_voltage.md)　把梯度取整成循环群里的层号，比值环变成"从一个点的零层走到同一点的另一层"；只需两处无向森林覆盖，不用动态短环表，也不用对所有环流同时有效的分解。用已发表的动态森林结构（arXiv 2311.18295 定理 4.1）得到指数 $41/42$。若该接口能做到多对数的时间、伸长和负载，则得到 $N\cdot\mathrm{polylog}$；现在没有这样的结构。

## 各条路线的候选指数

| 路线 | 指数 | 额外前提 |
|---|---|---|
| 第一组（随机） | $3/4$ | 无 |
| 第二组加 `curve_distance_flow`（确定性） | $N^{1+\epsilon}$ 或 $N^{1+o(1)}$ | 无 |
| `curve_voltage` 加已发表的森林结构（确定性） | $41/42$ | 无 |
| `curve_tier_hops`（确定性） | $3/4$ | 假设距离结构的开销和伸长是多对数 |
| `curve_batch_mask`（确定性） | $2/3$ | 同上，这样的距离结构现在没有 |

没有一条超过已发表的结果，也都不如 [单链算法](../paper_maxflow_single_chain/README.md)的 $1/2$。

## 状态（2026-12-14）

- **重推过**：`curve_all_cycles.md` 第 2 节的见证引理，成立。
- **读过全文，没有逐行重推**：`curve_all_cycles.md`、`curve_broken_cycles.md`、`curve_distance_flow.md`。切段的关键等式（`curve_broken_cycles.md` 第 4 节）跟着读了一遍，没有看出问题。
- **读了一部分**：`curve_cycle_chain.md` 第 1–3 节；`curve_linear_fill.md` 大部分；`curve_cube_cycles.md`、`curve_cycle_flow.md`、`curve_nested_cubes.md`、`curve_nested_online.md`、`curve_voltage.md`、`curve_sample_retire.md`、`curve_credit_cover.md` 只读了定理陈述。
- **只看了摘要**：其余十三篇，包括第三组的大部分。
- **成文建议**：
  - 论文写第一组：主定理是自适应全动态比值环的数据结构，最大流作应用，卖点是简单。
  - 第二组可以作为一节，把静态表的参数换成多对数并给出确定性版本。
  - 第三组如果成立，是另一类结果（低改写量的动态结构），不要塞进同一篇。它"只数改写、不算时间"这一点必须在标题和摘要里说清楚。
  - 第四组是把困难重新表述：已发表的几乎线性算法本来就建在动态森林或动态比值环结构上。
- **最可能藏错的地方**：`curve_cycle_chain.md` 第 4 节静态稀疏子图的拥塞计数；`curve_cycle_flow.md` 第 4–5 节的懒惰记账与清账。
- **打折扣的地方**：复杂性挪到了静态表里，没有消失；是摊还界；只做了最大流，没做最小费用流。
- **查重**：没有做系统查重。已知两点：
  - 第二组的"线性环流投影"与多对数竞争比的一范数遗忘路由是同一件事，后者已有确定性近线性构造（Rozhoň、Grunau、Haeupler、Zuzic、Li，arXiv 2204.05874，基于低直径分解和稀疏邻域覆盖）。可能新的是"每条边只出现多对数次的显式环表"和整数系数。稿子没有引用这篇。这一条我只看了那篇论文摘要一级的信息。
  - 要对照 arXiv 2609.23852 和 arXiv 2311.18295，看它们是否已经用了类似的"静态表加切段"。
- **下一步**：逐行核对第一组的三篇（`curve_cycle_chain.md`、`curve_all_cycles.md`、`curve_broken_cycles.md`），它们决定数据结构是否成立；然后是 `curve_cycle_flow.md`。

## 复核

~~~bash
tools/run paper_maxflow_cycle_table/checks/curve_all_cycles.py
tools/run paper_maxflow_cycle_table/checks/curve_broken_cycles.py
tools/run paper_maxflow_cycle_table/checks/curve_cycle_flow.py
~~~

小图上的枚举检查，记录在 `evidence/`。没有实现快速建表、动态虚树、重建递归或端到端的运行时间。
