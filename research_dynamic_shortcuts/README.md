# 全动态的捷径、森林覆盖与环表 · 研究笔记

[仓库入口](../README.md) · [路线图](../ROADMAP.md)

**这里是什么。** 2026-12-14 03:39 到 05:58 之间写的 13 篇。它们是 [paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md)（潜力评估第 16 条）之外的另一条路：不用静态环表加切段，改用全动态的捷径和森林覆盖来找比值环，最后借用第 16 条的推流和整数恢复。第 16 条不引用这里的任何一篇，这里的成败不影响它。

**为什么用 `research_` 前缀。** 这组稿子没有收敛到一个主定理，结论大多只数"改写了多少条记录"，不算找到它们要花的时间；算上时间仍是 $N^{1+o(1)}$。作者最后一篇写明"精确最大流仍未达到多对数额外时间，本轮在这里收尾"。目前不是一条排了名的候选。

## 文件

**任意增删边下的短环表。**
[curve_timed_fill.md](curve_timed_fill.md) · [curve_timed_router.md](curve_timed_router.md) · [curve_bucket_cover.md](curve_bucket_cover.md)
无权、最大度三的图上，所有多对数长度的环同时有多对数费用的整数分解，每条边只出现多对数次；初建和 $q$ 次修改后，显式增撤的记录总步数为 $(N+q)\cdot\mathrm{polylog}$。算上找路的时间是确定性 $(N+q)N^{o(1)}$。

**带权图的全动态低拥塞捷径。**
[curve_time_steiner.md](curve_time_steiner.md) · [curve_forest_rope.md](curve_forest_rope.md)
任意增删改长下，两点间的当前最短路可以用多对数条固定展开的捷径和原边近似，伸长、负载和捷径编号的增撤量都是多对数。按编号计，未解决快速建造长路。第二篇把动态森林上的树路精确拆成 $O(\log^2 N)$ 个稳定编号。

**森林覆盖与按终端压缩。**
[curve_decremental_trees.md](curve_decremental_trees.md) · [curve_terminal_subgraph.md](curve_terminal_subgraph.md) · [curve_fragment_forest.md](curve_fragment_forest.md) · [curve_path_carve.md](curve_path_carve.md)
只删边图上的短距离森林；全动态图上用 $(1+k)\cdot\mathrm{polylog}$ 大小的真实子图近似 $k$ 个终端间的短距离；从静态环表到全动态带权森林覆盖；长路相交时只保留少量原路片段。

**多轮压缩。**
[curve_tier_hops.md](curve_tier_hops.md) · [curve_batch_mask.md](curve_batch_mask.md) · [curve_credit_cover.md](curve_credit_cover.md)
实际找路的步数只付一次；把颜色数从单边负载和改写数里去掉；任意长路的总伸长降到 $(\log N)^{o(1)}$，时间和负载仍是 $N^{o(1)}$。

**替代的归约。**
[curve_voltage.md](curve_voltage.md)
把梯度取整成循环群里的层号，比值环变成"从一个点的零层走到同一点的另一层"；只需两处无向森林覆盖，不用动态短环表，也不用对所有环流同时有效的分解。

## 这组稿子给出的最大流候选界

| 路线 | 指数 | 额外前提 |
|---|---|---|
| `curve_voltage` 加已发表的动态森林结构（arXiv 2311.18295 定理 4.1） | $41/42$ | 无 |
| `curve_tier_hops` | $3/4$ | 假设无权距离结构的开销和伸长是多对数 |
| `curve_batch_mask` | $2/3$ | 同上；这样的距离结构现在没有 |
| `curve_voltage` 的条件陈述 | $N\cdot\mathrm{polylog}$ | 假设有一个时间、伸长、负载都是多对数的全动态带权森林覆盖；现在没有 |

没有一条超过已发表的结果，也都不如 [单链算法](../paper_maxflow_single_chain/README.md)的 $1/2$。

## 与其他目录的关系

- 借用 [paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md) 的推流、记账和整数恢复（`curve_cycle_flow`、`curve_sample_retire`），以及那里的反例 `curve_cut_product`。
- 六篇引用了 [paper_static_cycle_family](../paper_static_cycle_family/README.md) 的静态多对数环族，主要是 `curve_nested_online`。

## 状态（2026-12-14）

- **只读了定理陈述**：`curve_voltage.md`、`curve_credit_cover.md` 的第 1 节。
- **只看了摘要**：其余十一篇。
- **我的判断**：
  - 如果成立，可能单独有价值的是"低改写量"这一类结论（多对数伸长、多对数负载、多对数改写量的带权捷径）。这类结果可以发表，前提是确实新，并且在标题和摘要里讲清楚时间没有跟上。
  - `curve_voltage` 的条件陈述更像是把困难重新表述：已发表的几乎线性算法本来就建在动态森林或动态比值环结构上。
- **查重**：没有做。
- **下一步**：暂不推进。等第 16、17 条核对完，再回头看这里有没有值得单列的一条。

## 复核

~~~bash
tools/run research_dynamic_shortcuts/checks/curve_voltage.py
tools/run research_dynamic_shortcuts/checks/curve_time_steiner.py
~~~

小图上的检查，记录在 `evidence/`。没有实现完整的动态数据结构。
