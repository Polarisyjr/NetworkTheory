# 静态环表、切段递归与最大流 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 16 条） · [路线图](../ROADMAP.md)

**一句话。** 建一张对**所有**环流同时有效的静态简单环表；边一改，就把旧环在被删处切开，在一张小图上递归。这样得到任意自适应增删边下的近似最小比值环维护，不调用动态扩展图分解或外部动态结构。接上已发表的内点法框架，候选结论是一般有向图精确最大流的 $(m+n)\exp(O((\log N)^{3/4}(\log\log N)^{1/4}))$ 算法。

**定位。** 指数 $3/4$ 与已发表的最好随机结果（arXiv 2407.10830）同一量级，不如本仓库 [单链算法](../paper_maxflow_single_chain/README.md)的 $1/2$。卖点是数据结构简单得多，不是复杂度。这条线独立于逆因子那几个目录，也独立于单链算法。

**这条线还在快速变化。** 核心五篇写于 2026-12-14 02:28–02:38，之后一小时内又加了九篇。

## 核心五篇

- [curve_cycle_chain.md](curve_cycle_chain.md)　静态收缩链：每层一片低伸展森林加一张带拥塞界的稀疏子图。对任意事先固定的环流，抽一条链就能以常数概率控制分解总长。
- [curve_cube_cycles.md](curve_cube_cycles.md)　扩展块里用超立方体的四边形分解表示整个环流空间，把链的参数从 $\exp(O(p^{2/3}\log^{1/3}p))$ 改进到 $\exp(O(\sqrt{p\log p}))$。
- [curve_all_cycles.md](curve_all_cycles.md)　**同时覆盖的引理**：只要表覆盖 $n^3+m$ 个固定见证（最短路三角形和单边见证），就以多一个对数的代价覆盖所有环流。于是取对数条独立的链，梯度任意自适应改写都无需重抽样。
- [curve_broken_cycles.md](curve_broken_cycles.md)　**切段递归**：改边长当作删旧边加新边。当前图的任一环，把旧路段换成旧图里的树路，差额是旧图的环流，可由旧表分解；被删边上净流为零，可整体去掉；剩下的是一张大小为修改次数 $A$ 倍的小图上的同一问题。第 7 节是与具体静态构造无关的静态到动态推论。
- [curve_cycle_flow.md](curve_cycle_flow.md)　接内点法：对数目标差与小负幂障碍（Chen 等，arXiv 2203.00671），缓存误差，拼接节点的失效与清账，整数恢复。只做了最大流。

## 之后的九篇

都只看了标题和状态行。

- [curve_cut_product.md](curve_cut_product.md)　**反例**：按切段规则，即使每层的静态表都很好，最佳比值也能逐层乘三，损失 $3^h$。说明只靠单层条件得不到关于深度的多项式保证，即当前路线的指数不能靠这个框架本身压到多对数。
- [curve_short_local.md](curve_short_local.md)　带权环表归约到无权小直径图上的短环。
- [curve_nested_cubes.md](curve_nested_cubes.md)、[curve_nested_online.md](curve_nested_online.md)、[curve_linear_fill.md](curve_linear_fill.md)、[curve_permutation.md](curve_permutation.md)　嵌套填充、只分裂的分区、固定稀疏线性分解、与两种次序下区间和问题的等价；称给出确定性 $N^{1+o(1)}$ 的构造。
- [curve_distance_flow.md](curve_distance_flow.md)　条件推论：只调用无向删边距离的确定性精确流候选。
- [curve_timed_fill.md](curve_timed_fill.md)、[curve_timed_router.md](curve_timed_router.md)　全动态短环表的改写量、在线改动立方体端口。

## 状态（2026-12-14）

- **重推过**：`curve_all_cycles.md` 第 2 节的见证引理，成立。
- **读过全文，没有逐行重推**：`curve_all_cycles.md`、`curve_broken_cycles.md`。切段的关键等式（第 4 节）跟着读了一遍，没有看出问题。
- **读了一部分**：`curve_cycle_chain.md` 第 1–3 节；`curve_cube_cycles.md` 和 `curve_cycle_flow.md` 只读了定理陈述和结尾。
- **最可能藏错的地方**：`curve_cycle_chain.md` 第 4 节静态稀疏子图的拥塞计数；`curve_cycle_flow.md` 第 4–5 节的懒惰记账与清账。
- **打折扣的地方**：复杂性挪到了静态表里，没有消失；是摊还界；只做了最大流，没做最小费用流。
- **查重**：没有查。尤其要对照 arXiv 2609.23852，看它是否已经用了类似的"静态表加切段"。"对所有环流同时成立"本身是一范数遗忘路由的直接推论，而多对数竞争比的一范数遗忘路由已有近线性构造；这里真正需要的是每条边出现次数少。
- **下一步**：等这条线停下来再核。先核 `curve_cycle_chain.md`、`curve_all_cycles.md`、`curve_broken_cycles.md` 三篇，它们决定数据结构是否成立。

## 复核

~~~bash
tools/run paper_maxflow_cycle_table/checks/curve_all_cycles.py
tools/run paper_maxflow_cycle_table/checks/curve_broken_cycles.py
tools/run paper_maxflow_cycle_table/checks/curve_cycle_flow.py
~~~

小图上的枚举检查，记录在 `evidence/`。没有实现快速建表、动态虚树、重建递归或端到端的运行时间。
