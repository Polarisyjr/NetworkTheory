# 静态多对数环族与线性环流投影 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 17 条） · [路线图](../ROADMAP.md)

**一句话。** 边长固定的任意带权无向图上，确定性地造一张显式环表：每条边只出现多对数次，所有环流都能以多对数倍的带长一范数分解到表上，整数环流用整数系数；另有一个稀疏的线性映射直接给出分解系数。

2026-12-14 从 [paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md) 分出。在那条线里，它把静态环表的参数从 $\exp(O(\sqrt{\log N\log\log N}))$ 换成多对数，并给出确定性版本。影响力标为"四级 · 内部支撑"：目前唯一的用处是服务那条线。它更可能的归宿是作为那篇的一节。

## 文件

- [curve_short_local.md](curve_short_local.md)　带权环表归约到无权、小直径、低度图上的短环；长度、直径和度数三个限制同时消去。
- [curve_nested_cubes.md](curve_nested_cubes.md)　主定理。用一串嵌套的删边集合给任意短环作整数填充；每层从原环重新选路，相邻表示的差放进同一个较大邻域里填充。确定性，建表 $N^3\cdot\mathrm{polylog}$。
- [curve_nested_online.md](curve_nested_online.md)　把整表重建换成只分裂、不合并的分区，建表只需近线性次删边短路操作。调用外部的删边距离结构（Haeupler、Long、Saranurak，arXiv 2402.18541）后是确定性 $N^{1+o(1)}$；自包含的版本是 $N^2\cdot\mathrm{polylog}$。
- [curve_linear_fill.md](curve_linear_fill.md)　固定的稀疏线性系数映射 $H$：$CHf=f$ 对所有环流成立，带权一范数至多多对数，每列多对数个非零元。
- [curve_permutation.md](curve_permutation.md)　一般图的静态问题与"两种次序下的区间和"问题等价。

用它得到的确定性最大流推论 `curve_distance_flow.md` 留在 [paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md)。

## 状态（2026-12-14）

- **读过**：`curve_linear_fill.md` 大部分；`curve_nested_cubes.md` 和 `curve_nested_online.md` 的定理陈述和前两节。
- **只看了摘要**：`curve_short_local.md`、`curve_permutation.md`。
- **查重（最要紧的一件事）**：
  - "线性环流投影"与多对数竞争比的一范数遗忘路由是同一件事：给出遗忘路由 $R$，$I-RD$ 就是这样的投影，反之亦然。后者已有确定性近线性构造（Rozhoň、Grunau、Haeupler、Zuzic、Li，arXiv 2204.05874，基于低直径分解和稀疏邻域覆盖）。`curve_linear_fill.md` 第 1 节"每个尺度按到块边界的距离加权送到块中心"看上去就是那一类构造。稿子没有引用。
  - 可能新的是两点：显式环表里每条边只出现多对数次；整数环流用整数系数。遗忘路由不保证这两点。
  - 上面这篇论文我只看了摘要一级的信息，没有打开正文核对定理。
- **打折扣的地方**：
  - 建表时间不是近线性。
  - 边长固定的场景缺独立应用：内点法每步都在改边长；边长不变、只改梯度的问题已有近线性算法。
  - 对最大流的指数没有帮助：静态表再好，切段递归每层仍要乘一次。
- **下一步**：先做文献对照，分清哪些已有、哪些是新的；再决定是单独成文还是并回去。

## 复核

~~~bash
tools/run paper_static_cycle_family/checks/curve_nested_cubes.py
tools/run paper_static_cycle_family/checks/curve_linear_fill.py
~~~

小图上的整数和有理数检查，记录在 `evidence/`。没有用稀疏覆盖替代全体球，也没有实现端口降度和局部建表。
