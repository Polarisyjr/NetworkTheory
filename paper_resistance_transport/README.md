# 固定稀疏图上同时控制能量和电阻运输费的送流 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 15 条） · [路线图](../ROADMAP.md)

**一句话。** 用近线性时间建一张固定的稀疏辅助图和一个固定的线性映射，对所有平衡需求同时给出散度精确的流，其能量和按 $\sqrt{R_{uv}}$ 计的运输费各自只比最优值差多对数倍。在此之上讨论稀疏需求的稀疏流，以及只按输入支撑和输出能量付费的大电流查询。

**这是六个新目录里目前最弱的一个**：第二条只是存在性，第三条依赖外部结构且定位有问题。全部稿子写于 2026-12-14 凌晨。

## 文件

- [curve_transport_sample.md](curve_transport_sample.md)　按一份需求配平的消元：随需求选择的辅助图和流，同时限制谱代价、能量和运输费；抽 $2k$ 个支撑点的无偏方案及其下界。
- [curve_fixed_transport.md](curve_fixed_transport.md)　主定理：把辅助边和送流映射一起固定下来，与需求无关。
- [curve_exact_support.md](curve_exact_support.md)　同一张图上，每份 $k$ 项需求都有至多 $k\cdot\mathrm{polylog}$ 项的精确流，能量和运输费都受控。**只证明存在，没有按支撑付费的查询算法。**
- [curve_sparse_cycle_query.md](curve_sparse_cycle_query.md)　查询算法：摊还 $(1+k)A$ 找出服务 $k$ 项需求的流，摊还 $(1+k+E/\eta^2)A$ 读出原图上误差至多 $\eta$ 的电流。这一版的 $A=\exp(O(\log^{20/21}N\log\log N))$，来自它调用的外部全动态比值环结构（arXiv 2609.23852）。[paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md) 的 `curve_cycle_chain.md` 第 6 节称可以去掉这个外部依赖，把指数降到 $2/3$。

## 依赖

[paper_inverse_frame](../paper_inverse_frame/README.md)（捷径图）、[paper_resistance_basis](../paper_resistance_basis/README.md)、[paper_graph_recovery](../paper_graph_recovery/README.md)（终端图），以及加权扩展图分解。查询部分还依赖 [paper_terminal_operator](../paper_terminal_operator/README.md) 的跨图表和 [paper_maxflow_cycle_table](../paper_maxflow_cycle_table/README.md)。

## 状态（2026-12-14）

- **只读了定理陈述**：`curve_fixed_transport.md`、`curve_exact_support.md`、`curve_sparse_cycle_query.md` 的第 1 节。`curve_transport_sample.md` 只看了摘要。
- **关于"大电流查询"的定位**：
  - 静态图上有标准做法：预先对一个重项草图做若干次拉普拉斯求解，查询时乘上需求再解码，查询 $k\cdot(E/\eta^2)\cdot\mathrm{polylog}$，预处理 $m\cdot(E/\eta^2)\cdot\mathrm{polylog}$。
  - 所以这里的增量是：查询从乘积变成相加，预处理不随 $E/\eta^2$ 增长；代价是多一个比任何多对数都大的因子 $A$。只有 $k$ 和 $E/\eta^2$ 都远大于 $A$ 时才占优。
  - 电阻在变的情形（内点法真正需要的）这里没有处理。
- **查重**：没有查。
- **下一步**：先不单独推进。等底座核对完，再看它是并入别的稿子还是独立成文。

## 复核

~~~bash
PYFLAGS=-Bu tools/run paper_resistance_transport/checks/curve_fixed_transport.py
PYFLAGS=-Bu tools/run paper_resistance_transport/checks/curve_exact_support.py
~~~
