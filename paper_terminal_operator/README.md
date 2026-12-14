# 事后任选终端的 $1\pm\epsilon$ Schur 逆算子 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 14 条） · [路线图](../ROADMAP.md)

**一句话。** 任意正电导图，用 $(m+n)\,\mathrm{poly}(\log n,1/\epsilon)$ 预处理。之后任选 $t$ 个终端，用 $t\cdot\mathrm{poly}(\log n,1/\epsilon)$ 时间取出一个固定的对称线性电路 $C_T$，对这组终端上的全部平衡需求同时以 $1\pm\epsilon$ 保留原图最小能量。终端可以在看过预处理结果之后再选。

**这是六个新目录里上限最高、依赖也最深的一个。** 主稿自己标的是"条件候选定理"。全部稿子写于 2026-12-13 深夜到 12-14 凌晨。

## 文件

**主线。**
- [curve_harmonic_read.md](curve_harmonic_read.md)　单次查询：任选 $t$ 个终端和一份需求，$t\cdot\mathrm{polylog}$ 求出终端势。
- [curve_common_rows.md](curve_common_rows.md)　选行引理：用矩阵乘权为整个终端空间选出一组公共的调和方向。
- [curve_terminal_circuit.md](curve_terminal_circuit.md)　主定理：把单次查询加强到同一批终端上的全部需求。第 6 节是一个限制：沿用当前基并统一提高整组电流的二范数精度会需要 $\Omega(k^2)$ 列。
- [curve_sparse_lift.md](curve_sparse_lift.md)　整组终端流；稿子称由此得到主定理的一个较短证明，可以省去带符号拟合和有向消元。

**限制图类上的另一条证明。**
- [curve_terminal_particles.md](curve_terminal_particles.md)　最大加权度乘电阻直径为多对数时，用相遇后重新分流的随机游走得到同样的结论，不依赖带符号拟合。

**应用：终端之间重接后的查询。**
- [curve_harmonic_rewire.md](curve_harmonic_rewire.md)、[curve_particle_rewire.md](curve_particle_rewire.md)、[curve_terminal_rewire.md](curve_terminal_rewire.md)　事后新增任意电导的边、跨分量重连、保留谱下界时的批量减权。都以固定底图为准，不按相邻版本之差收费。
- [curve_cross_transfer.md](curve_cross_transfer.md)　两张谱可比的图之间的电流转换。

**工具。**
- [curve_signed_fit.md](curve_signed_fit.md)、[curve_signed_mass.md](curve_signed_mass.md)　近线性时间把电流投影显式稀疏化到加性谱误差；让任意子块可按两侧维数之和读出。主定理的原证明用它们取矩阵子块。

## 依赖

- [paper_inverse_frame](../paper_inverse_frame/README.md)：逐行稀疏因子。
- [paper_resistance_basis](../paper_resistance_basis/README.md)：反向访问分解和系数的一范数界。
- [paper_graph_recovery](../paper_graph_recovery/README.md)：粗终端图。
- 圣杯目录的 `curve_feedback`（有向消元）、`curve_packets`（按列抽样）。

任何一环出错，主定理都要重写。

## 状态（2026-12-14）

- **读过全文，没有逐行重推**：`curve_terminal_circuit.md`、`curve_signed_fit.md`。
- **只看了摘要**：其余九篇。依赖的 `curve_feedback` 第 4–5 节没读。
- **一处抽查**：选行引理要求整个终端空间的系数有 $t\cdot\mathrm{polylog}$ 大小的公共支撑。由系数映射的 $2\to1$ 范数界和小 Grothendieck 不等式，这样的行集确实存在，量级一致；算法部分没有核。
- **为什么上限高**：要对全部需求同时成立，JL 草图的预处理得乘上终端数，查询是 $t^2$；已有的动态 Schur 补结构要求终端集预先含一批随机点。
- **做不到的事**：删边或大幅减权。从 $1\pm\epsilon$ 的近似里减去一条边的拉普拉斯，相对误差可以无界。
- **查重**：没有查。
- **下一步**：等前三个依赖目录核对完，再自底向上核这里的主线。

## 复核

~~~bash
PYFLAGS=-Bu tools/run paper_terminal_operator/checks/curve_common_rows.py
PYFLAGS=-Bu tools/run paper_terminal_operator/checks/curve_terminal_particles.py
~~~

小图上的稠密检查，用的是示例参数和稠密代理，没有运行快速拟合或稀疏表抽样。
