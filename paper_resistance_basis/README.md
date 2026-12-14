# 反向访问分解：能量与电阻运输费的公共坐标 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 13 条） · [路线图](../ROADMAP.md)

**一句话。** 对任意正电导图，有一组可近线性隐式构造的正交坐标 $Z$：任意平衡需求 $b$ 的坐标二范数平方**等于**最小电流能量，一范数在多对数倍内给出以 $\sqrt{R_{uv}}$ 为距离的最小运输费。

本目录只依赖静态拉普拉斯求解器（`curve_star_rows.md` 另需圣杯目录的有向消元）。它是 [paper_terminal_operator](../paper_terminal_operator/README.md) 和 [paper_resistance_transport](../paper_resistance_transport/README.md) 的前提。全部稿子写于 2026-12-13 深夜到 12-14 凌晨。

## 文件

- [curve_reverse_landmarks.md](curve_reverse_landmarks.md)　底层的分解：每层从保留点发起游走，补入被访问太多的点，使每点每层的期望访问次数只有多对数。结论是 $t$ 项需求、能量 $E$ 的电流系数一范数至多 $\sqrt{tE}$ 乘多对数。
- [curve_resistance_basis.md](curve_resistance_basis.md)　主定理。在分解里再限制每个消元点的关联边杠杆分数总和，用一个单点消元恒等式支付回头修补的代价。
- [curve_sparse_pivots.md](curve_sparse_pivots.md)　把每个消元列压到多对数乘 $\epsilon^{-4}$ 项；恰好 $n-1$ 个稀疏零和列的外积和以 $1\pm\epsilon$ 逼近拉普拉斯。
- [curve_star_rows.md](curve_star_rows.md)　支撑上界从 $\epsilon^{-4}$ 改进到 $\epsilon^{-2}$，并联支路给出匹配的下界。
- [curve_star_tail.md](curve_star_tail.md)　按幅度分配精度，同时保持运输费和能量的显式稀疏基。

## 状态（2026-12-14）

- **读过全文，没有逐行重推**：`curve_resistance_basis.md`。其中杠杆分数之和等于 $2(|A|-1)$ 的计数成立；单点恒等式 (3) 没有重推。
- **只看了摘要**：其余四篇。
- **查重**：没有查。一般度量上的运输费可以用随机树嵌入线性地嵌进一范数，损失 $O(\log n)$，这是已知的。这里新的是同一组坐标同时对能量是等距的。要对照的还有近似 Cholesky 分解和随机消元序的文献。
- **下一步**：逐行核对 `curve_reverse_landmarks.md` 和 `curve_resistance_basis.md`。

## 复核

~~~bash
PYFLAGS=-Bu tools/run paper_resistance_basis/checks/curve_reverse_landmarks.py
PYFLAGS=-Bu tools/run paper_resistance_basis/checks/curve_resistance_basis.py
~~~

小图上的稠密检查，记录在 `evidence/`。
