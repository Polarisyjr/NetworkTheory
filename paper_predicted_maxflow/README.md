# 带预测的精确最大流（M49–M55）· 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 3 条） · [路线图](../ROADMAP.md)

本目录原称 ICML B。

**命题。** 给一个预测向量 $0\le h\le u$（不要求守恒），把每条弧拆成容量 $h_e$ 的免费副本和容量 $u_e-h_e$ 的付费副本，按 0–1 弧长做阻断流。在"存在值为 $2K$ 的可行流 $g$、要求送出 $K/2$"的承诺实例上，阶段数至多 $1+\lfloor D(g-h)/K\rfloor$，每阶段 $O(M\log M)$。$D$ 是对顶点排序取最大带符号和的半范数，$D(z)\le\|z\|_1$。

## 阅读顺序

1. [deficit.md](deficit.md)　M49：把精确有向最大流归约到允许失衡和越界的单次承诺计算，含整数舍入和最终流割验算。
2. [segments.md](segments.md)　M50：大容量路径段上的阻断，M51 的前身。
3. [reference.md](reference.md)　M51：核心定理、分离不等式和动态树阻断的成本。
4. [interpolation.md](interpolation.md)　M52：用分离不等式在两个或多个候选预测的凸包里搜索。
5. [layers.md](layers.md)　M53–M55：按层分离、容忍少数顶点上的任意误差、跨尺度复用原图预测得到精确流。

## 状态（2026-12-13）

- 已人工复核：`reference.md` 第 1–3 节（逐弧不等式的五种情形、付费流量 $W\le dF$、阻断后距离严格增长），定理成立。
- 只读过：M49 的舍入归约、M52–M55。`layers.md` 第 5 节自己指出，M55 的条件要求预测在少数顶点之外与某个最大流完全一致。
- 测试通过：`test_deficit.py`、`test_segments.py`、`test_reference.py`、`test_layers.py`，都是几十个点的随机小图。
- 先行工作：Polak 与 Zub（arXiv 2207.12911）和 Davies、Moseley、Vassilvitskii、Wang（ICML 2023，arXiv 2303.00837）给出 $O(m\eta)$，$\eta$ 是 $\ell_1$ 误差，每 $O(m)$ 时间增广一条路。Davies、Vassilvitskii、Wang（NeurIPS 2024，arXiv 2405.18568）给出预流推进的 $O(\eta n^2)$，误差定义更细。三篇正文里没有阻断流阶段界；2024–2026 的其他文献还没有系统检索。
- 定位建议：主打"阶段数按每单位流量的误差计"。$\ell_1$ 误差随路径长度增长，通常远大于流值。$D$ 相对 $\ell_1$ 只抵消平行反向弧和短环，一般只差常数倍，不宜当主卖点。
- 投稿前缺：实验（目前没有）、可学习性定理、用单一误差参数写出的近似和精确两条主定理、完整文献检索。

## 复核

~~~bash
tools/run paper_predicted_maxflow/checks/test_deficit.py
tools/run paper_predicted_maxflow/checks/test_segments.py
tools/run paper_predicted_maxflow/checks/test_reference.py
tools/run paper_predicted_maxflow/checks/test_layers.py
~~~

`proofs/` 下的 M49–M55 是逐弧和标量层面的 Lean 引理，阻断构造、图论推导和运行时间是纸笔部分。
