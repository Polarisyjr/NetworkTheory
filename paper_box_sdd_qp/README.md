# 盒约束对角占优二次规划的近线性算法 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 4 条） · [路线图](../ROADMAP.md)

本目录原称 ICML A。

**命题。** 对 $\min_{l\le x\le u}\tfrac12x^\top Qx+c^\top x$，其中 $Q$ 经给定正对角缩放后对称对角占优（允许有符号非对角元和奇异），用 $(k+\operatorname{nnz}Q)$ 乘多对数次算术运算求到指定精度。结论在算术模型下，调用外部的近似 Schur 补和图线性求解器，没有完整的 Word-RAM 分析。

## 阅读顺序

1. [barrier_batch.md](barrier_batch.md)　光滑对数障碍路径、每步的远坐标计数、试算与选择规则。
2. [barrier_reduce.md](barrier_reduce.md)　把未选坐标并入图线性方程，常数精度 Schur 补加显式校正，递归的规模条件。
3. [barrier_screen.md](barrier_screen.md)　共端点情形的全局筛选，辅助非线性系统只需多对数次线性求解。
4. [barrier_primal.md](barrier_primal.md)　本专题的主结果：在原变量上用比较矩阵一次筛出全部远坐标，消元后仍在同一类里。第 4 节是两行梯形图上的分块预条件下界。
5. [barrier_lift.md](barrier_lift.md)　有符号双层图和路径谱下界。

6. [selection_rounds.md](selection_rounds.md)　**限制一节的合并稿**：顺次选集的轮数上下界，以及它与全局筛选在同一实例上的分离。原稿是 [barrier_true_tail.md](barrier_true_tail.md)（上界）、[barrier_chain.md](barrier_chain.md) 和 [barrier_fast_chain.md](barrier_fast_chain.md)（下界）、[barrier_retries.md](barrier_retries.md)（更换不等式和停止检查）。

仍在圣杯目录、这里只引用其中标量不等式的笔记：[区间证书](../research_polylog_maxflow/barrier_reflect.md)、[阻尼路径的能量界](../research_polylog_maxflow/barrier_damping.md)。合并稿第 1 节已把用到的事实连同证明重写了一遍。

## 论文的两部分

- **正结果。** 第 1–5 篇：可缩放对角占优类和共端点类都能用"一次全局筛选 + 常数精度 Schur 补 + 递归"在多对数倍线性的算术代价内求解。
- **限制。** 第 6 篇和 `barrier_primal.md` 第 4 节：最自然的顺次选集需要 $\widetilde\Theta(\delta\sqrt k)$ 轮；在共端点类里它与筛选被同一个实例分开；原弧坐标上的固定分块预条件在两行梯形图上损失 $\Omega(h)$。这部分说明方法为什么停在这两类，以及流的根实例为什么不能直接套用。

## 状态（2026-12-13）

- 已人工复核：`barrier_primal.md` 第 1–2 节（自和谐下界、能量界、比较矩阵、辅助系统的比较与计数）；`selection_rounds.md` 的定理 1–3（对应 `barrier_true_tail.md` 第 1–4 节、`barrier_chain.md`、`barrier_fast_chain.md` 的主线，以及所依赖的标量不等式）。
- 读过、前后自洽但没有逐行重推：`barrier_reduce.md` 第 2–4 节的收缩和递归计费。
- 没有：单篇成稿、Word-RAM 位复杂度、按定理参数跑通完整递归的实验（理论常数要求 $\delta<2^{-20}$）、可缩放对角占优类内部的顺次下界（现有下界实例在共端点类和一棵一般的树上）。
- 必须对比的先行工作：Chen、Peng、Wang，*ℓ2-norm Flow Diffusion in Near-Linear Time*（FOCS 2021，arXiv 2105.14629）已在 $O(m\log^8 n\log(1/\epsilon))$ 时间解 $\min\tfrac12x^\top Lx+d^\top x,\ x\ge b$，即单侧下界、拉普拉斯矩阵。本结果相对它的增量是双侧盒约束和不同的技术路线。无符号情形另有几乎线性时间的凸流算法可用。
- 应用上的限制：图全变差与 fused lasso 的对偶矩阵是 $BB^\top$，不是对角占优，不在本类中。

## 复核

~~~bash
tools/run paper_box_sdd_qp/checks/test_barrier_primal.py
tools/run paper_box_sdd_qp/checks/test_barrier_reduce.py
tools/run paper_box_sdd_qp/checks/test_barrier_screen.py
tools/run paper_box_sdd_qp/checks/test_barrier_lift.py
tools/run paper_box_sdd_qp/checks/test_barrier_chain.py
tools/run paper_box_sdd_qp/checks/test_barrier_fast_chain.py
tools/run paper_box_sdd_qp/checks/test_barrier_true_tail.py
tools/run paper_box_sdd_qp/checks/test_barrier_retries.py
~~~

这些是小规模代数检查，不测试稀疏化、递归深度或总时间。

## audits 目录

[审计报告](audits/sdd_boxqp_audit/AUDIT_REPORT.md)和[投稿蓝图](audits/sdd_boxqp_audit/ICML_PAPER_BLUEPRINT.md) 是另一个代理写的独立审计和投稿蓝图，附一个独立实现和一份 Lean 文件。其中的独立实现和对抗测试有参考价值。它的文献对比表漏掉了上面的 FOCS 2021 论文，"首次打破 $\sqrt n$""Oral 候选"等判定不成立，引用时请以本页为准。
