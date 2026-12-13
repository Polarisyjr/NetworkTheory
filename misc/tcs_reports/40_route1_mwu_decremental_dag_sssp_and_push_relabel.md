# 第 40 号报告（Module 48）：路 1（纯减量有向 SSSP + MWU 乘性权更新 & Push-Relabel）正反完整闭环

**日期：** 2026-12-11  
**关联验证脚本：** [verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py](verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py)  
**关联 Lean 4 模块：** [Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean](lean_proofs/Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean)（Module 48，4 条主定理；全项目 **48 模块 / 192 条主定理**零 `sorry` / 零 warning / 纯标准公理）

---

## 一、核心结论

针对完全跳出 IPM 与动态生成树的独立路线——**残余迭代精化 + MWU 乘性权更新（100% 纯减量边权只增不减）$\leftarrow$ 纯减量 $(1+\varepsilon)$-有向 SSSP** 以及 **Push-Relabel / 局部流**——完成正反双向实证与机证：

1. **正面定理（`mwu_decremental_sssp_positive_shallow_bound`）：**
   在增广跳数 $\le h_{\max}$ 的浅层有向网上，加性边权舍入 $\delta = \frac{\varepsilon D}{h_{\max}}$ 保证总路径误差 $h_{\max}\delta = \varepsilon D$、ES-Tree 整数距离上界 $\frac{2D}{\delta} = \frac{2 h_{\max}}{\varepsilon}$、总纯减量功 $\le \frac{2 m h_{\max}}{\varepsilon} B$（零 IPM、零 Cholesky、零动态树）；端到端实测 `ShallowDirNet(h=4..6)` 仅需 2–6 轮单调增权 MWU + 残余精化即精确命中 Dinic 最大流（`err <= 2.65e-5`）。
2. **纯 DAG 长跳壁垒（`dag_hop_rounding_multiplicative_and_additive_wall` & `dag_topological_binary_rounding_sum_barrier`）：**
   - 乘性每跳舍入受 Bernoulli 下界 $(1+\varepsilon_{\text{loc}})^L \ge 1 + L\varepsilon_{\text{loc}}$ 锁死（`ShortcutDAG(128)` 实测 `(1+0.05)^128 = 515.5`）；
   - 加性边权舍入与拓扑二叉树多尺度舍入均在叶尺度被迫满足 $L\delta \le \varepsilon D \implies \frac{2D}{\delta} \ge \frac{2L}{\varepsilon}$，将纯 DAG 纯减量 ES-Tree 锁死在 $\Omega(m L / \varepsilon) = \Omega(m n / \varepsilon)$（`ShortcutDAG(128)` 实测精确 $L(L-1)/2 = 8,128$ 次增层）；这也正呼应了有向捷径集（Hesse / Bodwin–Hoppenworth）的无对称 Hopset 壁垒。
3. **Push-Relabel 死胡同与高度截断二分（`push_relabel_deadend_quadratic_relabels_and_height_cap_wall`）：**
   - 不截断高度（$h(s)=n$）在 `DeadEndChain(L)` 上回弹余流强制 $\ge L\cdot n = \Omega(n^2)$ 次重标号（$L=128$ 实测 `16,512 = 0.992 L·n` 次重标号）；
   - 截断高度 $h_{\max} < L$ 时，经归纳机证任意长 $L$ 可行增广路必有 $h(s) = L$，故高度截断使长 $L$ 路径彻底不可达（0% 流量）。
