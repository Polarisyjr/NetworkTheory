# 第 35 号报告（Module 43）：紧 $\Omega(\alpha)$ 势能步长（再削一阶 $\log(mUW)$）、精确 $O((\tau+1)^2\log n)$ 热带秩-1 降权更新、双弧反单调性与 APSP 紧性

**日期：** 2026-12-11  
**关联验证脚本：** [verify_sprint38_tight_alpha_and_rank1_tropical.py](verify_sprint38_tight_alpha_and_rank1_tropical.py)  
**关联 Lean 4 模块：** [Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean](lean_proofs/Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean)（Module 43，4 条定理；全项目 43 模块 / 172 定理全量通过 [audit_all.sh](lean_proofs/audit_all.sh)）

---

## 一、核心结论

1. **正面再降阶（`exact_alpha_order_step_drop_log2_iters`）：**
   - 在 $s^{-\alpha}$ 势能下，当 $\alpha = \frac{1}{4\log_2(mU)}$（故 $U^\alpha \le 2^{1/4} < 2$）且常数步长范数 $\rho = \|\ell \circ \Delta f\|_1 = \frac{1}{32}$ 时，一阶下降 $g^\top \Delta f \le -\frac{\alpha}{4}\rho$ 与二阶泰勒误差 $\le 4\alpha\rho^2$ 均与 $\alpha$ 呈线性同阶，净下降严格达到 **$-\frac{\alpha}{256}$**（而非 $-\Omega(\alpha^2)$）！
   - 由此总外层迭代从 $O(m\log^3(mUW))$ 降至 **$T \le \frac{256\Phi_{\text{tot}}}{\alpha} = O(m\log(mU)\log(mUW))$**，将我们的零 Cholesky 确定性 `Two-Tier Treewidth-Tropical-L1-IPM` 总复杂度正式推进至：
     $$\mathbf{O\Big(m\cdot(\tau+1)^3\cdot\log n\cdot\log^2(mUW) \;+\; m\cdot(\tau+1)\cdot\log^2 n\cdot\log^2(mUW)\Big)}$$
     （在常数树宽 $\tau = O(1)$ 下达到 $O(m\cdot\log^2 n\cdot\log^2(mUW))$，精确匹配 CKL+22 的 $\log^2(mUW)$ 迭代阶数且零 $m^{o(1)}$、零矩阵求逆！）。

2. **热带秩-1 降权更新与双弧反单调性解剖（`rank1_tropical_decrease_exact_tau2_update` & `l1_ipm_dual_arc_opposite_monotonicity`）：**
   - 机证单边降权且无负圈（$D(v_0, u_0) + w' \ge 0$）时，秩-1 热带外积 $D'(a,b)=\min(D(a,b), D(a,u_0)+w'+D(v_0,b))$ 严格保持对角线归零与全部三角不等式，可在精确 **$O((\tau+1)^2\log n)$** 更新所有祖先袋（实测 $k=64$ 时误差 `1.8e-15`，相比 Floyd-Warshall 提速 **48.4x**）；
   - 同时机证在单尺度 $\lambda = \frac{\alpha}{4}$ 下，任意松弛缩小（$x_1 < x_2$）必然同时使前向弧 $w^+(x) = c + \frac{5}{4}\alpha x$ **严格增权**、反向弧 $w^-(x) = -c - \frac{3}{4}\alpha x$ **严格降权**，从而解释了为何仅靠热带降权秩-1 更新无法绕开增权触发的袋合并。

3. **精确热带袋合并的 APSP 归约（`apsp_hardness_of_tropical_bag_merge`）：**
   - 在树宽 $\le 2k$ 的三层图 $A \to B \to C$ 上机证单回流边 $(c_j \to a_i, -D)$ 负圈检测与 $(k\times k)$ Min-Plus 矩阵乘积 $C(i,j)=\min_b(W_1(i,b)+W_2(b,j)) < D$ 的精确等价，确立在 APSP 猜想下全袋合并不可破 $\Omega(\tau^{3-o(1)})$。

---

## 二、全量审计

[audit_all.sh](lean_proofs/audit_all.sh) 全量通过 **43 模块 / 172 条主定理**（耗时 11m35s，0 `sorry` / 0 `admit` / 0 自定义 `axiom` / 0 warning，纯标准公理 `[propext, Classical.choice, Quot.sound]`）。
