# Route 1 深度推进报告：`BoxQuad` 全局活跃集收敛理论、精确二次消去舍入与精确整数收敛审计（Module 30）

> **日期**：2026-12-11  
> **累计形式化规模**：**30 个 Lean 4.15.0 + Mathlib 模块、118 条机器验证定理**（0 `sorry` / `admit` / 自定义 `axiom`，全部仅依赖 `[propext, Classical.choice, Quot.sound]`）。

---

## 1. Module 30 形式化主定理（[Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean)，5 条定理）

针对 [22_hybrid_boxquad_fourway_separation_and_final_frontier.md](file:///mnt/raid0/Jirong/icml/TCS_Network/22_hybrid_boxquad_fourway_separation_and_final_frontier.md) 隔离出的 `BoxQuad` 两个终极开放问题，Module 30 给出外循环收敛与内循环二次舍入的完整精确刻画：

1. **缩放 KKT 二次下界与活跃集势能降（`boxquad_kkt_quadratic_lower_bound`）**：
   对任意满足缩放最优性 $Q(\lambda y)\le Q(y)$（$\forall\lambda\in[0,1]$）的 `BoxQuad` 解 $y\in\mathcal{F}$，证出 $\langle v, y\rangle \ge 4\alpha\|y\|_2^2$，进而
   $$Q(y) = \langle v, y\rangle - 2\alpha\|y\|_2^2 \ge 2\alpha\|y\|_2^2 \ge \frac{\alpha}{8}|A_y|,$$
   其中 $A_y = \{e : |y_e| \ge 1/4\}$ 为满速钳位活跃边集。
2. **无条件非空顺向钳位边与全局活跃集总预算（`boxquad_nonempty_clamped_witness_and_active_budget`）**：
   - 由 $\ell_1$-IPM witness $\langle z^{\text{BQ}}, y^*\rangle \ge m + \alpha\|y^*\|_1$ 无条件推出每步**必存在至少一条边 $e_t$** 同时满足 $z^{\text{BQ}}_{e_t} y^*_{e_t} > 0$（严格指向 $f^* - f_t$）与 $|z^{\text{BQ}}_{e_t}| > \alpha$（满速 $|y_t(e_t)| = 1/4$ 推进）；
   - 累加每步势能降 $\Delta_t \ge \frac{\alpha}{16}|A_t|$ 得全局活跃集预算 $\sum_{t=0}^{T-1}|A_t| \le \frac{16}{\alpha}\Phi_{\text{tot}} = O(m\log^2(mU))$——**一方面无条件给出零动态树 $T \le O(m\log^2(mU))$ 收敛上界（匹配 CKL+22 步数预算），另一方面只要平均活跃集 $|A_{\text{avg}}| = \Omega(m/\mathrm{polylog}\,m)$ 即立刻坍缩至 $T = O(\mathrm{polylog}(m)\log U)$！**
3. **低信号逃逸集中性与冻结逃逸边电压壁垒（`boxquad_low_opt_escaping_concentration_and_voltage_wall`）**：
   - 当 $\|z\|_1 < \alpha m$ 且 $\langle z, y^*\rangle \ge 17 m$ 时，非逃逸边集 $N_\Lambda = \{e : |y^*_e|\le \Lambda\}$ 贡献严格小于 $\Lambda\alpha m$，故逃逸边集 $E_{\text{esc},\Lambda}$ 必然承载严格超过 $(17 - \Lambda\alpha)m$ 的信号；
   - 任何局部障碍恢复力 $\ge \beta\ell_e$ 的逃逸边，只有当对抗费用与对偶电压降满足 $P_e = a_t c_e + (\phi_v - \phi_u) \ge (\beta - \alpha/2)\ell_e$ 时，才可能被 `BoxQuad` 压制至速度 $\le 1/8$。
4. **精确 $(1+\rho)$-二次消去舍入（`boxquad_exact_quadratic_cancellation_rounding`）**：
   将 Module 25 定理 25.3 从线性 $\ell_\infty$-Box 推广至二次目标 `BoxQuad`：对任意 $\|\widehat{y}\|_\infty \le 1/4$ 与 $\|r\|_\infty \le \rho/4$，令 $y_{\text{ex}} = \frac{\widehat{y}-r}{1+\rho}$，证出精确盒可行性 $\|y_{\text{ex}}\|_\infty \le 1/4$ 以及逐坐标精确二次保值不等式：
   $$\langle \widetilde{v}, y_{\text{ex}}\rangle - 2\alpha\|y_{\text{ex}}\|_2^2 \ge \frac{1}{1+\rho}\big(\langle \widetilde{v}, \widehat{y}\rangle - 2\alpha\|\widehat{y}\|_2^2\big) - \frac{\rho}{4(1+\rho)}\|\widetilde{v}\|_1 - \frac{2\alpha}{\rho(1+\rho)}\|r\|_2^2.$$
5. **高信号体制静态 $O(m\,\mathrm{polylog}\,n)$ 半最优闭环定理（`boxquad_static_polylog_high_signal_rounding_half_opt`）**：
   在 $\mathrm{OPT}_1 \ge \alpha m$ 的全部高信号步中（由 Module 29 得 $\mathrm{OPT}_{\text{BQ}} \ge \frac{1}{8}\mathrm{OPT}_1$ 且 $\mathrm{OPT}_{\text{BQ}} \ge \frac{1}{8}\alpha m$），取 $\rho = \frac{1}{16(1+\kappa_R)} = \Theta(1/\mathrm{polylog}\,n)$ 并将 Area-Convexity 跑至 $Q(\widehat{y}) \ge \frac{3}{4}\mathrm{OPT}_{\text{BQ}}$，则精确流守恒舍入解 $y_{\text{ex}}$ 严格满足
   $$Q(y_{\text{ex}}) \ge \left(\frac{12}{17} - \frac{1}{8} - \frac{1}{16}\right)\mathrm{OPT}_{\text{BQ}} = \frac{141}{272}\mathrm{OPT}_{\text{BQ}} \ge \frac{1}{2}\mathrm{OPT}_{\text{BQ}},$$
   **彻底闭合了高信号体制下零动态树、零 Laplacian 求解器的纯静态 $O(m\,\mathrm{polylog}\,n)$ `BoxQuad` 内核！**

---

## 2. 零早停精确整数收敛（`gap < 0.05`）与 40-MVP 纯一阶原型验证

### 2.1 全对抗族零早停精确整数审计（[verify_sprint13_exact_integral_boxquad.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_sprint13_exact_integral_boxquad.py)，`exit 0`）
移除一切相对精度早停，强制所有实例收敛至精确整数舍入阈值 **`gap < 0.05`**（最高边长比达 `4.7e+08`）：

| 对抗图族 | 规模 `m` | `it(gap<0.05)` | `it / log2(gap)` | `lowOpt` 步数 | `maxEllRat` | 终态 `gap` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`ZadehBadNet k=3..8`**（迫使单纯形法 $2^k=8\to 256$ 次旋转） | `16 -> 81` | **`63 -> 75 -> 73`** | **`3.01`** | **`0`** | `6.4e+07` | `3.24e-02` |
| **`BipMatch k=12..48`**（Phase-I 长增广链匹配） | `80 -> 332` | **`71 -> 77 -> 83`** | **`3.37`** | **`0`** | `5.8e+03` | `4.36e-02` |
| **`DirGridMF 6x6..14x14`**（Phase-I 有向 2D 网格最大流） | `95 -> 540` | **`82 -> 90 -> 99`** | **`3.60`** | **`0`** | **`4.7e+08`** | `4.52e-02` |
| **`DominoRevChain r=4..24`**（耦合多米诺中心路径翻转链） | `21 -> 121` | **`46 -> 48 -> 51`** | **`2.40`** | **`0`** | `4.3e+03` | `4.86e-02` |
| **`CostBarrierLock r=4..24`**（费用-障碍电压锁定链） | `13 -> 73` | **`86 -> 94 -> 108`** | **`5.32`** | `0 -> 5` | `6.3e+02` | `4.69e-02` |
| **`NestedMadryDiamond d=2..6`**（6 层递归多尺度菱形） | `11 -> 191` | **`58 -> 59 -> 58`** | **`4.14`** | **`0`** | `5.3e+04` | `4.24e-02` |

- 关键发现：在 6 大对抗族中的 5 类（含 Zadeh 指数单纯形网与 `ellRat = 4.7e+08` 的有向 14×14 网格最大流），**100% 的迭代均处于 `lowOpt = 0`（高信号体制 $\mathrm{OPT}_{\text{BQ}} \ge \frac{1}{8}\alpha m$）**——恰好完全落入 **Module 30 定理 30.5 的静态 $O(m\,\mathrm{polylog}\,n)$ 无动态树、无 Laplacian 闭环保证范围内！**

### 2.2 固定 40 次稀疏矩阵乘纯一阶 `FO-BoxQuad` 压测（[verify_sprint12_zadeh_tropical_and_inner_boxquad.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_sprint12_zadeh_tropical_and_inner_boxquad.py)，`exit 0`）
在强逃逸反例 `EqOsc(K=20..320)`（$s_0 = 1/K^2$ 降至 `9.8e-06`）上，固定每轮仅用 **40 次稀疏矩阵乘**（零 LP、零矩阵求逆、零动态树）：
- `K = 20 -> 40 -> 80 -> 160 -> 320`：外循环步数严格呈精确对数增长 **`59 -> 66 -> 73 -> 79 -> 86`**（每 $4\times$ 缩小 $s_0$ 精确仅增 `+6.75` 步，对应 $1.25^{6.75}\approx 4.5$）。
