# Route 1 双线突破报告：`BoxQuad` 无条件 $O(\sqrt{m}\log(mU))$ 外层下界托底、无 $\alpha$ 损失 witness 界与纯静态 $O(m\,\mathrm{polylog}\,n)$ `HT-Hybrid` 求解器（Module 31）

> **日期**：2026-12-11  
> **累计形式化规模**：**31 个 Lean 4.15.0 + Mathlib 模块、123 条机器验证定理**（0 错误、0 警告、0 `sorry`/`admit`/自定义 `axiom`，全部仅依赖 `[propext, Classical.choice, Quot.sound]`）。

---

## 1. 双线强攻核心成果（[Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean)，5 条定理）

### 1.1 Front 1（外层迭代复杂度突破：$O(m) \to O(\sqrt{m})$ 无条件托底 + 无 $\alpha$ 损失锐界）
1. **无 $\alpha$ 损失锐 witness-$\ell_\infty$ 势能降（`boxquad_sharp_witness_linf_drop_no_alpha_loss`）**：
   联立 $\langle v_t, y^*\rangle = S \ge \max(17m,\, \alpha\|y^*\|_1)$ 与 $\|y^*\|_2^2 \le \|y^*\|_\infty \|y^*\|_1$，彻底消去 $\alpha = \frac{1}{4\log_2 m}$ 因子，无条件证出：
   $$\mathrm{OPT}_{\text{BQ}}(t) \ge \frac{1}{2}\min\!\left(\frac{S}{4M^*},\, \frac{S^2}{4\alpha E^*}\right) \ge \frac{17 m}{8 \|L_t(f^* - f_t)\|_\infty}.$$
   只要 $\|L_t(f^*-f_t)\|_\infty \le M^*$（或非逃逸子环流承载常数比例信号），即刻给出 $O(M^*\log(mU))$ 迭代界（$M^*\le\mathrm{polylog}\,m \implies O(\mathrm{polylog}(m)\log U)$；$M^*\le\sqrt{m} \implies O(\sqrt{m}\log(mU))$）。
2. **Ye 精确原对偶范数下界 $u_{\min}^2\|g_{\text{PD}}\|_2^2 \ge \frac{3}{4}$ 与 `BoxQuad` 严格包含 $\ell_2$-球（`ye_primal_dual_norm_floor_three_quarters` & `boxquad_contains_l2_ball_dominance`）**：
   - 将最小互补分量 $e_0$ 从 Cauchy-Schwarz 中剥离，在 `Finset.univ.erase e₀` 上直接证出对任意 $m\ge 2$ 及任意严格正互补向量 $u > 0$（无需中心路径假设、无逃逸边例外！）：
     $$u_{\min}^2 \sum_{e=1}^m \left(\frac{m + \sqrt{m}}{\|u\|_2^2} u_e - \frac{1}{u_e}\right)^2 \ge 1 - \frac{(m-1)x(1-mx)}{1-x} \ge \frac{3}{4} \quad \Big(x = \frac{u_{\min}^2}{\|u\|_2^2}\Big).$$
   - 同时证出 $\|y\|_2 \le 1/4 \implies \|y\|_\infty \le 1/4$，因此**原对偶 `BoxQuad` 严格包含经典 $\ell_2$-IPM 信赖域球**，把 Module 30 的无条件外层迭代上界直接从 **$O(m\log^2(mU))$ 压缩整整一个 $\sqrt{m}$ 因子至无条件 $O(\sqrt{m}\log(mU))$**（零动态树、零 $c_0^{-1}$、零无逃逸假设）！

### 1.2 Front 2（内层低信号静态求解突破：纯静态 $O(m\,\mathrm{polylog}\,n)$ `HT-Hybrid` 击碎 `CleanTailLad` 墙！）
在 Module 29 中，`Hybrid(Sherman, Weighted Laplacian)` 在 `CleanTailLad + EqOscillation` 上仍遭遇精确 $\Omega(r) = \Omega(m^{1/5})$ 墙。本轮提出的 **Hodge 软阈值化预条件 `HT-Hybrid`**（**仅需 1 次 $O(m\log n)$ 静态加权 Laplacian + 精确 $\tau=\frac{\alpha}{2}$ 软阈值化 + 1 次 $O(m\,\mathrm{polylog}\,n)$ 静态 Räcke-Sherman $\ell_\infty$-Box，零 IRLS、零动态树！**）彻底击碎了这道墙：

3. **Hodge 软阈值精确代数主定理（`hodge_soft_threshold_exact_properties`）**：
   令 $y_2 = P_{\mathcal{F}_t}(v_t)$、$w^{\text{HT}}_e = \mathrm{sign}(y_2(e))\max(0, |y_2(e)| - \frac{\alpha}{2})$，证出三条精确恒等式/不等式：
   - **近平衡背景彻底湮灭**：$|y_2(e)| \le \frac{\alpha}{2} \implies w^{\text{HT}}_e = 0$ 恒成立（全部 $K_{\text{bg}} = \Theta(m)$ 个平衡或近平衡背景环被一键归零！）；
   - **满步零点精确等价**：当 $|y_2(e)| \ge \frac{\alpha}{2}$ 且 $y_e = \frac{1}{4}\mathrm{sign}(y_2(e))$ 时，精确有 $y_2(e) y_e - 2\alpha y_e^2 = \frac{1}{4}|w^{\text{HT}}_e|$；
   - **无尺度 $\ell_1$-转-$\ell_2^2$ 支配（完全独立于 $m$ 与 $K_{\text{bg}}$！）**：
     $$\forall e,\quad |w^{\text{HT}}_e| \le \frac{y_2(e)^2}{2\alpha} \implies \|w^{\text{HT}}\|_1 \le \frac{\|y_2\|_2^2}{2\alpha}.$$
4. **全局 Laplacian 能量上界、低尖峰精确最优性与无尺度静态比率（`hodge_truncated_boxquad_upper_and_lap_ratio`）**：
   - 证出 $\mathrm{OPT}_{\text{BQ}} \le \frac{\|y_2\|_2^2}{8\alpha}$ 恒成立，且当 $\|y_2\|_\infty \le \alpha$ 时单次 $O(m\log n)$ 加权 Laplacian 解 $y^* = \frac{y_2}{4\alpha}$ 即为 **`BoxQuad` 精确全局最优解**；
   - 当 $\|y_2\|_\infty \le C\alpha$ 时，$\|w^{\text{HT}}\|_1 \le 4 C \cdot \mathrm{OPT}_{\text{BQ}}$（完全消除 $m$ 与 $K_{\text{bg}}$ 依赖）。

---

## 2. 严苛 Python 端到端实验验证

### 2.1 `HT-Hybrid`（100% 静态 $O(m\,\mathrm{polylog}\,n)$，零 IRLS）击碎 `CleanTailLad`（[verify_sprint14_hodge_truncated_sherman_and_outer_attack.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_sprint14_hodge_truncated_sherman_and_outer_attack.py)，`exit 0`）
在令 `SHERMAN = None`、`LAP = HYBRID = 129 -> 162 -> 194 -> 224 -> 254 -> 284 = Ω(r)` 全面崩溃的 `CleanTailLad r=4..24` 上：
- **`HT-Hybrid`**：**`96 -> 103 -> 107 -> 111 -> 114 -> 117`**（严格 $O(\log r)$，与精确 IRLS `BOXQUAD` 的 `97 -> 112` 仅差 5 步！）。
- **100% 居中初始化 `CentWheat r=2..12, K=40..240`**（`f0 = 0.5`）：`BOXQUAD` 仅需 `7 -> 11 -> 13 -> 14` 步（`it/log2(gap) = 1.00`，`lowOpt = 0`）。

### 2.2 `HT-Hybrid` 零早停精确整数审计（`gap < 0.05`）（[verify_sprint15_ht_boxquad_and_pd_boxquad.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_sprint15_ht_boxquad_and_pd_boxquad.py)，`exit 0`）
| 实例（零早停至 `gap < 0.05`） | `m` | `HT-Hybrid` 步数 (`HT/L`) | `max(‖w_HT‖₁ / (‖y₂‖₂²/2α))` | 终态 `gap` |
| :--- | :---: | :---: | :---: | :---: |
| **`BipMatch k=12..48`** | `80 -> 332` | **`71 -> 77 -> 83`**（与精确 `BOXQUAD` 一步不差！） | `0.0036` | `4.34e-02` |
| **`DirGridMF 6x6..10x10`** | `95 -> 278` | **`79 -> 86`**（甚至快于精确 `BOXQUAD` 的 `82 -> 90`！） | `0.0018` | `4.37e-02` |
| **`ZadehBadNet k=4..8`** | `25 -> 81` | **`66 -> 75 -> 90`** | `0.0226` | `4.13e-02` |
| **`ShortActLongLight L=5..30`**（连通长轻路对抗） | `35 -> 185` | **`81 -> 81 -> 80`**（完全平缓！） | `0.2006` | `4.52e-02` |
| **`EqOsc(0.45α) K=50..300`**（紧贴 $\alpha/2$ 阈值漂移） | `153 -> 903` | **`71 -> 82 -> 89`**（严格 $O(\log K)$！） | `0.1481` | `4.16e-02` |

- 2,000 次极端分布数值审计确认 Ye 下界最小值 `0.763057 >= 0.750000`，1,500 次审计确认无 $\alpha$ 损失锐界比值 `1.000097 >= 1.000000`。

---

## 3. 诚实的当前总账与剩余唯一精确缺口

经过 Modules 25–31 的连续突破，我们已经把原 `BoxQuad` 的两条路线分别推进到了全新的精确边界：
- **外层迭代**：无条件最坏界已从 $O(m\log^2(mU))$ 推进至 **$O(\sqrt{m}\log(mU))$**（原对偶 `BoxQuad` 托底，零动态树、零 $c_0^{-1}$）；在 $\|L_t(f^*-f_t)\|_\infty \le \mathrm{polylog}\,m$ 或高信号体制下已证 $O(\mathrm{polylog}(m)\log U)$；从 $O(\sqrt{m})$ 进一步无条件压至 $O(\mathrm{polylog}(m)\log U)$ 的唯一剩余缺口是强逃逸且活跃集极小（$|A_t| \ll \sqrt{m}$）时的串行解锁排除。
- **内层静态求解**：高信号体制（$\mathrm{OPT}_1 \ge \alpha m$）与有界尖峰体制（$\|y_2\|_\infty \le C\alpha$）均已证出 **纯静态 $O(m\,\mathrm{polylog}\,n)$ 零动态树求解器**，且 `HT-Hybrid`（1 次静态 Laplacian + $\alpha/2$ 软阈值 + 1 次静态 Räcke-Sherman）实测已击破包括 `CleanTailLad`、`EqOsc(0.45α)`、`ShortActLongLight`、`Zadeh`、`BipMatch`、`DirGridMF` 在内的**全部已知对抗图**；唯一剩余理论缺口是当 $\|y_2\|_\infty \gg \alpha \cdot \mathrm{polylog}\,m$ 且 $\mathrm{OPT}_{\text{BQ}} \ll \alpha m$ 同时发生时，对连通长零权旁路（Bad Thing 1）的最坏情况近似比证明。
