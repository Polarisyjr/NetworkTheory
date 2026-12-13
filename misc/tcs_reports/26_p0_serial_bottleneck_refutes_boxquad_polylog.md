# 第 26 号报告：New-P0 终局裁决 — 线性容量串行瓶颈链 `SerialBottleneckChain(r)` 彻底反驳 `BoxQuad` 与全知 $\ell_\infty$-信赖域势能最小化器的 $D = O(\mathrm{polylog}\,m)$ 猜想

**日期：** 2026-12-11
**形式化审计模块：** [Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean](lean_proofs/Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean)（Module 33，4 条核心定理；全项目累计 **33 模块、132 条机证定理**，零 `sorry` / 零自定义 `axiom` / 零 warning，纯标准公理 `[propext, Classical.choice, Quot.sound]`）
**对抗验证脚本：** [verify_sprint18_p0_serial_bottleneck_refutes_boxquad.py](verify_sprint18_p0_serial_bottleneck_refutes_boxquad.py) · [verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py](verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py)

---

## 1. 核心裁决（回答 New-P0 的终极问题）

> **New-P0 问题：** 在多项式容量（$U = \mathrm{poly}(m)$）的一般有向流图上，即使每次迭代都**免费获得精确的 `BoxQuad` 最优解**（甚至获得直接最小化真实势能 $\Phi$ 的**全知 $\ell_\infty$-信赖域预言机**），算法是否仍可能需要多项式量级（$\Omega(m^c)$）的外层迭代？抑或多项式容量会迫使串行解锁深度 $D = O(\mathrm{polylog}\,m)$？

**最终裁决：彻底反驳（NO — $D = O(\mathrm{polylog}\,m)$ 不成立，且连线性容量 $U \le r + 2$、单位费用 $W = 1$、$O(1)$-松弛起点的最简单串并联有向图都已经强制多项式外层迭代）！**

具体而言，在完全初等的线性容量串并联图 `SerialBottleneckChain(r)` 上（零指数容量、零病态初始松弛、精确 1D 解析化简、`0.0` 流量守恒误差、零早停至 `gap < 0.05`）：

1. **CKL+22 $\alpha$-幂势能 $\Phi_\alpha = 20m\log(\mathrm{gap}) + \sum_e (u_e - f_e)^{-\alpha} + f_e^{-\alpha}$**（`K_bg = 0`，仅 $m = 2r + 1$ 条边）：
   - 精确免费 `BoxQuad`（`Alpha-BQ`）与**全知真实势能最小化器**（`Alpha-OMNI`，直接在 $\|L_t\Delta\|_\infty \le \frac{1}{4}$ 上最小化真实 $\Phi_\alpha$）**同时遭受 $\Omega(m \log m)$ 外层迭代**！
   - 这与我们 Module 30 的无条件上界 $O(m \log^2(mU))$ 仅差单个对数因子，证明该下界是 **$\Phi_\alpha$ 与 $\ell_\infty$-信赖域几何本身的固有属性**，而非 `BoxQuad` 二次近似的误差。
2. **经典对数势能 $\Phi_{\log}(q) = q\log(\mathrm{gap}) - \sum_e (\log(u_e - f_e) + \log f_e)$**（`K_bg = 100 r^2`，总边数 $m = 300 r^2 + 2r + 1 = \Theta(r^2)$，$r = \Theta(\sqrt{m})$）：
   - 即使将 $q$ 压低至标准下限 $q = 2m$ 甚至极小可行值 $q = m + \sqrt{m}$，精确免费 `BoxQuad` 依然**遭受 $\Omega(\sqrt{m} \log m)$ 外层迭代**！
   - 这与我们 Module 31 的 Ye 无条件原对偶上界 $O(\sqrt{m}\log(mU))$ **严丝合缝紧匹配**！

---

## 2. 极简反例构造：`SerialBottleneckChain(r)`

- **顶点：** $v_0, v_1, \dots, v_r$ 串联。
- **第 $j$ 级（$j = 1, \dots, r$，连接 $v_{j-1} \to v_j$）：** 仅两条并联有向边：
  - 零费旁路 $b_j$：**容量 $= j$**，**费用 $= 0$**；
  - 主边 $e_j$：**容量 $= r + 1$**，**费用 $= +1$**（单位费用 $W = 1$）。
- **回流边（$v_r \to v_0$）：** 容量 $= r + 2$，费用 $= -(r + 1)$。
- **最优流：** 总流量 $F^* = r + 2$，其中 $f^*(b_j) = j$、$f^*(e_j) = r + 2 - j$（每条主边均严格需要承载正流量）。
- **完全健康的 $O(1)$-松弛起点（无任何极小初始松弛）：**
  $$f_0(b_j) = 0.5, \quad f_0(e_j) = 0.25 \quad (F_0 = 0.75).$$
- **可选背景组件（仅用于对数势能标度）：** 添加 $K_{\text{bg}} = 100 r^2$ 个全居中（$f = u/2$，零梯度、零最优流增量）的零费三角形，保持最大容量 $U \le r + 2$、单位费用 $W = 1$ 不变，并将总边数提升至 $m = 300 r^2 + 2r + 1 = \Theta(r^2)$。
- **精确 1D 归约：** 由于每级 $(b_j, e_j)$ 串联独立，给定标量总流量变化 $\Delta F$，每级内部分流 $\Delta b_j$ 与 $\Delta e_j = \Delta F - \Delta b_j$ 可解耦至 $10^{-14}$ 精度，守恒误差严格为 `0.0`。

---

## 3. 三步严格机理与 Lean 4 机证闭环（Module 33）

我们在 [Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean](lean_proofs/Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean) 中将反驳机理完整形式化为 4 条定理：

1. **定理 33.1（`serial_chain_premature_wall_slamming` — 过早贴壁压缩）：**
   当总流量 $F(t) \le j - 1$ 时，第 $j$ 级零费旁路 $b_j$ 的上松弛满足 $s_b^+ = j - f(b_j) \ge 1$，而并联主边 $e_j$ 的费用为 $+1$。沿环路 $(-e_j, +b_j)$ 达到势能驻点平衡时，主边下松弛 $s_e = f(e_j)$ 被势能梯度强行压入极小贴壁态：
   - 对 $\alpha$-幂势能（$\beta = 1 + \alpha > 0$）：$(s_e)^\beta \le \frac{\alpha}{a_t - \alpha}$；
   - 对对数势能（$\alpha = 1, \beta = 1$）：$s_e \le \frac{1}{a_t - 1}$。
   其中 $a_t = q / \mathrm{gap}_t \gg 1$（实测在 `K_bg = 100 r^2, r = 32` 下 `min_fe` 被压低至 `5.567e-06`）。

2. **定理 33.2（`trust_region_multiplicative_escape_cap` — 普适 $\ell_\infty$-信赖域乘法逃逸上限）：**
   对任意满足 $\ell_t \ge f_t(e)^{-1}$ 的障碍长度（对数障碍恒成立，$\alpha$-幂障碍在 $f_t(e) \le 1$ 时恒成立），**任何**满足 $|\ell_t \Delta f(e)| \le \frac{1}{4}$ 的 $\ell_\infty$-信赖域更新（无论来自精确 `BoxQuad`、Sherman、Hybrid，还是直接最小化真实势能的全知预言机）均必然服从单步乘法上限与 $k$ 步归纳上限：
   $$\frac{3}{4} f_t(e) \le f_{t+1}(e) \le \frac{5}{4} f_t(e), \qquad f_{t_0 + k}(e) \le \left(\frac{5}{4}\right)^k f_{t_0}(e).$$
   故只要 $\left(\frac{5}{4}\right)^K s_0 \le 1$，边 $e$ 从 $\le s_0$ 逃逸至 $> 1$ 至少耗费 $K + 1$ 步。

3. **定理 33.3（`serial_bottleneck_disjoint_epochs_lower_bound` — 互不相交的串行解锁纪元计数）：**
   对 $D$ 个严格递增的整数割阈值 $C_0 < C_1 < \dots < C_{D-1}$，由割守恒 $F(t) = f_b(i, t) + f_e(i, t)$ 与旁路容量界 $f_b(i, t) < C_i$，跨过阈值 $C_i + 1$ 必然要求 $f_e(i, \tau(i+1)) > 1$。而在进入第 $i$ 个纪元 $\tau(i)$ 时 $f_e(i, \tau(i)) \le s_0$。逐纪元归纳并伸缩求和即证：
   $$T \ge \tau(D) - \tau(0) \ge D \cdot (K + 1).$$

4. **定理 33.4（`tight_refutation_of_polylog_outer_iterations_alpha_and_log` — 双势能紧匹配与总时间壁垒）：**
   取 $r = 2d \ge 2$、$D = d$（覆盖后半段 $r/2$ 个顺序解锁阈值）：
   - **$\alpha$-幂体制（$K_{\text{bg}} = 0, m = 4d + 1$）：**
     $$T \ge \frac{m - 1}{4}(K + 1) = \Omega(m \log m), \qquad m \cdot T \ge \frac{m(m - 1)}{4}(K + 1) = \Omega(m^2 \log m).$$
   - **对数障碍体制（$K_{\text{bg}} = 100 r^2, m = 1200 d^2 + 4d + 1 \le 1212 d^2$）：**
     $$T \ge \frac{\sqrt{m}}{2\sqrt{303}}(K + 1) = \Omega(\sqrt{m} \log m), \qquad m \cdot T \ge \frac{m\sqrt{m}}{2\sqrt{303}}(K + 1) = \Omega(m^{3/2} \log m).$$

---

## 4. 精确数值实测证据（零早停，目标 `gap < 0.05`）

运行 [verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py](verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py)（全部断言通过，exit 0）：

### 实验 1：纯 `SerialBottleneckChain(r)`（$K_{\text{bg}} = 0, m = 2r + 1, U \le r + 2, W = 1$）

| $r$ | $m = 2r+1$ | `Alpha-BQ` | `Alpha-OMNI`（全知 $\Phi_\alpha$） | `LogBQ(20m)` | `LogBQ(2m)` | `LogBQ(m+√m)` |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 9 | 39 | 39 | 32 | 32 | 34 |
| 8 | 17 | 143 | 146 | 75 | 39 | 41 |
| 12 | 25 | 254 | 256 | 121 | 44 | 46 |
| 16 | 33 | 354 | 359 | 159 | 47 | 49 |
| 24 | 49 | 552 | 556 | 224 | 52 | 54 |
| 32 | 65 | **736** | **741** | **276** | 55 | 58 |

> **关键观察：** `Alpha-OMNI`（全知最小化真实 $\Phi_\alpha$）甚至略慢于 `Alpha-BQ`（`741` vs `736`），在 $m = 65$ 上已超 $11m$ 步，彻底坐实 $\Omega(m \log m)$；而在 $K_{\text{bg}} = 0$ 时，`LogBQ(2m)` 与 `LogBQ(m+√m)` 的 $a_t \approx \Theta(r / r^2) = \Theta(1/r)$ 过小而暂未触发深度贴壁——这正是实验 2 揭示 $\Omega(\sqrt{m}\log m)$ 紧界的关键！

### 实验 2：`SerialBottleneckChain(r) + K_bg = 100 r^2`（$m = 300 r^2 + 2r + 1 = \Theta(r^2), r = \Theta(\sqrt{m}), U \le r + 2$）

| $r$ | $m$ | `LogBQ(2m)` | `LogBQ(m+√m)` | `min_fe(2m)`（贴壁深度） | `iters / √m` |
|---:|---:|---:|---:|---:|---:|
| 4 | 4,809 | 32 | 32 | `1.806e-01` | `0.461` |
| 8 | 19,217 | 129 | 123 | `8.773e-05` | `0.931` |
| 12 | 43,225 | 269 | 251 | `3.993e-05` | `1.294` |
| 16 | 76,833 | 416 | 386 | `2.213e-05` | `1.501` |
| 24 | 172,849 | 712 | 658 | `1.003e-05` | `1.713` |
| 32 | 307,265 | **1007** | **931** | **`5.567e-06`** | **`1.817`** |

> **关键观察：** 一旦 $q = \Theta(m) = \Theta(r^2)$ 匹配链的初始对偶间隙 $\Theta(r^2)$，$a_t = q/\mathrm{gap}_t$ 立即跃升至 $\Theta(r^2)$，所有未解锁主边 $e_j$ 被瞬间压至 `min_fe = 5.567e-06`，`LogBQ(2m)` 与 `LogBQ(m+√m)` 均呈现严格的 $\Omega(\sqrt{m}\log m)$ 增长（`iters / √m` 单调爬升 `0.461 -> 0.931 -> 1.294 -> 1.501 -> 1.713 -> 1.817`），与 Module 31 的 $O(\sqrt{m}\log(mU))$ 上界完全咬合！

---

## 5. 对 Route 1 全局战略的决定性意义

本次 New-P0 裁决为整条 `BoxQuad`（及一般 $\ell_\infty$-信赖域障碍 IPM）路线画出了清晰、不可逾越的理论边界，避免我们在注定无法产出 $O(m\,\mathrm{polylog}\,n)$ 的内层静态 `BoxQuad` 求解器（原 P1/P2）上空耗精力：

1. **终结“纯静态稠密 `BoxQuad` 达到 $O(m\,\mathrm{polylog}\,n)$”路线：**
   任何每步花费 $\Omega(m)$ 时间的静态 $\ell_\infty$-信赖域障碍 IPM（无论内层是否精确求解 `BoxQuad`、是否使用分段线性近似、甚至即使每步免费给出真实势能的全局 $\ell_\infty$-箱内最优解），在最简单的线性容量串并联图上都存在无法突破的总时间下界：
   - $\Phi_\alpha$：$\Omega(m^2 \log m)$（外层 $\Omega(m \log m)$ 紧匹配 Module 30）；
   - $\Phi_{\log}$：$\Omega(m^{3/2} \log m)$（外层 $\Omega(\sqrt{m} \log m)$ 紧匹配 Module 31）。
2. **深刻揭示 CKL+22 与真 $O(m\,\mathrm{polylog}\,n)$ 最大流之间的本质鸿沟：**
   CKL+22 之所以在 $\Omega(m)$ 级别外层步数下仍能做到 $m^{1+o(1)}$，本质在于它用动态树数据结构实现了**每步亚线性/稀疏更新**（单步仅修改 $m^{o(1)}$ 条边，从而将 $\Omega(m)$ 次局部解锁摊销进 $m^{1+o(1)}$ 总时间）。
3. **未来通向真 $O(m\,\mathrm{polylog}\,n)$ 最大流仅剩两条数学上未被排除的根本出路：**
   - **出路 A（突破动态稀疏步数据结构壁垒）：** 保留稀疏局部更新（允许 $\Omega(m)$ 次局部步），但用**非递归 / 零深度放大**的数据结构将 CKL+22 的 $m^{o(1)}$ 均摊步成本压缩至 $\mathrm{polylog}\,n$（回到我们 Module 17 / 21 / 23 / 27 刻画的结构性障碍）。
   - **出路 B（彻底抛弃“过早贴壁 + $\ell_\infty$-信赖域乘法锁”的障碍 IPM 框架）：** 设计**无贴壁锁定**的连续/组合算法——例如允许大步长精确线搜索/活动集跳越（跳出 $f(e_j) \le \frac{5}{4} f(e_j)$ 的乘法枷锁，如精确流/势能重设、自适应零壁垒截断或非内点加速割流框架），使得未来尚未激活的边不会被当前对偶势能压入 $10^{-6}$ 的障碍深井中。
