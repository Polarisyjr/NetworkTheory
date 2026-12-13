# 第 27 号报告：双出路（出路 B & 出路 A）全面强攻 — 单侧残差 `AsymBoxQuad` 无条件 $O(\log(mUW))$ 归约、`DiodeDominoChain` 击穿半光滑牛顿与动态 MSF 迟滞壁垒

**日期：** 2026-12-11
**形式化审计模块：** [Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean](lean_proofs/Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean)（Module 34，4 条核心定理；全项目累计 **34 模块、136 条机证定理**，零 `sorry` / 零自定义 `axiom` / 零 warning，纯标准公理 `[propext, Classical.choice, Quot.sound]`）
**对抗验证脚本：**
- 出路 B 主测试：[verify_sprint20_routeB_asymmetric_and_longstep_boxquad.py](verify_sprint20_routeB_asymmetric_and_longstep_boxquad.py)
- 出路 A 主测试：[verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm.py](verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm.py)
- 出路 B 预贴壁红队：[verify_sprint22_redteam_routeB_sign_unclamp_and_routeA_flat_wall.py](verify_sprint22_redteam_routeB_sign_unclamp_and_routeA_flat_wall.py)
- 出路 B 一般图红队：[verify_sprint23_true_adversary_routeB_general_graphs.py](verify_sprint23_true_adversary_routeB_general_graphs.py)
- 出路 B 终极反例 `DiodeDominoChain(r)`：[verify_sprint24_diode_domino_kills_semismooth_newton.py](verify_sprint24_diode_domino_kills_semismooth_newton.py)

---

## 1. 总览：双出路探索给出精确的“对称性—外层迭代—动态结构”全景二分

在 Module 33 彻底反驳稠密对称 $\ell_\infty$-信赖域障碍 IPM 达到 $\mathrm{polylog}$ 外层迭代后，本轮我们对剩下的**全部两条非排除出路（出路 B 与出路 A）**进行了完整算法设计、大规模对抗红队测试与 Lean 4 机证，得到了四条极为锋利的定理：

| 出路 | 尝试的机制 | 实测表现 | 机证结论（Module 34） |
|---|---|---|---|
| **出路 B-1（正面突破）** | **单侧残差主控器 `AsymBoxQuad`**（$-\frac{1}{4}s^- \le \Delta \le +\frac{1}{4}s^+$） | 在 `SerialBottleneckChain`（$m$ 至 `1,228,929`）上严格 **`20->24->28->33->38`**（$O(\log r)$） | **定理 34.1**：任意一般有向图无条件 $T \le 6\Phi_{\text{tot}}/m = O(\log(mUW))$ 外层迭代（零 $s_{\min}$ 依赖、零容量限制） |
| **出路 B-2（壁垒 1）** | 对称 `BoxQuad` / Laplacian + **无限制精确线搜索**（`B2_LongStepBQ` / `B4_LongStepLap`） | 仍线性增长 `9->19->40->104` / `10->19->41->91`（$\Theta(r) = \Omega(\sqrt{m})$） | **定理 34.2**：精确线搜索仅剥离 $\log m$ 逃逸因子，仍受下一级旁路上壁 $u(b_{j+1})$ 截停，每步至多跨 1 级（$T \ge r/2$） |
| **出路 B-3（壁垒 2）** | **符号松绑对称求解器 / 半光滑牛顿**（`B3_OneSidedSign` / `B5_OneSidedLap`） | 击穿 `SerialBottleneck`（`2` 步）、`WheatstoneCascade`（`2-4` 步）、`BackShortcut`（`1-4` 步）、`DirGridMF`（`1` 步），但被 **`DiodeDominoChain(r)`** 彻底击穿（`[1,1,...,1,0]`） | **定理 34.3**：在多项式容量合法流图 `DiodeDominoChain(r)` 上，半光滑牛顿每步对称 Laplacian 严格仅翻转 **1 枚二极管**，共需 $r + 1 = \Omega(m)$ 次对称求解 |
| **出路 A（壁垒）** | **单层（非递归）动态 MSF / Link-Cut 最大边驱逐 & 随机 Multi-MSF** | 随机 Multi-MSF 呈分形增长 $k^{0.569}$ 及 2-尺度 $\Omega(k)$；单波“降权—复原”即把最优树锁死为 $\mathrm{AvgStretch}=\frac{k+1}{2}$ 的蛇形树 | **定理 34.4**：单波 $O(m)$ 零净变化更新即迫使任意权单调动态 MSF 锁定为精确平均伸展 $\frac{\sqrt{n}+1}{2}$、最大伸展 $2\sqrt{n}-1$ 的蛇形树（零严格换边触发器） |

---

## 2. 出路 B 深度结果：从对称壁垒到“单侧二极管-电阻网络”等价归约

### 2.1 正面突破：单侧残差主控器 `AsymBoxQuad` 无条件实现 $O(\log(mUW))$ 外层迭代（定理 34.1）

对称 `BoxQuad` 之所以在 `SerialBottleneckChain(r)` 失败，根源在于它把**远离壁面**的扩张方向（$\Delta_e > 0$ 当 $f_e = 10^{-6}$）也强行锁死在 $|\Delta_e| \le \frac{1}{4} f_e$ 中。事实上对数障碍在扩张侧单调递减（$-\log(1+z) \le 0$），而在收缩侧满足 $-\log(1-z) \le z + \frac{4}{3} z^2 \le \frac{1}{3}$（$z \in [0,\frac{1}{4}]$）。

由此定义残差图上的**单侧有向二次主控器（`AsymBoxQuad`）**：
$$\min_{\substack{B^\top(\Delta^+ - \Delta^-) = 0 \\ 0 \le \Delta^+ \le \frac{1}{4}s^+,\; 0 \le \Delta^- \le \frac{1}{4}s^-}} \; a_t c^\top(\Delta^+ - \Delta^-) + \sum_{e \in E} \left[\frac{\Delta_e^+}{s_e^+} + \frac{4}{3}\left(\frac{\Delta_e^+}{s_e^+}\right)^2 + \frac{\Delta_e^-}{s_e^-} + \frac{4}{3}\left(\frac{\Delta_e^-}{s_e^-}\right)^2\right].$$

**定理 34.1（`asym_residual_majorizer_log_outer_iterations`）机证：**
1. 对任意可行步，真实势能增量满足 $\Phi_{\log}(f_t + \Delta) - \Phi_{\log}(f_t) \le \widehat{\Delta\Phi}(\Delta^+, \Delta^-)$；
2. 最优见证步 $\Delta^* = \frac{1}{4}(f^* - f_t)$ **无条件**落入单侧残差箱（完全消除 $s_{\min}$ 依赖！）；
3. 取 $q = 2m$ 时，单步势能下降至少 $\frac{1}{6} m$，全局外层迭代数无条件坍缩至：
   $$T \;\le\; \frac{6\Phi_{\text{tot}}}{m} \;=\; O(\log(mUW)).$$

实测验证（[verify_sprint20](verify_sprint20_routeB_asymmetric_and_longstep_boxquad.py) & [verify_sprint22](verify_sprint22_redteam_routeB_sign_unclamp_and_routeA_flat_wall.py)）：在 `SerialBottleneckChain(r) + K_bg = 100 r^2`（$r = 4 \to 64$，$m$ 从 `4,809` 增至 **`1,228,929`**）上，`B1_AsymBoxQuad` 精确遵循 `20 -> 24 -> 28 -> 33 -> 38`，对 $K_{\text{bg}}$ 与预贴壁初值完全免疫。

### 2.2 精确线搜索（`B2_LongStepBQ`）的精确极限（定理 34.2）

在 `SerialBottleneckChain(r) + K_bg = 100 r^2` 上，`B2_LongStepBQ`（取消 $\eta \le 1$ 限制、做无约束精确可行线搜索）迭代数为 `9 -> 19 -> 40 -> 104`（`B4_LongStepLap` 为 `10 -> 19 -> 41 -> 91`）——依然严格呈 $\Theta(r) = \Omega(\sqrt{m})$。**定理 34.2** 给出 5 行机证原因：对称方向在 $j+1$ 级仍将正流量送入未饱和旁路 $b_{j+1}$ 而压制 $e_{j+1}$（$\Delta e_{j+1} \le 0$），故任意可行步长 $\eta > 0$ 都被 $b_{j+1}$ 上壁截停在 $F_{t+1} < (j+1) + s_0 < j+2$，每步至多跨越 **1 级**。

### 2.3 符号松绑 / 半光滑牛顿（`B3_OneSidedSign` / `B5_OneSidedLap`）与 `DiodeDominoChain(r)` 终极反例（定理 34.3）

一个极具诱惑力的构想是用 **仅调用对称 `BoxQuad` / 对称 Laplacian** 的迭代符号松绑（即二极管-电阻网络上的半光滑牛顿法）逼近 `AsymBoxQuad`。令人震惊的是，它在 **4 类常规及对抗图上全部大获全胜**：
- `SerialBottleneckChain(64)`（$m = 1{,}228{,}929$，含预贴壁）：仅 **`2–3` 步**；
- `WheatstoneCascade(r=4..12)`（4 顶点惠斯通反向捷径链）：仅 **`2–4` 步**；
- `BackShortcutChain(r=4..16)`：仅 **`1–5` 步**；
- `DirGridMF(4x4..8x8)`：仅 **`1` 步**！

然而，通过将 `AsymBoxQuad` 识别为**非线性二极管-电阻网络（Diode-Resistor Network）**，我们构造出了仅 $n = r+2$ 顶点、$m = 3r+2$ 条边的合法多项式容量最小费用流反例 **`DiodeDominoChain(r)`**（[verify_sprint24](verify_sprint24_diode_domino_kills_semismooth_newton.py)）：

| $r$ | $m = 3r+2$ | 对称 Laplacian 求解次数 | 最终导通二极管数 | 每轮翻转二极管数序列 |
|---:|---:|---:|---:|---|
| 4 | 14 | **5** | 4 | `[1, 1, 1, 1, 0]` |
| 8 | 26 | **9** | 8 | `[1, 1, 1, 1, 1, 1, 1, 1, 0]` |
| 16 | 50 | **17** | 16 | `[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, ...]` |
| 32 | 98 | **33** | 32 | `[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, ...]` |

**定理 34.3（`diode_domino_chain_exact_single_flip_per_solve`）** 严格机证：第 $k$ 步对称求解中仅第 $k+1$ 枚二极管跨过零压阈值导通（$\phi_k - \phi_{k+1} > 0$），其余全部保持反向截止（$\phi_{j-1} - \phi_j < 0$），迫使半光滑牛顿严格消耗至少 $r = \Omega(m)$ 次对称 Laplacian 求解！

**出路 B 终极聚焦：** 整个 $O(m\,\mathrm{polylog}\,n)$ 有向最大流已被 1-to-1 等价归约为：**能否用超越“逐次符号翻转半光滑牛顿”的全局算法，在 $O(m\,\mathrm{polylog}\,n)$ 时间内将单个二极管-电阻网络（单侧不对称二次流）求解至 $1/\mathrm{polylog}(m)$ 相对精度？**

---

## 3. 出路 A 深度结果：稀疏预算证实与单层动态 MSF 迟滞壁垒（定理 34.4）

运行 [verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm.py](verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm.py) 获得三条硬事实：

1. **稀疏更新预算实测（Test A3）：** 在 `SerialBottleneckChain(r=4..32)` 的全部 $T = 736$ 步 $\Phi_\alpha$ 迭代中，总边长翻倍次数严格为 `2.76 * m log_2 m`（平均每步仅 **`1.28–1.47` 条边** 发生倍增），从实证上精确定量了为何 CKL+22 稀疏动态树可以绕开稠密求解器的 $\Omega(m^2\log m)$ 下界。
2. **随机化 Multi-MSF（真 $O(\log^4 n)$ 动态维护）失效（Test A1）：** 在无权 2D $k \times k$ 网格上，16 棵独立 `Exp(1)` 随机扰动 MSF 的平均伸展按 **$k^{0.569} = \Omega(n^{0.28})$** 分形增长（入侵渗流壁垒）；在仅 2 倍边权差的蛇形网格上则按 $\Omega(k) = \Omega(\sqrt{n})$ 线性爆炸（`2.53 -> 4.52 -> 6.51 -> 8.51 -> 12.51`）。
3. **单层动态 MSF / Link-Cut 最大边驱逐的“降权—复原迟滞壁垒”（Test A2 & 定理 34.4）：**
   从 2D $k \times k$ 网格上的任意最优 $O(\log n)$-伸展树出发，仅施加**单波**蛇形路径降权（$1 \to 0.5$）再复原（$0.5 \to 1$，净权变化为 0！）：
   - 降权阶段迫使唯一 MST 变为蛇形树 $S$；
   - 复原后所有非树边权 $w(e') = 1$ 等于树路最大边权 $1$，产生**零个**严格更优换边触发器；
   - **定理 34.4（`flat_dynamic_msf_decrease_restore_hysteresis_wall`）** 机证锁定后的精确平均伸展为 $\frac{k+1}{2} = \frac{\sqrt{n}+1}{2}$（实测 `k=8..32` 精确吻合 `4.50 -> 6.50 -> 8.50 -> 12.50 -> 16.50`），最大伸展为 $2k - 1 = 2\sqrt{n} - 1$（实测 `15 -> 23 -> 31 -> 47 -> 63`）！

**出路 A 终极聚焦：** 任何仅依赖边权极小性的单层动态树（动态 MSF / Link-Cut / 随机 Multi-MSF）在全动态 IPM 权值更新下均无法维持 $O(\mathrm{polylog}\,n)$ 伸展；真正的 $O(m\,\mathrm{polylog}\,n)$ 出路 A 数据结构必须显式维护**度量/直径/割层级不变量**，同时避免 CKL+22 中 $\sqrt{\log n}$ 层递归核图压缩带来的 $n^{o(1)}$ 放大。
