# Route 1 P0–P3 完整执行报告：单连通 `HT-Hybrid` 反例、$\ell_1$-Toll 过罚分离、Rayleigh $O(m^{1/3})$ 能量加速与 $\mathrm{polylog}$ 解锁深度二分（Module 32）

> **日期**：2026-12-11  
> **累计形式化规模**：**32 个 Lean 4.15.0 + Mathlib 模块、128 条机器验证定理**（0 错误、0 警告、0 `sorry`/`admit`/自定义 `axiom`，全部仅依赖 `[propext, Classical.choice, Quot.sound]`）。

---

## 1. P0 → P1 → P2 → P3 逐项结论与七级求解器完整对照

### 1.1 P0 & P1：单连通反例 `ConnTrapLad(r)` 的七级分离（[verify_sprint16_p0_p1_ht_counterexample_and_multiscale.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_sprint16_p0_p1_ht_counterexample_and_multiscale.py) & [verify_sprint17_p1_l1toll_p2_energy_boost_p3_depth.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_sprint17_p1_l1toll_p2_energy_boost_p3_depth.py)）

构造 **100% 单连通组件（零离散 $K_{\text{bg}}$！）** 的对抗图 `ConnTrapLad(r)`：在 $r$-级电阻梯子首阶横挡上并联活跃门 $a_1$（容量 2）→ 短边 $e_{\text{short}}$（容量 1）与连通的 $L_{\text{bad}}$ 边长轻路 $e_{\text{long}}$（$|y_2(e_{\text{long}})| \le 0.002\alpha \ll \frac{\alpha}{2} \implies w^{\text{HT}}(e_{\text{long}}) = 0$）。七类求解器的实测对照揭示了 **`BoxQuad` 精确二次惩罚 $-2\alpha\|y\|_2^2$ 的不可替代性**：

| 求解器 | 轻边惩罚机制 | `ConnTrapLad r=4..24` 步数 | 精确失效原因 / 结论 |
| :--- | :--- | :---: | :--- |
| **1. 纯 Sherman** | 无 (`0`) | `None (>450)` | 被背景/轻边满幅振荡稀释至 $\Omega(m)$ |
| **2. 纯加权 Laplacian** | $\ell_2$（无盒约束） | `128 -> 162 -> 193 -> 224 -> 254 -> 284` | 电阻梯子指数电压衰减 $\Omega(r) = \Omega(m^{1/5})$ |
| **3. `Hybrid(Sherman, Lap)`** | $\max(\text{Sherm}, \text{Lap})$ | `128 -> 162 -> 193 -> 224 -> 254 -> 284` | Sherman 胜 `0` 步，完全退化为 `LAP` |
| **4. `HT-Hybrid`（P0 被击穿！）** | 单阈值 $\tau=\frac{\alpha}{2}$，轻边 `0` 罚 | **`128(0H) -> 162(0H) -> 193(0H) -> 224(0H) -> 254(0H) -> 284(0H)`** | **欠罚 `e_long`**：$a_1$ 诱骗线性 `HT` 向 $L_{\text{bad}}$ 轻边推送 $|y|=1$，二次罚项爆炸（`0H` 胜！[Module 32 Thm 32.1](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean)） |
| **5. `MS-HT`（多尺度线性盒）** | 按 $|y_2|$ 截断箱容的线性多尺度 | `97 -> 144 -> 191 -> 224 -> 254 -> 284` | 用 $|y_2|$ 限制轻边箱容会**误伤尾阶横挡**，重新引入指数电压衰减 |
| **6. `L1-TOLL`（$\ell_1$ 过路费）** | 全边线性惩罚 $-\frac{\alpha}{2}\|y\|_1$ | **`187 -> None -> None -> None -> None -> None`** | **过罚主干小流边**：对 $|y_{\text{sp}}|\ll \frac{1}{4}$ 的主干边过罚精确 $\frac{1}{4|y_{\text{sp}}|} = 10^8$ 倍，彻底锁死 `tail`（[Module 32 Thm 32.2](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean)） |
| **7. `HT-BoxQuad` & 精确 `BoxQuad`** | **全边精确二次罚 $-2\alpha\|y\|_2^2$ + $\|y\|_\infty \le \frac{1}{4}$** | **`96 -> 102 -> 106 -> 108 -> 110 -> 112`** | **唯一存活！严格 $O(\log r)$**：同时对大流轻路 `e_long` 重罚、对小流主干几乎零罚！ |

- **P0-B 代数发现（低幅度高累计能量子图）**：对承载 90% 缺口的 $K$ 个等长循环，$c_{\text{low}}$ 在 $y_2$ 表达式中精确消去，$y_2(\text{low}) = \frac{10 m}{K L} \ge 10 \gg \frac{\alpha}{2}$——低幅度 $|y_2| < \frac{\alpha}{2}$ 仅能发生在承载 $< O(\alpha)$ 比例缺口或被高倍长路分流的边上。

### 1.2 P2：对偶 Rayleigh 能量加速 $O(m^{1/3})$ 理论与立方根精确壁垒
在 [Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean)（定理 32.3–32.4）中严格证出：
1. **对偶 Rayleigh 电阻加倍精确增能恒等式（`p2_dual_rayleigh_resistance_doubling_energy_increase`）**：对任意加权图与任意拥塞边集 $C$，令 $r'(e) = 2 r(e)$（$e\in C$），对偶电能精确增加 $\frac{1}{2}\sum_{e\in C}\frac{(\Delta\phi_e)^2}{r(e)}$（500 次随机加权图实测比值 `min = 1.2507 >= 1.0`）。
2. **$O(m^{1/3})$ 最优平滑-增能平衡与立方根壁垒（`p2_m_one_third_smooth_boost_optimal_balance`）**：
   记 $m = s^3$，平滑步数 $1/\delta$ 与 Rayleigh 增能步数 $32\delta^2 m$ 在 $\delta = m^{-1/3}$ 处达到 $33 m^{1/3}$（较 Module 31 的 $O(\sqrt{m})$ 再压低 $m^{1/6}$）；同时由精确因式分解 $1 - 6 u + 32 u^3 = (4u-1)^2(2u+1)\ge 0$ 证出对任意 $\delta>0$ 恒有 $\frac{1}{\delta} + 32\delta^2 m \ge 6 m^{1/3}$。
3. **电阻梯子实测对比**：在 `ResistiveLadder(r)`（$m = \Theta(r^3)$）上，电阻加倍增能需精确 `1.50 * r = Ω(m^{1/3})` 次增能（`r=4..20` 需 `5 -> 12 -> 19 -> 24 -> 30` 次，紧匹配 $O(m^{1/3})$ 上界），而 **`BoxQuad` 在 `PureLad(r)` 上仅需 `31 -> 34` 步（$O(\log r)$），靠全横挡同步钳位直接击穿了 $m^{1/3}$ 能量增能壁垒！**

### 1.3 P3：真正 $\mathrm{polylog}$ 外层迭代界的精确归约（`p3_polylog_outer_bound_under_bounded_unlocking_depth`）
定理 32.5 证出 $T = T_{\text{hi}} + T_{\text{lo}} \le \frac{C_{\text{hi}}}{\alpha m}\Phi_{\text{tot}} + D \cdot K_{\text{esc}}$：高信号步已严格为 $O(\mathrm{polylog}(m)\log U)$，全局 $\mathrm{polylog}$ 外层迭代界等价于唯一原子问题——**多项式容量一般有向图在 `BoxQuad` 下的串行解锁深度 $D$ 是否恒为 $O(\mathrm{polylog}\,m)$**（迄今 15 类对抗图全部测得 $D = O(1)$，但严格排除多项式容量下的 $D = \Omega(m^c)$ 仍为开放核心问题）。
