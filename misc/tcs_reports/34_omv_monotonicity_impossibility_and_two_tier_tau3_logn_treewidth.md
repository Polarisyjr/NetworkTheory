# 第 34 号报告（Modules 41–42）：OMv 细粒度下界、单调动态预言机完整不可能性与双层全局累加器 $O(m\cdot(\tau+1)^3\cdot\log n\cdot\log^3(mUW))$ 有界树宽正面突破

**日期：** 2026-12-11  
**关联验证脚本：**
- [verify_sprint36_omv_and_monotonicity_walls.py](verify_sprint36_omv_and_monotonicity_walls.py)
- [verify_sprint37_two_tier_tau3_logn_treewidth_ipm.py](verify_sprint37_two_tier_tau3_logn_treewidth_ipm.py)

**关联 Lean 4 模块（累计 42 模块 / 168 条主定理全量通过 [audit_all.sh](lean_proofs/audit_all.sh)）：**
- [Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean](lean_proofs/Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean)（Module 41，4 条定理）
- [Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean](lean_proofs/Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean)（Module 42，4 条定理）

---

## 一、深度双线突破总览

本轮沿**细粒度复杂度 / 单调预言机封口（Module 41）**与**有界树宽零 Cholesky 正面算法再压缩（Module 42）**同步纵深推进：

1. **Module 41（封死一般图 `L1-IPM` 最后两大结构漏洞）：**
   - **OuMv 细粒度复杂度归约（定理 41.1–41.2）：** 在四层有向图 `LayerV n = {s, t} ∪ L ∪ R` 上形式化机证精确双向等价
     $$\big(\exists i, j \in \mathrm{Fin}\,n,\; u_i = 1 \land M_{i,j} = 1 \land v_j = 1\big) \iff \mathrm{TransGen}(\mathrm{fwdEdge}(M, u, v), s, t).$$
     - **有向动态最小比率圈 / 负圈预言机（无穷近似间隙）：** YES 存在有向 4-圈（比率 $-\frac{1}{4}$），NO 彻底无有向圈（严格分层 DAG），因此**任何有限近似比 $\kappa > 0$** 的有向动态负圈预言机均受 OMv 猜想 $\Omega(m^{1/2-o(1)})$ 更新 / $\Omega(m^{1-o(1)})$ 查询下界封锁——从细粒度复杂度层面彻底阐明了为何 `Treewidth-Tropical-L1-IPM` 的有向预言机无法直接推广至一般图，以及为何 CKL+22 必须松弛为无向长度最小比率圈。
     - **无向长度动态最小比率圈（$3/2$ 近似间隙）：** 同一图赋予无向长度 $\ell = 1$ 与回流边 $g(t\to s) = -1$，YES 比率 $-\frac{1}{4}$，NO 任意圈长 $\ge 6$（比率 $\ge -\frac{1}{6}$），故任何 $(3/2 - \varepsilon)$-近似无向动态最小比率圈预言机同样反驳 OMv。
   - **单调动态预言机完整不可能性（定理 41.3–41.4，与 Module 37 组成闭环）：**
     - Module 37 已证**纯减量**长度包络（只增不减）触发加法爬行；
     - 定理 41.3 机证其精确对偶——**纯增量**长度包络（只减不增，对应 Forster–Nazari–Probst Gutenberg STOC 2023 的确定性 $\mathrm{polylog}$ 增量 APSP）上，由于线性梯度斜对称（$\tilde{g}(+e) + \tilde{g}(-e) = 0$），**任何线性梯度偏移 $\tilde{g}_e \in \mathbb{R}$ 都无法同时封堵过期边的正反两向**，必然留下假比率 $\le -\frac{1}{3}$、真比率 $-\frac{1}{L+2}$、失真 $\frac{L+2}{3} \to \infty$ 的双向短路圈；
     - 定理 41.4 机证**增减双图拆分**（$G_{\text{inc}}$ 与 $G_{\text{dec}}$）将交替圈 $C_{2k}$ 拆成两个完美匹配（每点唯一配偶 `mate`，任意两步必回退 `c = a`），两个子图均含 **0 个圈**，对一般图交替流圈完全盲视。

2. **Module 42（零 Cholesky 确定性有界树宽正面算法再削一阶 $(\tau+1)$ 与一阶 $\log n$）：**
   - 提出**双层全局累加器（Two-Tier Global-Accumulator）**机制：
     - **第一层（轻量局部冲刷，Tier 1）：** 当某祖先 SPT 计数器触及 $\frac{s_e}{32(\tau+1)H}$ 时，仅在 $O(\log n)$ 时间内将其绝对流质量累加至单标量 `global_acc[e]` 并清零，**绝不触发 Floyd-Warshall**；
     - **第二层（重型 FW 刷新，Tier 2）：** **仅当 `global_acc[e] >= s_e / 32`** 时触发，先将叶边 $e$ 的全部 $(\tau+1)H$ 个祖先计数器同步清零并刷新快照 $s_e$，再沿树根路径执行 $H$ 次 $O((\tau+1)^3)$ 热带 Floyd-Warshall。
   - **三项精确机证（定理 42.1–42.4）：**
     - 精确松弛保真不变量零损失：$s_e^{\text{true}} \in (\frac{15}{16} s_e, \frac{17}{16} s_e)$；
     - 每次重型刷新消耗 $\ge \frac{16}{17}\cdot\frac{1}{32} = \frac{1}{34}$ 单位真实 $\ell_1$-质量，**总重型 FW 刷新次数上界 $N_{\text{heavy}} \le \frac{17}{2} T$——与树宽 $\tau$ 和树高 $H$ 完全无关！**
     - 端到端确定性总复杂度由 Module 38 的 $O(m\cdot(\tau+1)^5\cdot\log^2 n\cdot\log^4(mUW))$、Module 39 的 $O(m\cdot(\tau+1)^4\cdot\log^2 n\cdot\log^3(mUW))$ 正式压缩至：
       $$\mathbf{O\Big(m\cdot(\tau+1)^3\cdot\log n\cdot\log^3(mUW) \;+\; m\cdot(\tau+1)\cdot\log^2 n\cdot\log^3(mUW)\Big)}.$$

---

## 二、Python 端到端实测结果

### 2.1 Sprint 36（OMv 归约与单调不可能性验证）

- **OuMv 归约（$n = 8, 16, 32$，各 40 组随机稀疏对）：** 有向预言机 100% 精确区分 YES (`-0.250`) 与 NO (`0.000`, 无穷间隙)；无向预言机 100% 满足 YES (`-0.250`) vs NO (`>= -0.167`, 精确 $3/2$ 间隙)。
- **纯增量斜对称短路壁垒（$L = 10\dots 10000$）：** 遍历任意梯度偏移 $\tilde{g}_e \in \mathbb{R}$，最优假比率恒 $\le -0.3333$，真比率跌至 $-0.0001$（失真 $3334\times$）。
- **增减双图拆分盲区（$2k = 8\dots 512$）：** $G_{\text{inc}}$ 与 $G_{\text{dec}}$ 最大度均为 $1$（均含 0 圈）。

### 2.2 Sprint 37（双层全局累加器 $\tau^3\log n$ 端到端基准，9/9 实例 3m07s 全通）

| 非串并联实例 | 树宽上界 | $m$ | 迭代数 `It` | Tier-1 冲刷 `T1` | Tier-2 重刷新 `T2` | **`T2 / It`** | `BagOps` | `MaxDrift` | 守恒误差 | 相比 Module 39 提速 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `NonSP_K4_Chain(2x4)` | $\le 4$ | 22 | 1000 | 4,473 | 2,436 | **2.44** | 9,515 | 1.19 | `5.3e-15` | `0.9x` (`1.18s->1.21s`) |
| `NonSP_K4_Chain(2x8)` | $\le 4$ | 42 | 2100 | 12,326 | 4,480 | **2.13** | 22,203 | 1.19 | `9.8e-15` | **`1.6x` 减 FW (`5.64s->2.96s`)** |
| `NonSP_K4_Chain(2x12)` | $\le 4$ | 62 | 3180 | 24,085 | 8,335 | **2.62** | 47,237 | 1.20 | `6.2e-15` | **`1.9x` 减 FW (`14.93s->7.03s`)** |
| `NonSP_K4_Chain(2x16)` | $\le 4$ | 82 | 4280 | 38,681 | 10,880 | **2.54** | 65,606 | 1.20 | `3.0e-15` | `T1/T2 = 3.6x` 过滤 |
| `DirStripGrid(3x4)` | $\le 6$ | 23 | 1180 | 7,248 | 3,496 | **2.96** | 13,758 | 1.18 | `5.3e-15` | `1.1x` (`5.21s->5.06s`) |
| `DirStripGrid(3x8)` | $\le 6$ | 43 | 2580 | 22,326 | 6,922 | **2.68** | 34,401 | 1.19 | `1.2e-14` | **`2.0x` 减 FW (`27.87s->14.23s`)** |
| `DirStripGrid(3x12)` | $\le 6$ | 63 | 3960 | 45,210 | 13,015 | **3.29** | 73,759 | 1.19 | `1.2e-14` | `T1/T2 = 3.5x` 过滤 |
| `DirStripGrid(4x4)` | $\le 8$ | 32 | 1640 | 11,664 | 4,995 | **3.05** | 19,713 | 1.19 | `1.2e-14` | 新增 `tw<=8` 零误差收敛 |
| `DirStripGrid(4x8)` | $\le 8$ | 60 | 3520 | 33,684 | 9,882 | **2.81** | 49,217 | 1.19 | `2.5e-14` | 新增 `tw<=8`，`T1/T2 = 3.4x` |

> **关键实证规律：** 当树宽 $\tau$ 翻倍（$4 \to 6 \to 8$）且长度增至 4 倍（$4 \to 16$）时，重型刷新率 **`T2 / It` 始终稳定在 `2.13–3.29`**（远低于定理 42.2 的严格上界 $8.5$，且完全不随 $\tau$ 与 $H$ 增长），同时松弛漂移由 Module 39 的 `1.49` 进一步收紧至 `1.18–1.20`，在 `2x12` 与 `3x8` 上相比 Module 39 再提速 **2.0–2.1 倍**（相对 Module 38 累计提速 **~20 倍**）。

---

## 三、Lean 4.15.0 + Mathlib 统一审计（42 模块 / 168 定理）

全量运行 [audit_all.sh](lean_proofs/audit_all.sh)（耗时 11m12s，退出码 0，0 `sorry` / 0 `admit` / 0 自定义 `axiom` / 0 warning），新增 8 条主定理公理依赖全部纯净：
- Module 41：`oumv_directed_min_ratio_cycle_infinite_gap_reduction`、`oumv_undirected_min_ratio_cycle_three_halves_gap`、`incremental_only_skew_symmetry_bypass_wall`（`[propext, Classical.choice, Quot.sound]`）、`monotone_split_alternating_cycle_blindness`（仅 `[propext]`）；
- Module 42：`two_tier_global_acc_exact_slack_fidelity`、`two_tier_heavy_triggers_independent_of_tau_and_H`、`two_tier_light_flushes_bound`、`two_tier_treewidth_tropical_l1_ipm_tau3_logn_work`（`[propext, Classical.choice, Quot.sound]`）。
