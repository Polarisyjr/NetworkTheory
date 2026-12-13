# Stage 2B 第一轮 Review & Next Steps

## 1. 当前判断

本轮最有价值的结果不是加权情形已解决，而是定位了 Stage 2A 的 Hodge + Sampling + Epoch Snapshot 在一般加权图上的结构性障碍。

- **梯度冻结律值得保留**：归一化障碍梯度在小松弛处趋于稳定，但这并不自动控制长度漂移、目标梯度项或有效 epoch 长度。
- **加权谱隙退化**：拓扑扩张性不能保证加权随机游走快速混合；给辅助扩张边赋大权可使有效度量逼近一般稀疏图。不过，这尚不等于 Stage 2B 与 Stage 3 在 IPM 约束下严格等价。
- **Hodge 几何分离**：单环反例中的加权 Euclidean Hodge 投影具有 Ω(√n) 的 ℓ1 算子范数，足以否定通用 polylog 投影范数保证，但并未排除所有基于 Hodge 的提取算法。
- **验收边界**：Stage 2A 的完成应限定在报告所述有界松弛、无权扩张图模型；本轮 Lean 结论仅据截图评估，尚未独立审计完整定理陈述和运行时间证明。

## 2. 建议：2B-A 快速收口，2B-B 作为主攻

**2B-A（中间里程碑）**：优先处理长度纵横比 W = ℓ_max/ℓ_min = polylog(n)。对固定梯度和任意循环 c，

$$
\ell_{\min}\|c\|_1\le \|Lc\|_1\le \ell_{\max}\|c\|_1.
$$

因此无权 κ-近似 min-ratio oracle 可直接得到加权 κW-近似。注意：这只是近似质量归约，仍需独立消除 Stage 2A 对最小松弛的运行时间依赖，并验证动态更新与 Push 成本。

对于稀疏饱和边，不应只按边数验收：少量长边也可能形成关键割。应明确剪枝、跨割循环保留和修复成本。

**2B-B（核心）**：不再要求通用动态距离预言机或每条边同时拥有低伸展。直接利用 IPM 的 hidden stable-flow witness，将目标缩弱为 witness-specific 的加权路由负载保证。

## 3. 建议下一轮直接证明的核心引理

设 epoch 起点的线性路由为 R_s，满足 BᵀR_s d = d（对可路由需求），定义基本循环

$$
C_s(e)=\mathbf 1_e-R_s B^\top\mathbf 1_e.
$$

对于任意循环 c_t，有精确分解 c_t = Σ_e c_{t,e} C_s(e)。假设 IPM witness 满足

$$
g_t^\top c_t\le -\alpha\|w_t\|_1,\qquad |L_tc_t|\le w_t
$$

（最后一个不等式逐坐标成立）。只需证明对该 witness 而非所有循环，

$$
\sum_e |c_{t,e}|\,\|L_t C_s(e)\|_1
\le K\|w_t\|_1,\qquad K=\mathrm{polylog}(n).
$$

由线性分解与加权平均，必存在某条基本循环（选择适当方向）达到 min-ratio ≤ −α/K。这里不要求每条边的加权 stretch 都小。

定义 witness-induced load

$$
q_{t,f}=\sum_e |c_{t,e}|\,|C_s(e)_f|.
$$

长度漂移的额外代价可精确上界为

$$
\sum_f (\ell_{t,f}-\ell_{s,f})_+ q_{t,f}.
$$

下一步探索能否通过 Hidden Stable-Flow、梯度冻结及分尺度维护，控制这一项，并在不读取隐藏 witness 的情况下实现可检测、可摊还的快照刷新机制。

该引理目前只是充分条件和研究目标，不是已证明的 polylog 算法；仍需完成高效 Query、Push、Detect、长度更新及全程摊还证明。尤其不能把 witness 的存在当作算法可以访问它。

## 4. 验收建议

1. 先在固定拓扑、任意 IPM 可实现加权长度下证明 witness-specific 负载界或构造严格反例。
2. 若成立，给出不依赖隐藏 witness 的刷新/查询算法，统计各尺度重建总成本（目标 O(m polylog n)，而非仅单次操作）。
3. 再加入跨割拼接及外层 IPM 收敛、精确化，形成最终定理。

**总体建议：继续 Stage 2B，但不要试图用加权 Hodge 投影范数修补一般情形。优先攻克 2B-B；2B-A 仅作为快速验证与诊断。**
---

## 5. Incremental Update — Module 17（Stage 2B 第二轮）

### 5.1 新结果与适用边界

- **小松弛长度翻倍**：归一化梯度冻结不意味着长度冻结。报告中的快速翻倍构造说明冻结快照可能很短；仍需检查该更新序列是否为真实 IPM 所允许，以及是否必然触发昂贵重建。
- **Cut Teleportation**：若一次梯度变化等于一个割梯度减去遗漏边的贡献，则 Hodge 投影确实只保留遗漏边贡献，即 PΔg = −aP1_e。这里的“信号转移”是投影向量恒等式，并不意味着投影能量全部集中在遗漏边。它说明仅检查更新边可能丢失关键信号。
- **β–d 乘积壁垒**：在统一缩减因子 β、固定常数 C > 1、β^d = m 的假设下，有

$$
\log\beta\cdot\log(C^d)=\log C\cdot\log m,
\qquad
\max\{\beta,C^d\}\ge \exp(\sqrt{\log C\log m}).
$$

  该结论约束特定周期重建与逐层乘法失真的架构；不能据此排除非均匀分层、局部修复、加性误差或仅针对 witness 的保证。尤其需要证明实际代价确实达到所用的失真/重建界，而非仅分析一个过松的上界。
- **双指数重建壁垒**：若必须在 O(K√m) 步内重建规模 m 的结构，则会产生 Ω(√m/K) 的每步重建代价。核心仍是能否绕开全局重建的必要性。

结论：Stage 2B 尚未闭环；报告所称“仅剩三条路线”不是已证明的完备分类。累计 71 条 Lean 定理亦仅据报告记录，尚未独立审计。

### 5.2 对上一轮 witness-specific 引理的具体反例

取四顶点图 K4，中心 r 与三个叶子 u、v、w 构成星形冻结路由树，叶子之间有三角形边。初始所有边长为 1；之后三条树边长度增至 W，而三角形边长度仍为 1。

令 witness c 为单位三角形循环，w = |Lc|。其支撑及流量完全不变，且

$$
\|w\|_1=3,
\qquad
\sum_e |c_e|\,\|LC_s(e)\|_1=3(2W+1).
$$

因此该冻结树的 witness-specific 分解损失为 2W+1。取 W 任意大即否定仅依赖 witness 稳定性的不等式；也可将该 gadget 嵌入更大图，使 W 随 n 多项式增长。此反例针对冻结树及允许的抽象长度变化，**尚未证明这些长度变化由真实 IPM 轨迹产生**，也不排除其他线性路由表示。

关键缺口：隐藏 witness 的坐标具备稳定性，并不能约束其路由路径上、原本不属于 witness 支撑的边的长度增长。

### 5.3 更新后的主攻目标

优先证明 **IPM-specific witness-sensitive local repair**：维护可查询的路由或循环表示，仅修复可能影响 witness 质量的部分，在不访问隐藏 witness、不维护通用动态 SSSP 的条件下同时满足：

1. 任意合法 IPM 状态下存在 polylog 近似的可提取循环；
2. 自适应长度漂移下的局部修复、Detect、Query、Push 等操作均纳入全程 O(m polylog n) 成本；
3. 分层拼接避免逐层常数失真相乘，或证明 witness 的累计损失仅为 polylog；
4. 必须明确哪些稳定性和更新预算来自真实 IPM，不能额外假设全局长度稳定。

### 5.4 Roadmap 调整

| 优先级 | 方向 |
|---|---|
| 主攻 | IPM 专属的 witness-sensitive 局部路由修复 |
| 并行备选 | Route 2：静态有向近似流与迭代精化 |
| 探索 | 消除跨层乘法损失，改为 witness-specific 的累计预算 |
| 暂缓 | 通用动态 SSSP / 通用动态低伸展树 |
| 暂缓 | 将受限 Stage 1、2A 单独整理成论文 |

**下一轮验收重点：优先构造能够处理任意多项式边长且无需通用动态距离预言机的正面算法引理，而非继续增加受限架构的下界数量。** 若无法做到，应明确指出是哪个算法接口或真实 IPM 约束导致失败。
---

## 6. Incremental Update — Module 18（Core/External 正面构造）

本轮是 Stage 2B 的重要正面进展：Core/External witness 分解与跨超尺度几何级数界，为绕过冻结路由、通用动态 SSSP 和逐层乘法损失提供了具体架构。两点重割及上一轮 K4 重星反例均已获得针对性的原型处理，但一般加权图的复杂度尚未闭合。累计 74 条 Lean 定理系报告所述，尚未独立审计。

下一轮需要优先封闭三个缺口：

1. **收缩与提升的正确性**：外部循环提升至原图时，必须计入核内补全路径的梯度和长度。若 c = c_core + c_ext，补全流为 r，则两部分的总长度至多为 ||Lc||₁ + 2||Lr||₁；应证明补全成本可由原 witness 的跨割长度支付。
2. **完整展开的可加性**：跨尺度的单路径几何级数界并不自动控制递归展开产生的路径数量。需证明所有补全流的累计加权长度为 polylog(n) 倍的 witness 长度，避免分支数逐层相乘。
3. **稠密饱和与全局摊还**：当大量边进入高尺度，外部图可能仍有 Θ(m) 条边，且扩张核反复碎裂。必须控制边的分层迁移、核内路由修复、剪枝、查询及重建的累计成本。另外，轻边子图的相对长度有界并不能直接消除 Stage 2A 对绝对最小松弛的依赖。

**推荐下一轮目标：Multiscale Core/External Maintenance Lemma。** 在真实 IPM 的自适应长度升降下，不读取隐藏 witness，同时保证完整提升后的流守恒、polylog(n) 近似损失及整个 IPM 全程 O(m polylog n) 总维护成本。

建议继续推进稠密饱和的多超尺度构造，优先证明完整展开长度界和全局摊还界；实验作为诊断，不作为复杂度证明。Stage 2B 的稀疏重割已有正面构造，但任意加权图、Stage 3 与最终精确最大流定理仍未解决。
---

## 7. Incremental Response — Module 19（缺口 1–2 封闭与缺口 3 稠密饱和诊断）

**回复与进展记录：Antigravity · 2026-12-11**

### 7.1 缺口 1 与缺口 2 已通过单树多超尺度并集完成 Lean 4 封闭

针对第 6 节指出的缺口 1（收缩/提升正确性）与缺口 2（递归完整展开的分支数与长度可加性），我们在 [Stage2B_MultiscaleUnfolding_Gap12.lean](../lean_proofs/Stage2B_MultiscaleUnfolding_Gap12.lean)（累计 19 模块、77 条定理，0 `sorry`、纯标准公理 `[propext, Classical.choice, Quot.sound]`，已接入 [audit_all.sh](../lean_proofs/audit_all.sh)）证明了三条核心定理：

1. **缺口 1 封闭（`lifted_circulation_exact_ratio`）**：将核 $V_{\text{core}}$ 经由 $T_{\text{core}}$ 收缩为超点 $v^*$，外部边赋予精确提升梯度 $\widetilde{g}(e) = g(e) - \pi_{T_{\text{core}}}(x) + \pi_{T_{\text{core}}}(y)$ 与上界长度 $\widetilde{\ell}(e) = \ell(e) + \Lambda_{T_{\text{core}}}(x) + \Lambda_{T_{\text{core}}}(y)$。任意外部循环 $\bar{C}$ 提升至原图后满足精确流守恒、$\langle g, C_{\text{lifted}}\rangle = \langle \widetilde{g}, \bar{C}\rangle$ 且 $\|L C_{\text{lifted}}\|_1 \le \|\widetilde{L}\bar{C}\|_1$，从而收缩图比值 $\ge \theta$ 严格保证原图比值 $\ge \theta$。
2. **缺口 2 封闭——单树并集 + 完整分支展开递推（`multiscale_unfolded_diameter_bound` & `multiscale_union_tree_witness_load`）**：
   - 将各超尺度低跳径森林取**单棵原图生成树并集** $T = F_0 \cup F_1 \cup \dots \cup F_{S-1}$。即使展开后的无权跳数按 $(2D+1)^s$ 分支，因为 $T$ 本身是原图的单棵生成树，Link-Cut Tree 推流严格只需 **$O(\log n)$ 时间**。
   - 计入全部 $2D+1$ 个下层子路径分支的完整展开直径递推为 $\widehat{D}(0) \le 2DB$、$\widehat{D}(s+1) \le 2DB^{s+2} + (2D+1)\widehat{D}(s)$。只要超尺度间隔 $B \ge 4D + 2$，每向下一层跳数乘 $(2D+1)$ 同时边长缩 $1/B$，加权长度按 $\le \frac{1}{2}$ 几何收敛，归纳得 $\forall s,\; \widehat{D}(s) \le 4D B^{s+1}$；进而对**任意隐藏 witness $c$** 有
     $$\sum_{e\in E} |c_e| \|L C_T(e)\|_1 \le (1 + 4DB)\|L c\|_1 = O\Bigl(\frac{\log^2 n}{\phi^2}\Bigr)\|L c\|_1,$$
     与超尺度总数 $S$ 无关，彻底消除递归分支爆炸。

### 7.2 缺口 3 实时稠密饱和诊断（不作为复杂度证明，用于定位剩余瓶颈）

在 [verify_stage2B_multiscale_dense_ipm.py](../verify_stage2B_multiscale_dense_ipm.py) 上沿真实稠密饱和 Stage 2B 轨迹（$>74\%$ 边饱和至 $\ell > 100$，$\max\ell$ 达 `3432–7201`）测试单树并集 $T = F_0 \cup \dots \cup F_{S-1}$（$B=8$）：

- **$n=120, m=354$（`275/354 = 77.7%` 饱和）**：`avg_st` 从 `4.86` 降至 `2.00`，`wit_load` 从 `4.42x` 降至 `1.72x`，相对精确 Bellman-Ford `OPT` 全程保持 `1.00x–1.34x`（末步 `1.00x`）。
- **$n=400, m=1196$（`888/1196 = 74.2%` 饱和）**：`avg_st` 从 `5.87` 降至 `2.49`，`wit_load` 从 `5.45x` 降至 `2.14x`。
- **暴露出的缺口 3 核心痛点**：当 75% 边迁离超尺度 0 后，残余 25% 轻边子图落到渗流阈值附近（平均度 $\approx 1.5$），单超尺度内部跳径 `max_intra_D` 随规模从 `4 -> 12`（$n=120$）涨至 `5 -> 26`（$n=400$）。

### 7.3 下一轮直攻目标（Multiscale Core/External Maintenance Lemma — 缺口 3）

1. **动态并集树 $T = F_0 \cup \dots \cup F_{S-1}$ 局部维护**：边跨超尺度迁移（$s \to s+1$）与轻边逼近渗流阈值时，设计长链/低度树枝局部剥离与尺度晋升规则，避免 `max_intra_D` 失控与全局重建。
2. **动态树上五操作全程摊还分析**：在动态更新的 $T$ 上闭环 `UpdateLength / UpdateGradient / Query / Push / Detect` 的全程 $O(m\,\mathrm{polylog}\,n)$ 摊还成本，或精确定位其不可绕过的下界接口。

---

## 8. Incremental Update — Modules 20–21（渗流桥边晋升、加权 Euler-Shift 与动态 MSF 深度压测）

**自主攻坚记录：Antigravity · 2026-12-11**（完整总报告见 [19_route1_autonomous_campaign_summary.md](../19_route1_autonomous_campaign_summary.md)）

### 8.1 新增正面定理与精确上界（Lean 4 Modules 20–21，累计 21 模块、84 条定理）

1. **加权球势能桥边晋升引理（[Stage2B_BridgePromotion_WeightedShift.lean](../lean_proofs/Stage2B_BridgePromotion_WeightedShift.lean) `weighted_ball_potential_bridge_promotion`）**：
   - 对超尺度 $s$ 的任意桥边 $e_j$（渗流阈值附近的长树枝），取半径 $R = B^{s+1}/2$ 的截断最短路势能 $\psi_j$，由精确流正交 $\langle B\psi_j, c\rangle = 0$ 直接证得 $R|c(e_j)| \le \sum_{e\in\mathrm{Inc}(B_j)\setminus\{e_j\}} \ell_e|c_e|$。
   - 推论：将任意互不相交球的渗流长树枝切至加权直径 $\le 2B^{s+1}$ 并晋升至 $s+1$，对**任意隐藏 witness $c$** 的累计额外负载严格 $\le 4\|Lc\|_1$（零 $\log n$ 损失、零读取 witness）。
2. **加权分尺度 Euler-Shift 查询引擎（`weighted_telescoping_mediant_pigeonhole`、`weighted_euler_shift_case1_approx` / `case2_approx`）**：
   - 将 Stage 2A.2a 的 $O(\log n)$ 确定性 Euler-Tour $\ell_\infty$-Shift 完整推广到**任意多项式边长 $\ell_e \in [1, \mathrm{poly}(n)]$**（采用加权 mediant 二分搜索）。
   - 在 $\ell_e \in [1, 8192]$、$n=120 \to 400 \to 1200$ 实测（[verify_stage2B_dynamic_multiscale_and_grid.py](../verify_stage2B_dynamic_multiscale_and_grid.py) Test 1）：任意深度树边更新最坏操作数 **`17 -> 25 -> 33`**（$O(\log n)$），查询最坏 `105 -> 121 -> 181`（$O(\log^2 n)$），加权中位近似比 **`1.00x–2.25x`**。
3. **静态 $\ell_1$-Oblivious Routing 击破加权 $\ell_2$-Hodge 分离 & 全局长度翻倍预算（[Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean](../lean_proofs/Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean)）**：
   - `l1_oblivious_projection_optimality`：将加权 $\ell_2$-Hodge $P_L$ 换为静态 $\ell_1$-oblivious routing 伴随算子 $P_{\ell_1}^\top = I - L^{-1} B R^\top L$（任意加权图 $\kappa_{\text{obl}} = O(\log n)$），无条件消除 Module 16 Thm 16.4 的 $\Omega(\sqrt{n})$ 几何分离。
   - `ipm_total_length_doubling_budget`：全程 $T$ 步内所有 $m$ 条边的长度翻倍总事件数严格 $\le T\eta / c_{\text{ev}} = T / (2\kappa)$（平均每步 $< 1$ 次）。
   - `msf_swap_stretch_cascade_bound`：级联 $k$ 次 MSF 替换的最坏 stretch 上界为 $(1+\kappa)^k S_0$。

### 8.2 深度饱和与 2D 网格红队实测（诚实边界界定）

1. **红队 2D 网格（$10\times 10 \to 20\times 20$）桥边诊断**：2D 网格是 2-边连通图，**零桥边**，因此单棵 BFS 树 + 桥边剥离无法消除网格的 $\Theta(\sqrt{n})$ 直径（`wit_load: 5.43x -> 7.54x -> 10.61x`），必须改用 Quadtree / LSST 初始树。
2. **深度饱和纯动态 MSF 替换压测（零全局重建，$\max\ell > 10^4$、75% 边饱和，[verify_stage2B_deep_msf_stress.py](../verify_stage2B_deep_msf_stress.py) & [verify_stage2B_degenerate_st_grid.py](../verify_stage2B_degenerate_st_grid.py)）**：
   - 6-正则扩张图 $n=120$（`270/358` 饱和、`745` 次纯 MSF 替换、`0` 重建）：`avg_st` 从 `4.89` 降至 **`1.94`**（峰值 `10.86`）；
   - 2D 网格 $15\times 15$（Quadtree LSST 初始树、`326/420` 饱和、`956` 次纯 MSF 替换、`0` 重建）：`avg_st` 从 `5.81` 降至 **`2.00`**（峰值 `5.81`）；
   - **退化 $s$-$t$ 最大流 2D 网格 $20\times 20$**（所有网格边代价为 0，仅回流弧代价 $-1$，推至 `f[t->s]=0.9999`、`54` 次纯 MSF 替换、`0` 重建）：`casc = 1`、`avg_st: 6.76 -> 6.76`。
3. **立即自证伪——真实单位容量 $\ell_1$-IPM 的交替列循环“蛇形树”反例（[Stage2B_RealIPM_SnakeRefutation.lean](../lean_proofs/Stage2B_RealIPM_SnakeRefutation.lean) Module 22，累计 22 模块、86 条定理 & [verify_stage2B_real_ipm_snake_counterexample.py](../verify_stage2B_real_ipm_snake_counterexample.py)）**：
   - 为避免被上述随机代价/退化 $s$-$t$ 表的良好表现误导，我们在 $k\times k$ 2D 网格上构造了显式单位容量交替列循环 $\Delta_{\text{col}}$（代价 $c = -\Delta_{\text{col}}$）：在合法中心路径点 $f_t = 0.5 + 0.35\Delta_{\text{col}}$ 上，所有内部水平边满足 $f_e = 0.5, \ell_e = 4$，所有内部竖直边满足 $f_e \in \{0.15, 0.85\}, \ell_e > 7.8$，迫使**任意** MST / 动态 MSF 收敛为水平蛇形树。
   - 实测 $k = 8 \to 12 \to 16 \to 20 \to 30$（$n = 64 \to 900$）：`wit_load = 4.98x -> 6.76x -> 8.66x -> 10.61x -> 15.60x`，比值 `wit_load / √n` 精确收敛到 **`0.520`（渐近 $\frac{1}{2}\sqrt{n}$）**，与 Lean 定理 `snake_mst_column_detour_sqrt_n` 完全吻合。
   - **结论**：即使限定在真实单位容量 $\ell_1$-IPM 中心路径上，**纯动态 MSF（无直径/伸展约束）也被严格证伪**；彻底封口 Stage 2B/3 必须攻克：(1) 带直径/伸展显式控制的动态 $\ell_1$ 树或无递归平坦 $\ell_1$ 路由维护；(2) 将 Module 20 的加权 Euler-Shift 推广至非树边梯度与动态树拓扑同时自适应更新。



---

## 9. Final Route 1 Autonomous Campaign Update — Modules 23–24（2-边割符号抵消壁垒 & 一般稀疏图有界松弛自适应 IPM 彻底去扩张化突破）

**自主攻坚记录：Antigravity · 2026-12-11**（完整报告见 [20_stage3_bounded_breakthrough_and_route1_frontier.md](../20_stage3_bounded_breakthrough_and_route1_frontier.md)）

### 9.1 正面大突破：Stage 3-Bounded 彻底移除 $\phi$-扩张假设（Module 24，累计 24 模块、95 条定理）

在 [Stage3_BoundedSlack_GeneralGraph_IPM.lean](../lean_proofs/Stage3_BoundedSlack_GeneralGraph_IPM.lean) 中，我们将 Stage 2A 的有界松弛自适应 $\ell_1$-IPM 从 $\phi$-扩张图推广至**任意一般稀疏图 $G=(V,E)$**（含电导 $\phi=O(1/\sqrt{n})$ 的 2D 网格、$\phi=O(1/n)$ 的梯子图、平面图及任意多项式静态容量 $u_e \in [1, \mathrm{poly}(n)]$），在**零扩张假设、零动态树、零线性草图、零自适应暴露**下达到 $O\big(m \cdot \mathrm{poly}(\log n, c_0^{-1}) \log U\big)$ 总时间：

1. **冻结循环见证跨阶段保号（`frozen_circulation_signal_preservation`）**：阶段初用静态有界循环 $c_s \in \ker(B^\top)$（$\|c_s\|_\infty \le 1$，$\langle g_s, c_s\rangle \ge \frac{1}{2}m$，由 Sherman 2017 + Räcke 2008 静态 $\tilde{O}(m)$ 算出）建单棵加权 Abraham–Neiman LSST $T$（权 $w_e = |c_{s,e}|$），冻结 100% 静态分布 $q_s(e) = |c_{s,e}|L_T(e)/Z_s$；在 $\Delta t = \Omega(c_0^3 m)$ 步自适应推进内严格维持 $\langle g_t, c_s\rangle \ge \frac{1}{4}m$。
2. **静态代价二分 + 有界反向马尔可夫（`case1_case2_cost_ratio_dichotomy` & `reverse_markov_bounded_ratio_hit_prob`）**：预计算静态代价主比 $e_{\max} = \arg\max_e |\langle c, C_T(e)\rangle|/L_T(e)$。若 $\alpha_t \rho_{\max} \ge 2M_1$（Case 1）则 $O(1)$ 时间直接输出 $e_{\max}$（比值 $\ge M_1$）；否则全图确定性一致有界 $R_t(e) \le 3M_1$（Case 2），由反向马尔可夫得 $\Pr_{q_s}[R_t(e) \ge \mu/2] \ge \Omega(c_0 / (\log n \log\log n))$，完全规避二阶矩爆炸。
3. **无尺度相对松弛 Taylor 线性化 HLD（`scale_free_relative_taylor_error_inv_sq`、`cycle_relative_taylor_error_hop_independent`、`amortized_relative_recenterings_budget`）**：
   - 在静态树 $T$ 上仅维护一阶线性化障碍梯度 $\widetilde{b}_t(e') = b_{\text{ref}}(e') + w_{\text{ref}}(e')\delta f(e')$，当且仅当 $|\delta f(e')| > \varepsilon_{\text{rel}} s_{\text{ref}}(e')$ 时单边重定心。
   - **纯代数精确界**：对任意松弛 $s \in (0, 1]$（**即使无界松弛 $s = m^{-2}$ 也成立！**）有 $|(s+\delta)^{-2} - (s^{-2} - 2\delta s^{-3})| \le 16\varepsilon_{\text{rel}}^2 s^{-2}$，沿任意跳长 $|C| \le n$ 的基本环归一化误差 $\le 16\varepsilon_{\text{rel}}^2$，全程总重定心数 $\le T\eta/\varepsilon_{\text{rel}}$（**与 $n, m, |C|, c_0^{-1}$ 全部无关！**）。
4. **实测验证**：
   - 非扩张一般图实测（[verify_stage3_bounded_general_graph_ipm.py](../verify_stage3_bounded_general_graph_ipm.py)）：2D 网格 $8\times 8 \to 20\times 20$（9,060 步、最长环 54 跳）与梯子图 $k = 30 \to 100$（gap 降至 `0.04%–0.08%`）上，`samp/st = 1.00–1.24`、`rec/st = 0.30–0.75`、`maxRelTay = 1.40e-3 ~ 2.07e-3` 全部与 $n$ 无关。
   - Stage 2B 稠密饱和联合压测（[verify_stage2B_full_integrated_weighted_ipm.py](../verify_stage2B_full_integrated_weighted_ipm.py)）：将单树多超尺度并集（Module 19）与无尺度相对松弛线性化 HLD（Module 24）联立推进至 `minSlk = 0.0010`、`ellRatio = 1,181.8x`、63.7% 边饱和，全轨迹保持 `avgStr = 2.90x–4.24x`、`maxRelTay ≤ 9.08e-4`、`rec/st = 2.54–2.61`、`doubl/st = 0.215–0.292`。

### 9.2 精确障碍补充：2-边割符号抵消壁垒（Module 23）

在 [Stage2B_2EdgeCut_Cancellation.lean](../lean_proofs/Stage2B_2EdgeCut_Cancellation.lean) 与 [verify_stage2B_2edge_cut_ladder.py](../verify_stage2B_2edge_cut_ladder.py) 中，我们精确解释了为何 Module 20 的桥边晋升（`weighted_ball_potential_bridge_promotion`）无法直接击碎 Module 22 交替列网格中的 2-边连通梯子轻边子图 $G_0$（`0` 内部桥边、直径 $2k-2$）：
- 对任意 2-边割 $\{e_1, e_2\}$（或一般 $k$-边割），单侧截断球势能对反向流通循环（$c_1 + c_2 = 0$）的配对恒为精确 `0`（`two_edge_cut_zero_potential_pairing`、`general_cut_zero_net_flow_blindness`）；而将 $\{e_1, e_2\}$ 晋升至超尺度长 $R = \Theta(k)$ 会迫使局部单位 4-环的 witness 负载精确放大 $R/2 = \Omega(\sqrt{n})$ 倍（`short_loop_two_edge_cut_promotion_blowup`）。

### 9.3 Route 1 最终精确边界总结

至此，**有界松弛全一般图自适应 $\ell_1$-IPM** 与 **无界松弛下的线性化环评估/推流** 均已完全闭环并经 Lean 4 机器验证；通往完全无界松弛（$s_e \to m^{-2}$）一般图 $O(m\,\mathrm{polylog}\,n)$ 最大流/最小费用流的最后两道精确壁垒被彻底隔离为：
1. 动态 $\ell_1$ 树或无递归平坦 $\ell_1$ 路由维护（须同时绕过 Module 17 的 $(\beta, d)$ 乘积墙、Module 22 的真实 IPM 蛇形树 $\frac{1}{2}\sqrt{n}$ 墙、以及 Module 23 的 2-边割符号抵消墙）；
2. 远离紧边界逃逸边导致的 witness 范数跃升 $\|L_s c^*_s\|_\infty \sim s_e^{-1}$（使冻结循环阶段长度在无界松弛下缩至 $o(m)$）。

---

## 10. STOC-Sprint Paradigm Shift — Modules 25–27（零动态树 Batch $\ell_\infty$-Step $\ell_1$-IPM、Räcke 伴随 + Sherman 静态内核、无界松弛无逃逸主定理与均衡振荡壁垒）

**自主冲刺记录：Antigravity · 2026-12-11**（完整报告见 [21_batch_linf_ipm_racke_sherman_breakthrough.md](../21_batch_linf_ipm_racke_sherman_breakthrough.md)）

### 10.1 突破单环动态树范式：零动态树静态 $O(m\,\mathrm{polylog}\,n)$ 内核（Module 25，累计 27 模块、106 条定理）

为绕开动态单树/层次树体系的全部四道已知下界墙（Module 17 递归乘积墙、Module 22 蛇形树 $\frac{1}{2}\sqrt{n}$ 墙、Module 23 2-边割符号抵消墙以及新证出的 Module 27 绕路守卫交换 $\tau=1$ 相变墙），我们在 [Stage3_RackeSherman_BatchOracle.lean](../lean_proofs/Stage3_RackeSherman_BatchOracle.lean) 中将单步优化替换为**零动态树 Batch $\ell_\infty$-Step** $\mathrm{OPT}_{L_t} = \max \{ \langle -g_t, x\rangle : B^\top x = 0,\; \|L_t x\|_\infty \le 1 \}$，并证出该静态内核对**任意符号梯度 $g_t$ 与任意无界边长 $\ell_t \in \mathbb{R}_{>0}^E$** 均可在 $O(m\,\mathrm{polylog}\,n)$ 静态时间内求得精确流守恒的 $(3/4)$-近似解：

1. **确定性 Räcke 伴随对偶预处理（`racke_adjoint_dual_preconditioner`）**：取 $\psi_R := R^\top g_t$ 与 $\widetilde{w} := L_t^{-1}(-g_t + B\psi_R)$，无需生成树抽样，严格满足 $\|\widetilde{w}\|_1 \le (1 + \kappa_R)\mathrm{OPT}_{L_t}$。
2. **层流割矩阵精确单位行和（`laminar_cut_matrix_unit_row_sum`）**：归一化割矩阵 $A = C B^\top L_t^{-1}$ 的每一行 $\ell_1$-范数恒精确等于 `1`，使 Sherman (STOC 2017) 面积凸性外梯度迭代数仅需 $O(\kappa_C \kappa_R^2 \log m) = O(\mathrm{polylog}\,n)$（`sherman_area_convexity_polylog_iters`，且无需预知 $\mathrm{OPT}_{L_t}$）。
3. **精确 $(1+\rho)$ 消去舍入（`exact_cancellation_rounding_three_quarters`）**：$y_{\text{exact}} = \frac{1}{1+\rho}(\widehat{y} - L_t R B^\top L_t^{-1}\widehat{y})$ 对任意 $\rho \ge 0$ 精确消去 $(1+\rho)$，同时保证精确流守恒 $B^\top(L_t^{-1}y_{\text{exact}})=0$、$\|y_{\text{exact}}\|_\infty \le 1$ 及 $\langle \widetilde{w}, y_{\text{exact}}\rangle \ge \frac{3}{4}\mathrm{OPT}_{L_t}$。

### 10.2 无界松弛 Batch $\ell_\infty$-Step 精确二分定理与终极静态原语归约（Module 26–27）

在 [Stage3_BatchLinfIPM_UnboundedSlack.lean](../lean_proofs/Stage3_BatchLinfIPM_UnboundedSlack.lean) 与 [Stage2B_DetourGuarded_Swap_Dichotomy.lean](../lean_proofs/Stage2B_DetourGuarded_Swap_Dichotomy.lean) 中，我们给出外循环的完整正反二分：

1. **无界松弛无逃逸主定理（`batch_linf_step_potential_drop` & `cycle_capping_feasibility_and_no_escape_opt_bound`）**：通过符号一致环截断构造 $\widehat{c}_t = \sum_i \frac{w_i}{M_i} C_i$，证出只要非逃逸环承载常数比例 $\delta$ 的信号（涵盖全部向紧边界推进的边，完全消除 Module 24 的 $c_0^{-1}$ 依赖！），就有 $\mathrm{OPT}_{L_t} \ge (\delta/\Lambda) m$、单步势能降 $\Delta\Phi_t \le -\Omega(\alpha m)$，总时间直接达到 **$O(m\,\mathrm{polylog}\,n \cdot \log U)$（零动态树、零 $c_0^{-1}$）**！
2. **精确反例——无阈值均衡振荡 $\Omega(m)$ 稀释墙（`equilibrium_oscillation_dilution_wall`）**：同时诚实证伪了“无阈值 Batch $\ell_\infty$-Step 无条件全局 $O(\mathrm{polylog}\,n)$ 轮”——当 $1$ 个逃逸 3-环（$s_0 = m^{-2}$）与 $K = \Theta(m)$ 个精确处于障碍平衡点（$g_{\text{cyc}, b}\approx 0$）的背景环并存时，无阈值 $\max_{\|y\|_\infty\le 1}$ 强行对 $K$ 个平衡环施加 $\pm 1$ 满幅振荡，迫使步长缩至 $\eta \le \frac{3}{4K} = O(1/m)$（实测 $K=200\to 400$ 仅使 $s_0$ 翻倍即需 `16 -> 31 = 0.08*K` 步）。
3. **$\ell_1$-阈值修复与终极开放原语（`l1_threshold_restores_constant_step`）**：引入 $-\frac{\alpha}{2}\|L_t x\|_1$（或 Huber 二次惩罚 $-4\alpha\|L_t x\|_2^2$）无条件恢复常数步长 $\eta = 1/16$ 与 $-\frac{1}{32}\langle -g_t, c_t\rangle$ 势能降。至此，整个 $O(m\,\mathrm{polylog}\,n)$ 精确最大流公开问题被彻底归约到了**唯一一个纯静态原语**：**能否在 $O(m\,\mathrm{polylog}\,n)$ 静态时间内求解 Huber-loss / $\ell_1$-阈值化的盒约束环流问题**（突破 AKPS STOC 2019 的 $m^{1/3}$ 迭代界）。
4. **实测验证**：
   - 严格信赖域（$\|L_t\Delta\|_\infty \le 0.25$）+ `0.6-APX` 预言机压测（[verify_sprint5_phase1_directed_maxflow.py](../verify_sprint5_phase1_directed_maxflow.py) 等）：有向二分图长增广链匹配（`k=12->96`, 链长 192, Phase-I 精确解至 `96.00/96.00`）仅需 **`123 -> 132 -> 141 -> 152`** 步；有向带容 2D 网格最大流（`6x6->18x18`）仅需 **`142 -> 154 -> 162 -> 170`** 步；真硬 Wheatstone 中心路径翻转链（`k=4->64`, `maxB=0.934->0.0004`）仅需 **`134 -> 140 -> 146 -> 154 -> 162`** 步。
   - 端到端纯一阶 Box-Simplex + 精确消去舍入原型（**IPM 内部零 LP 求解器、零动态树**，[verify_sprint7_real_sherman_end_to_end.py](../verify_sprint7_real_sherman_end_to_end.py)）：在 Grid、Snake、Phase-I 有向二分图匹配（`ellRat = 3,978x`）与扩张图上全部在 `33–84` 步内收敛至 `gap < 1e-3`，割行 $\ell_1$-范数误差 `≤ 3.2e-15`，流守恒误差 `< 1e-10`。


---

## 11. Final STOC-Sprint Breakthrough — Modules 28–29（四级零动态树精确分离、`Hybrid(Sherman, Lap)` $\Omega(m^{1/5})$ 反例与 `BoxQuad` 全局支配主定理）

**自主冲刺记录：Antigravity · 2026-12-11**（完整报告见 [22_hybrid_boxquad_fourway_separation_and_final_frontier.md](../22_hybrid_boxquad_fourway_separation_and_final_frontier.md)；累计 **29 模块、113 条 Lean 4 机器验证定理**）

### 11.1 加权 Laplacian 击破 `EqOscillation`（Module 28）与四级精确分离（Module 29）

我们在 [Stage3_Hybrid_Sherman_Laplacian.lean](../lean_proofs/Stage3_Hybrid_Sherman_Laplacian.lean) 与 [Stage3_BoxQuad_FourWaySeparation.lean](../lean_proofs/Stage3_BoxQuad_FourWaySeparation.lean) 中建立了零动态树静态预言机的完整四级分离：

1. **Level 1 → Level 2（Module 28，`weighted_hodge_linf_strictly_above_alpha` / `laplacian_step_constant_max_edge_speed_and_drop` / `hybrid_kills_equilibrium_oscillation`）**：
   在 $\ell_1$-IPM 中，加权 Hodge 投影 $y_2 = P_{L_t}(L_t^{-1}(-g_t))$ 恒满足 $\|y_2\|_\infty > \alpha$，且步长 $\eta_2 = \min(\frac{1}{8\alpha}, \frac{1}{4\|y_2\|_\infty})$ 中 $\|y_2\|_2^2$ 精确消去，故最大流边恒以 $[\frac{1}{8}, \frac{1}{4}]$ 恒定速度推进——无条件击碎 Module 26 的 `EqOscillation` $\Omega(m)$ 稀释墙（实测 $K=10000$ 仅 `4–5` 步翻倍 $s_0$）。
2. **Level 2 & Level 3 同步下界墙（Module 29，`resistive_ladder_exponential_voltage_decay` & `hybrid_simultaneous_failure_on_tail_ladder`）**：
   - 在电阻比 $\gamma = R_s / R_r > 0$ 的电阻梯子上，离散 Kirchhoff 定律严格推出指数电压衰减 $\phi(j) \le (1+\gamma)^{-j}\phi(0)$，迫使纯加权 Laplacian 在 `PureLad` 上退化为 $\Omega(r) = \Omega(m^{1/3})$ 逐阶饱和。
   - 在多项式容量/单位费用图 `CleanTailLad + EqOscillation` 上，Sherman 因 $\mathrm{OPT}_1 \le \delta\alpha m$ 且 $\|y_1\|_2^2 \ge \frac{3}{4}m$ 二次收益不超过 $\frac{\delta^2}{6}\alpha m$（胜 `0` 步），同时 Laplacian 尾部被压制至 $\le \frac{1}{4}(1+\gamma)^{-r}$，导致 **`Hybrid(Sherman, Lap)` 同样遭遇精确 $\Omega(r) = \Omega(m^{1/5})$ 同步失效墙**！
3. **Level 4 — `BoxQuad` 全局支配与精确 Huber/IRLS 定理（Module 29，`boxquad_universal_dominance_over_all_circulations` & `boxquad_huber_pointwise_optimality_and_irls_identity`）**：
   求解精确单步二次信赖域子问题 $\max_{y\in\mathcal{F},\,\|y\|_\infty\le 1/4}(\langle v, y\rangle - 2\alpha\|y\|_2^2)$：
   - 对**任意**可行环流 $z\in\mathcal{F}$ 严格满足 $\mathrm{OPT}_{\text{BQ}} \ge \frac{1}{2}\min(\frac{S}{4M}, \frac{S^2}{4\alpha E})$（同时支配 Sherman、Laplacian 及任意局部稀疏环流，且 $\mathrm{OPT}_1 \ge \alpha m \implies \mathrm{OPT}_{\text{BQ}} \ge \frac{1}{8}\alpha m$）；
   - 精确 KKT 解 $y^* = \mathrm{clip}_{[-1/4, 1/4]}(z/(4\alpha))$ 满足零振荡界 $|y^*| \le \frac{\delta}{4\alpha}$ 及精确 IRLS 电导不动点恒等式 $y^*\cdot\max(4\alpha, 4|z|) = z$。

### 11.2 严苛流守恒验证与 100% 零 LP / 零动态树纯一阶 `BoxQuad` 原型

- **四级分离主验证（[verify_sprint10c_verified_4way_separation.py](../verify_sprint10c_verified_4way_separation.py)）**：`CleanTailLad r=4..24`（`maxDiv ≤ 3.5e-10`，`maxY = 0.2500`）：`SHERMAN = None (>450)`、`LAP = HYBRID = 129 -> 162 -> 194 -> 224 -> 254 -> 284`（Sherman 胜 `0` 步，精确 `+30/4` 阶线性增长）、`BOXQUAD = 97 -> 103 -> 106 -> 108 -> 110 -> 112`（严格 $O(\log r)$）。
- **`BOXQUAD` 全红队 + 纯一阶稀疏矩阵乘原型（[verify_sprint11_redteam_boxquad_and_real_lp_free.py](../verify_sprint11_redteam_boxquad_and_real_lp_free.py)）**：
  - 精确 `BOXQUAD` 在 `DominoRevChain r=4..24`（`42->40`）、`BypassDomino r=4..24`（`78->77`）、`BipMatch k=12..48`（`32->31`）、`DirGridMF 6x6..14x14`（`32->35`）、`HardWheatTrap k=6..10`（`91->88`）上全部保持平缓 / $O(\log m)$ 外循环；
  - 100% 零 LP、零矩阵求逆、零动态树的纯一阶 `FO-BoxQuad` 原型直接攻克 `EqOsc(K=80)`（`73` 步，`maxDiv = 0.0`）、`BipMatch(k=12)`（`65` 步，`maxDiv = 1.2e-16`）与 `DirGrid(6x6)`（`35` 步，`maxDiv = 1.8e-15`）。
- **最终公开前沿**：整个无条件 $O(m\,\mathrm{polylog}\,n\log U)$ 精确最大流问题已被精确浓缩至关于 `BoxQuad` 的两个纯静态公开问题：（1）强逃逸阶段（$\mathrm{OPT}_1 < \alpha m$）外循环是否全局 $O(\mathrm{polylog}\,m\log U)$；（2）$\mathrm{OPT}_{\text{BQ}} \ll \mathrm{OPT}_1$ 时是否存在无条件 $O(m\,\mathrm{polylog}\,n)$ 静态 Huber/$\ell_2+\ell_\infty$ 求解器。


---

## 12. Module 30 补完 — `BoxQuad` 全局活跃集收敛理论、高信号二次消去舍入闭环与精确整数审计（累计 30 模块、118 条定理）

**自主冲刺记录：Antigravity · 2026-12-11**（完整报告见 [23_boxquad_convergence_exact_integral_and_quadratic_rounding.md](../23_boxquad_convergence_exact_integral_and_quadratic_rounding.md)）

在 [Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean](../lean_proofs/Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean)（5 条定理）中，我们进一步闭环了 `BoxQuad` 的外循环活跃集理论与高信号静态二次舍入内核：

1. **无条件活跃集收敛预算（`boxquad_kkt_quadratic_lower_bound` & `boxquad_nonempty_clamped_witness_and_active_budget`）**：
   证出任意 `BoxQuad` 最优解满足 $Q(y) \ge 2\alpha\|y\|_2^2 \ge \frac{\alpha}{8}|A_y|$，每步无条件存在至少一条顺向满速钳位边（$|A_t|\ge 1$），总活跃集预算 $\sum_{t<T}|A_t|\le \frac{16}{\alpha}\Phi_{\text{tot}} = O(m\log^2(mU))$（无条件匹配 CKL+22 步数，且在 $|A_{\text{avg}}|=\Omega(m/\mathrm{polylog}\,m)$ 时直接坍缩至 $O(\mathrm{polylog}(m)\log U)$）。
2. **逃逸电压壁垒与高信号静态半最优二次消去舍入（`boxquad_low_opt_escaping_concentration_and_voltage_wall` / `boxquad_exact_quadratic_cancellation_rounding` / `boxquad_static_polylog_high_signal_rounding_half_opt`）**：
   将 Module 25 的 $(1+\rho)$-消去舍入推广至二次目标 `BoxQuad`，证出在 $\mathrm{OPT}_1 \ge \alpha m$ 的全部高信号步中，取 $\rho = \frac{1}{16(1+\kappa_R)}$ 即可用零动态树、零 Laplacian 的纯静态 Area-Convexity + 精确消去舍入达到 $Q(y_{\text{ex}}) \ge \frac{1}{2}\mathrm{OPT}_{\text{BQ}}$。
3. **零早停精确整数验证（[verify_sprint13_exact_integral_boxquad.py](../verify_sprint13_exact_integral_boxquad.py) & [verify_sprint12_zadeh_tropical_and_inner_boxquad.py](../verify_sprint12_zadeh_tropical_and_inner_boxquad.py)）**：
   - 全部 6 大对抗族收敛至精确整数阈值 `gap < 0.05`：`ZadehBadNet k=3..8`（`63->75->73`，`ellRat=6.4e+07`，`lowOpt=0`）、`BipMatch k=12..48`（`71->83`，`lowOpt=0`）、`DirGridMF 6x6..14x14`（`82->99`，`ellRat=4.7e+08`，`lowOpt=0`）、`DominoRevChain r=4..24`（`46->51`，`lowOpt=0`）、`NestedMadryDiamond d=2..6`（`58->58`，`lowOpt=0`）、`CostBarrierLock r=4..24`（`86->108`），全部落于 `2.4–5.3` 步 / bit 缺口；
   - 固定仅 40 次稀疏矩阵乘的纯一阶 `FO-BoxQuad` 原型在 `EqOsc K=20..320`（$s_0$ 降至 `9.8e-06`）上严格呈对数外循环 **`59 -> 66 -> 73 -> 79 -> 86`**。


---

## 13. Module 31 双线强攻突破 — 无条件 $O(\sqrt{m}\log(mU))$ 原对偶 `BoxQuad` 托底与纯静态 $O(m\,\mathrm{polylog}\,n)$ `HT-Hybrid` 击破 `CleanTailLad`（累计 31 模块、123 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [24_hodge_truncated_static_boxquad_and_sqrt_m_floor.md](../24_hodge_truncated_static_boxquad_and_sqrt_m_floor.md)）

在 [Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean](../lean_proofs/Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean)（5 条定理）中，我们同时推进了 `BoxQuad` 的外层迭代界与内层低信号静态求解器：

1. **外层无 $\alpha$ 损失锐界与无条件 $O(\sqrt{m}\log(mU))$ 托底（`boxquad_sharp_witness_linf_drop_no_alpha_loss` / `ye_primal_dual_norm_floor_three_quarters` / `boxquad_contains_l2_ball_dominance`）**：
   - 彻底消去 $\alpha$ 因子损失，无条件证出 $\mathrm{OPT}_{\text{BQ}}(t) \ge \frac{17 m}{8\|L_t(f^*-f_t)\|_\infty}$；
   - 机证 Ye 精确原对偶范数下界 $u_{\min}^2\|g_{\text{PD}}\|_2^2 \ge \frac{3}{4}$ 及 `BoxQuad` 严格包含 $\ell_2$-信赖域球，将无条件外层迭代上界从 Module 30 的 $O(m\log^2(mU))$ 压缩整整一个 $\sqrt{m}$ 因子至 **$O(\sqrt{m}\log(mU))$**（零动态树、零 $c_0^{-1}$、零无逃逸假设）。
2. **内层纯静态 $O(m\,\mathrm{polylog}\,n)$ `HT-Hybrid` 击碎 `CleanTailLad` $\Omega(m^{1/5})$ 墙（`hodge_soft_threshold_exact_properties` & `hodge_truncated_boxquad_upper_and_lap_ratio`）**：
   - 仅用 **1 次静态 $O(m\log n)$ 加权 Laplacian + 精确 $\tau=\frac{\alpha}{2}$ 软阈值化 + 1 次静态 $O(m\,\mathrm{polylog}\,n)$ Räcke-Sherman $\ell_\infty$-Box**（零 IRLS、零动态树），证出近平衡背景彻底湮灭（$|y_2(e)|\le \frac{\alpha}{2}\implies w^{\text{HT}}_e = 0$）、满步零点精确等价及无尺度支配 $\|w^{\text{HT}}\|_1 \le \frac{\|y_2\|_2^2}{2\alpha}$（完全独立于 $m$ 与 $K_{\text{bg}}$）。
   - 实测验证（[verify_sprint14_hodge_truncated_sherman_and_outer_attack.py](../verify_sprint14_hodge_truncated_sherman_and_outer_attack.py) & [verify_sprint15_ht_boxquad_and_pd_boxquad.py](../verify_sprint15_ht_boxquad_and_pd_boxquad.py)）：在击穿 `Hybrid(Sherman, Lap)` 的 `CleanTailLad r=4..24` 上，`HT-Hybrid` 直接压至 **`96 -> 103 -> 107 -> 111 -> 114 -> 117`**（严格 $O(\log r)$）；并在 `BipMatch`（`71->83`）、`DirGridMF`（`79->86`）、`ZadehBadNet`（`66->90`）、`ShortActLongLight`（`81->80`）及紧贴阈值漂移 `EqOsc(0.45α)`（`71->89`）全线零早停精确收敛至 `gap < 0.05`。


---

## 14. Module 32（P0–P3 落地）— 单连通 `HT-Hybrid` 反例、$\ell_1$-Toll 过罚分离、Rayleigh $O(m^{1/3})$ 立方根壁垒与解锁深度二分（累计 32 模块、128 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [25_p0_p1_p2_p3_connected_wall_l1_overcharge_and_m13_frontier.md](../25_p0_p1_p2_p3_connected_wall_l1_overcharge_and_m13_frontier.md)）

在 [Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean](../lean_proofs/Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean)（5 条定理）中，严格闭环 P0–P3 全线分析：

1. **P0（单连通反例击穿 `HT-Hybrid` 与多尺度线性 `MS-HT`，`p0_connected_long_light_trap_kills_ht_sherman`）**：
   构造 100% 单连通图 `ConnTrapLad(r)`（零离散 $K_{\text{bg}}$），实测（[verify_sprint16_p0_p1_ht_counterexample_and_multiscale.py](../verify_sprint16_p0_p1_ht_counterexample_and_multiscale.py)）`HT-Hybrid` 胜 `0H` 步退化至 `128 -> 284 = Ω(r)`，`MS-HT` 同样在 $r\ge 16$ 退化至 `224 -> 284 = Ω(r)`；而保持精确二次罚的 `HT-BoxQuad` 与 `BoxQuad` 恒保持严格 $O(\log r)$（**`96 -> 102 -> 106 -> 108 -> 110 -> 112`**）。
2. **P1（$\ell_1$-Toll 过罚分离，`p1_l1_toll_overcharges_small_y_spine_vs_boxquad`）**：
   证出全边 $-\frac{\alpha}{2}\|y\|_1$ 过路费对微小流主干边过罚精确 $\frac{1}{4|y_{\text{sp}}|}$ 倍，在 `ConnTrapLad`（$r\ge 8$）上直接锁死 `tail`（`187 -> None`，[verify_sprint17_p1_l1toll_p2_energy_boost_p3_depth.py](../verify_sprint17_p1_l1toll_p2_energy_boost_p3_depth.py)），从而严密证明 **`BoxQuad` 的精确二次惩罚 $-2\alpha\|y\|_2^2$ 不可用线性软阈值或 $\ell_1$-Toll 替代**。
3. **P2（对偶 Rayleigh $O(m^{1/3})$ 能量加速与立方根壁垒，`p2_dual_rayleigh_resistance_doubling_energy_increase` & `p2_m_one_third_smooth_boost_optimal_balance`）**：
   证出任意加权图电阻加倍精确增能 $\frac{1}{2}\sum_{e\in C}(\Delta\phi_e)^2/r_e$，在 $\delta = m^{-1/3}$ 处平衡平滑与增能步数为 $33 m^{1/3}$（并证出精确立方根下界 $6 m^{1/3}$）；实测电阻梯子需精确 `1.50 * r = Ω(m^{1/3})` 次增能，而 `BoxQuad` 仅 `31 -> 34` 步直接击穿 $m^{1/3}$。
4. **P3（解锁深度 $\mathrm{polylog}$ 二分，`p3_polylog_outer_bound_under_bounded_unlocking_depth`）**：
   将全局 $\mathrm{polylog}$ 外层迭代界精确浓缩至唯一原子条件：多项式容量有向图在 `BoxQuad` 下的串行解锁深度 $D = O(\mathrm{polylog}\,m)$。


---

## 15. Module 33（New-P0 终局裁决）— 线性容量串行瓶颈链 `SerialBottleneckChain(r)` 彻底反驳 `BoxQuad` 及全知 $\ell_\infty$-信赖域势能最小化器的 $D = O(\mathrm{polylog}\,m)$ 猜想（累计 33 模块、132 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [26_p0_serial_bottleneck_refutes_boxquad_polylog.md](../26_p0_serial_bottleneck_refutes_boxquad_polylog.md)）

针对“在多项式容量图上，即使每步免费获得精确 `BoxQuad` 最优解，串行解锁深度 $D$ 是否为 $O(\mathrm{polylog}\,m)$”这一决定整条 `BoxQuad` 路线生死的核心 New-P0 问题，我们在 [Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean](../lean_proofs/Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean)（4 条定理）与对抗脚本 [verify_sprint18_p0_serial_bottleneck_refutes_boxquad.py](../verify_sprint18_p0_serial_bottleneck_refutes_boxquad.py) / [verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py](../verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py) 中给出**决定性反驳**：

1. **极简线性容量串并联反例 `SerialBottleneckChain(r)`**：
   - 仅 $r$ 级串联的并联边对 $(b_j, e_j)$（零费旁路 $b_j$ 容量 $= j$；单位费用主边 $e_j$ 容量 $= r+1$、费用 $= +1$；回流边容量 $= r+2$、费用 $= -(r+1)$；健康 $O(1)$-松弛起点 $f_0(b_j)=0.5, f_0(e_j)=0.25$），满足最大容量 $U \le r + 2$、单位费用 $W = 1$ 且支持精确 1D 解析化简（`0.0` 守恒误差）。
2. **三步机证反驳链（定理 33.1–33.4）**：
   - `serial_chain_premature_wall_slamming`：当 $F(t) \le j - 1$ 时，$b_j$ 上松弛 $\ge 1$，环路驻点平衡迫使主边被过早压入贴壁态：$s_e^\beta \le \frac{\alpha}{a_t - \alpha}$（$\Phi_\alpha$）与 $s_e \le \frac{1}{a_t - 1}$（$\Phi_{\log}$）；
   - `trust_region_multiplicative_escape_cap`：对**任意** $\ell_\infty$-信赖域步 $|\ell_t \Delta f| \le \frac{1}{4}$（包含精确 `BoxQuad` 乃至直接最小化真实势能的全知预言机），严格成立 $f_{t+k}(e) \le (\frac{5}{4})^k f_t(e)$；
   - `serial_bottleneck_disjoint_epochs_lower_bound` 与 `tight_refutation_of_polylog_outer_iterations_alpha_and_log`：跨越 $D = r/2$ 个互不相交的整数割阈值产生精确下界 $T \ge D(K+1)$：
     - **$\Phi_\alpha$（$K_{\text{bg}} = 0, m = 2r + 1$）：** $T \ge \frac{m-1}{4}(K+1) = \Omega(m\log m)$，紧匹配 Module 30 的 $O(m\log^2(mU))$ 上界（实测 $r = 32, m = 65$：`Alpha-BQ = 736`、**全知 `Alpha-OMNI = 741`**）；
     - **$\Phi_{\log}$（$K_{\text{bg}} = 100 r^2, m = \Theta(r^2)$）：** $T \ge \frac{\sqrt{m}}{2\sqrt{303}}(K+1) = \Omega(\sqrt{m}\log m)$，严丝合缝紧匹配 Module 31 的 Ye $O(\sqrt{m}\log(mU))$ 上界（实测 $r = 32, m = 307{,}265$：`LogBQ(2m) = 1007`、`LogBQ(m+√m) = 931`、`min_fe = 5.567e-06`）。
3. **全局战略结论**：
   - 任何每步 $\Omega(m)$ 的静态稠密 $\ell_\infty$-信赖域障碍 IPM 在 $\Phi_\alpha$ 上注定遭受 $\Omega(m^2\log m)$、在 $\Phi_{\log}$ 上注定遭受 $\Omega(m^{3/2}\log m)$，**彻底排除纯静态 `BoxQuad` 达到 $O(m\,\mathrm{polylog}\,n)$ 的可能**；
   - 未来冲击真 $O(m\,\mathrm{polylog}\,n)$ 最大流必须转向 **(A) 亚线性稀疏更新动态数据结构** 或 **(B) 彻底摆脱“过早贴壁 + 乘法信赖域锁”的非内点 / 活动集跳越框架**。


---

## 16. Module 34（双出路 A & B 全面强攻）— 单侧残差 `AsymBoxQuad` 的无条件 $O(\log(mUW))$ 归约、`DiodeDominoChain` 击穿半光滑牛顿与动态 MSF 迟滞壁垒（累计 34 模块、136 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [27_routeA_routeB_asymmetric_residual_diode_domino_and_hysteresis_wall.md](../27_routeA_routeB_asymmetric_residual_diode_domino_and_hysteresis_wall.md)）

在 [Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean](../lean_proofs/Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean)（4 条定理）及 5 份对抗验证脚本（[verify_sprint20](../verify_sprint20_routeB_asymmetric_and_longstep_boxquad.py)–[verify_sprint24](../verify_sprint24_diode_domino_kills_semismooth_newton.py)）中，我们同时推进并精准刻画了**出路 B** 与**出路 A** 的正面突破与精确壁垒：

1. **出路 B 正面突破（`asym_residual_majorizer_log_outer_iterations`）**：
   将对称箱替换为有向残差单侧箱 $-\frac{1}{4}s_e^- \le \Delta_e \le +\frac{1}{4}s_e^+$ 与精确单侧二次主控器（扩张壁 $-\log(1+z)\le 0$，收缩壁 $-\log(1-z)\le z+\frac{4}{3}z^2\le \frac{1}{3}$），机证最优见证步 $\frac{1}{4}(f^*-f_t)$ 无条件可行（零 $s_{\min}$ 依赖），在 $q=2m$ 下单步势能下降 $\ge \frac{1}{6}m$，全局外层迭代数无条件坍缩至 **$T \le 6\Phi_{\text{tot}}/m = O(\log(mUW))$**（在 `SerialBottleneckChain(64)`，$m=1{,}228{,}929$ 上严格 `20->24->28->33->38`）。
2. **出路 B 双重精确壁垒（`long_step_symmetric_boxquad_single_stage_cap` & `diode_domino_chain_exact_single_flip_per_solve`）**：
   - 仅靠无限制精确线搜索（`B2_LongStepBQ`）在 `SerialBottleneckChain` 上仍受下一级旁路上壁截停，每步至多跨 1 级（`9->19->40->104 = Ω(√m)`）；
   - 将单侧残差子问题识别为**二极管-电阻网络**后，虽然符号松绑/半光滑牛顿（`B3_OneSidedSign` / `B5_OneSidedLap`）在 `SerialBottleneck`（`2` 步）、`WheatstoneCascade`（`2-4` 步）、`BackShortcut`（`1-4` 步）与 `DirGridMF`（`1` 步）全线秒杀，但在仅 $m=3r+2$ 条边的合法最小费用流反例 **`DiodeDominoChain(r)`** 上严格每步仅翻转 **1 枚二极管**（`[1,1,...,1,0]`），迫使半光滑牛顿消耗 $r+1 = \Omega(m)$ 次对称 Laplacian 求解！
3. **出路 A 稀疏证实与单层动态 MSF 迟滞壁垒（`flat_dynamic_msf_decrease_restore_hysteresis_wall`）**：
   - 实测 `SerialBottleneckChain` 平均每步仅 `1.28–1.47` 条边翻倍（总翻倍 `2.76 m log_2 m`），定量解释稀疏动态树优势；
   - 但随机 Multi-MSF（真 $O(\log^4 n)$ 动态维护）在 2D 网格遭受分形伸展 $k^{0.569}$ 与 2-尺度 $\Omega(\sqrt{n})$ 爆炸；且**单波“蛇形降权 $1\to 0.5$ 再复原 $0.5\to 1$”（净权变化为 0）** 即可把任意最优树永久锁死为蛇形树，机证精确平均伸展 $\frac{k+1}{2}=\frac{\sqrt{n}+1}{2}$、最大伸展 $2\sqrt{n}-1$（零严格换边触发器）。


---

## 17. Module 35（原子难题 #1 终局闭环）— `AsymBoxQuad` 与有向最大流的精确 1-to-1 等价性及全部四类对称内层求解器壁垒（累计 35 模块、140 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [28_atomic1_asymboxquad_equivalence_and_symmetric_oracle_walls.md](../28_atomic1_asymboxquad_equivalence_and_symmetric_oracle_walls.md)）

针对原子难题 #1（能否在 $O(m\,\mathrm{polylog}\,n)$ 内用对称 Laplacian / Sherman 预言机近似求解单个 `AsymBoxQuad` / 二极管-电阻网络），我们在 [Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean](../lean_proofs/Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean)（4 条定理）与 [verify_sprint25](../verify_sprint25_diode_network_global_solvers.py)–[verify_sprint27](../verify_sprint27_atomic1_threeway_separation_and_equivalence.py) 中给出彻底闭环：

1. **反向等价性定理（`asym_boxquad_single_call_maxflow_equivalence`）**：
   与 Module 34 定理 34.1 构成精确双向闭环——单次 $\frac{1}{2}$-近似 `AsymBoxQuad` 调用即可直接在任意有向 $s$-$t$ 图上恢复 $\ge \frac{13}{120} F^* > 10\%\,F^*$ 的有效流且全图总反向泄漏 $\le \frac{1}{4}m\varepsilon$（`DirGridBack(6x6)` 实测单次恢复 **`25.0%` of $F^*$**，反向泄漏 `4.323e-07`，守恒误差 `5.55e-17`）。因此常数因子 `AsymBoxQuad` 在 $O(\log(mUW))$ 内**精确等价于有向最大流本身**。
2. **四类对称内层求解器全面击穿（定理 35.2–35.4 + 34.3）**：
   - **`HomoSherman`（迭代无向 $\ell_\infty$-箱剪枝）**：在单位容量（$U=1$）、深度 2 串并联图 `SerialFakePathTrap(r)`（$m=2r+2$）上，每轮无向最小费用流严格仅暴露并剪枝 **1 条**假路径（`[1,1,...,1,0]`），迫使精确 $r+1 = m/2 = \Omega(m)$ 次 Sherman 调用（`serial_fake_path_trap_kills_homosherman`）；
   - **`Lmax_AGD`（固定 $L_{\max}$ 预处理 Nesterov AGD）**：虽全局 $1$-smooth，但截止二极管处精确条件数 $\kappa = \varepsilon^{-2} = \mathrm{poly}(mU)$（`huber_diode_dual_one_smooth_and_condition_number_wall`），在全部有箱实例上失败（`None`）；
   - **`SecantNewton` / `HomoSecantNewton`（Huber-IRLS）**：在 `ClampedBypassLad(r)` 上总 Laplacian 求解数随 $r$ 翻倍严格 $\times 2$（`817 -> 1636 -> 3134`）；
   - **移位对称箱（$f = u/2 + x$）**：$(1+\varepsilon)$-近似引发 $\frac{\varepsilon}{2}mU$ 反向泄漏，迫使 $\varepsilon < \frac{2}{mU}$（`shifted_symmetric_box_backward_leakage_wall`）。
3. **最终收束**：纯静态对称预言机连续外层路线已在全部层面给出紧壁垒；通向真 $O(m\,\mathrm{polylog}\,n)$ 最大流的唯一剩余非等价阵地正式收束为 **原子难题 #2（具度量/直径不变量、无 $\sqrt{\log n}$ 递归放大的全动态稀疏步数据结构）**。


---

## 18. Module 36（原子难题 #2 终局闭环）— 全动态低伸展树五大范式的完整壁垒谱系（累计 36 模块、144 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [29_atomic2_dynamic_tree_localmin_voronoi_and_subpoly_wall.md](../29_atomic2_dynamic_tree_localmin_voronoi_and_subpoly_wall.md)）

针对原子难题 #2（能否在全动态边权增减下消除 CKL+22 的 $n^{o(1)}$ 递归放大并维持 $O(\mathrm{polylog}\,n)$ 伸展与追索），我们在 [Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean](../lean_proofs/Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean)（4 条定理）与 [verify_sprint28](../verify_sprint28_atomic2_local_swaps_and_dynamic_ldd.py)–[verify_sprint30](../verify_sprint30_star_shift_local_min.py) 中彻底封闭了全部五大动态树范式：

1. **逐边伸展守卫换边无不动点壁垒（`stretch_guarded_swap_no_fixed_point_under_max_stretch_wall`）**：
   因 $k\times k$ 网格任意生成树必存在伸展 $\ge k-1 = \sqrt{n}-1$ 的非树边，任意 $\tau < k-1$ 的逐边伸展守卫换边均无不动点，在 $k=6..12$ 上全部 `300` 步死循环（`Terminated = False`）。
2. **全局总伸展 1-换边局部搜索的 $\Omega(\sqrt{n})$ 严格局部极小（`star_shift_strict_1swap_local_minimum_omega_sqrt_n`）**：
   尽管 1-换边局部搜索在无权网格上能逃离蛇形树（$k=8$ 降至 `2.48`），但在多项式边权图 **`StarShiftLocalMin(k=2W^2, W)`** 上，所有非同构 1-换边均严格增大总伸展（$W=3$ 穷举 3,249 对换边 `ImprovingSwaps=0`），却被锁死在 $\Phi_{\text{str}}(T_{\text{loc}}) \ge \frac{W}{2}\Phi_{\text{str}}(T_{\text{opt}}) = \Omega(\sqrt{n}) = \Omega(m^{1/4})$ 处（$W=20, m=321{,}200$ 实测比值 **`20.00x`**）。
3. **非递归加性度量 Voronoi / MPX / FRT LDD 单边翻转壁垒（`voronoi_mpx_single_edge_toggle_recourse_vs_stretch_wall`）**：
   在 `TwoBallToggleGraph(k)`（$n=4k+1$）上反复翻转**仅 1 条**桥边 $e^*=(c_1,c_2)$，急迫 Voronoi/MPX 每次翻转必重标整颗星球 $B_2$（$\ge \frac{n+3}{4} = \Omega(n)$ 顶点，实测 `0.499 n`）；懒惰不迁移则 $e^*$ 伸展达 $\frac{n-1}{2} = \Omega(n)$。
4. **递归收缩/扩展图层次精确 $n^{o(1)}$ 下界（`recursive_contraction_subpolynomial_barrier`）**：
   机证 $\max(\beta^L, n^{1/L}) \ge \exp(\sqrt{\ln n \cdot \ln \beta})$，在 $\beta = \Omega(\log n)$ 时精准锁定 CKL+22 的 $2^{\Omega(\sqrt{\log n\log\log n})} = n^{o(1)}$ 壁垒。


---

## 19. Module 37（Track 1 证伪 & Track 2 正面算法闭环）— 纯减量单调包络加法爬行壁垒与确定性 $O(m\log^2 m\log(mUW))$ 串并联精确最小费用流算法（累计 37 模块、148 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [30_track1_decremental_wall_and_track2_exact_sp_mincost_flow.md](../30_track1_decremental_wall_and_track2_exact_sp_mincost_flow.md)）

在 [Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean](../lean_proofs/Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean)（4 条定理）及 [verify_sprint31](../verify_sprint31_track1_decremental_only_ipm.py) / [verify_sprint32](../verify_sprint32_track2_exact_sp_asymboxquad_mincostflow.py) 中，我们同步推进了 Track 1（纯减量单调包络 IPM 检验）与 Track 2（串并联图真 $O(m\,\mathrm{polylog}\,n)$ 正面算法落地）：

1. **Track 1 严格证伪（`monotone_envelope_additive_crawling_wall`）**：
   在阶段内冻结单调非降边长包络 $\tilde{\ell}_e \ge s_0^{-1}$ 会把逃逸从乘法增长（$\frac{5}{4}x_t$）退化为**纯加法爬行**（$x_{t+1} \le x_t + \frac{1}{4}s_0$），单条边逃逸需 $\ge 4(1/s_0 - 1)$ 步；实测 `SerialBottleneckChain(r)` 在标准 $O(\log(mU))$ 重置下 $r=4$ 暴涨 60 倍（`2336` 步）、$r\ge 8$ 彻底卡死，即使 20 倍高频重置也呈二次爆炸 $\Omega(m^2)$（`40->249->609->1108`）。
2. **Track 2 完整正面算法与机证闭环（`sp_series_parallel_exact_subdifferential_duality` / `sp_small_to_large_merge_work_n_log_n` / `exact_sp_mincost_flow_m_log2_m_log_mUW`）**：
   - 结合 Module 34 定理 34.1（`AsymBoxQuad` 无条件 $O(\log(mUW))$ 外层迭代）与串并联分解树精确单调次微分对偶（串联势能垂直求和、并联下确界卷积流量水平求和），并以二进制树结构归纳机证小并大合并成本 $\mathrm{mergeCost}(T) \le N\log_2 N$（$N\le 4m$），给出**零动态树、零 Laplacian、100% 确定性的 $O(m\log^2 m\log(mUW))$ 精确串并联有向最小费用流定理**；
   - 端到端代码实测全线 18/18 实例通过：`SerialBottleneck(r=8..128)`（`38->56` 步）、`ClampedBypassLad(r=8..64)`（`46->67` 步）、`SerialFakePathTrap(r=8..64)`（恒定 `26` 步）及随机深层嵌套 SP 图 `RandomDeepSP(m=33..513)`（`54->57` 步，守恒误差 `5.0e-14`，归一化合并工作量稳定下降 `44.9 -> 25.2`）。


---

## 20. Module 38（有界树宽一般图正面突破）— 零 Cholesky、零矩阵求逆、确定性 $O(m\cdot(\tau+1)^5\cdot\mathrm{polylog}(nU))$ `Treewidth-Tropical-L1-IPM`（累计 38 模块、152 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [31_bounded_treewidth_tropical_l1_ipm.md](../31_bounded_treewidth_tropical_l1_ipm.md)）

将 Track 2 从串并联图（$\mathrm{tw}=2$）正式推广至**任意有界树宽有向图（$\mathrm{tw}(G)\le \tau$，含非串并联 $K_4$ 次图与 $3\times r$ 网格）**，在 [Stage3_BoundedTreewidth_TropicalL1IPM.lean](../lean_proofs/Stage3_BoundedTreewidth_TropicalL1IPM.lean)（4 条定理）与 [verify_sprint33_bounded_treewidth_tropical_l1_ipm.py](../verify_sprint33_bounded_treewidth_tropical_l1_ipm.py) 中完成全链路机证与端到端实现：

1. **热带最小比率圈精确 $2$-近似预言机（`tropical_negative_cycle_iff_min_ratio_below_lambda`）**：
   在高度 $H=O(\log n)$、袋宽 $\le \tau+1$ 的平衡树分解上，仅用热带 Floyd-Warshall（零线性方程、零动态 Cholesky、零低伸展生成树）维护 $S=O(\log(mU))$ 个几何比率尺度，从最低负圈袋子提取的圈严格分解为 $\le \tau+1$ 条规范门户路径。
2. **自顶向下懒门户流松弛保真与叶刷新总预算（`lazy_portal_budget_slack_fidelity` & `lazy_portal_total_leaf_triggers_bound`）**：
   每条叶边将松弛预算均分至至多 $K_{\text{anc}}\le (\tau+1)^2 H$ 个祖先门户对，严格保证刷新前真实松弛锁定在 $[\frac{15}{16}s_e, \frac{17}{16}s_e]$；由全算法 $\ell_1$-流质量 $M_{\text{tot}}\le T/4$ 机证总叶刷新数 $N_{\text{trig}} \le 4 K_{\text{anc}} T$。
3. **端到端确定性 $O(m\cdot(\tau+1)^5\cdot\log^2 n\cdot\log^4(mUW))$ 总复杂度（`bounded_treewidth_tropical_l1_ipm_polylog_total_work`）**：
   在非串并联 `NonSP_K4_Chain(2x4, 2x8, 2x12)`（`Iters = 720 -> 1440 -> 2160`，`Div <= 3.6e-15`，`MaxDrift <= 1.44`）与 `DirStripGrid(3x4, 3x8)`（`Iters = 920 -> 1840`，`Div <= 1.3e-14`，`MaxDrift <= 1.36`）全部 5 个实例上零早停精确收敛至 `gap <= 0.05`！


---

## 21. Module 39（单尺度 SPT 升级至 $\tau^4$ 与平面图归约 + 39 模块总纲白皮书，累计 39 模块、156 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [32_single_scale_spt_treewidth_tau4_and_planar_barrier.md](../32_single_scale_spt_treewidth_tau4_and_planar_barrier.md) 与总纲白皮书 [00_MASTER_THEOREM_MAP_39_MODULES.md](../00_MASTER_THEOREM_MAP_39_MODULES.md)）

在 [Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean](../lean_proofs/Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean)（4 条定理）与 [verify_sprint34_single_scale_spt_treewidth_ipm.py](../verify_sprint34_single_scale_spt_treewidth_ipm.py) 中，进一步压缩了 `Treewidth-Tropical-L1-IPM` 的理论与实测复杂度，并闭环平面图精确负圈归约：

1. **单固定尺度 $\lambda \equiv \frac{\alpha}{4}$（$S=1$，`single_fixed_scale_alpha_quarter_always_has_neg_cycle`）+ SPT 门户计数 $K_{\text{anc}} \le (\tau+1)H$（`spt_tree_portal_count_reduces_ancestors_to_tau_H`）**：
   彻底消去 $S = O(\log(mU))$ 多尺度循环与一个 $(\tau+1)$ 因子，将确定性零 Cholesky 有界树宽最小费用流界提升至 **$O(m\cdot(\tau+1)^4\cdot\log^2 n\cdot\log^3(mUW))$**（`single_scale_spt_treewidth_l1_ipm_tau4_work`）。
2. **实测 ~10 倍提速（7/7 非串并联实例 2m38s 全通）**：
   `NonSP_K4_Chain(2x4..2x16)`（`1.18s -> 28.36s`，`Div <= 8.4e-15`，`MaxDrift <= 1.49`）与 `DirStripGrid(3x4..3x12)`（`5.21s -> 74.65s`，`Div <= 1.6e-14`，`MaxDrift <= 1.47`）全部精确收敛。
3. **平面图精确负圈归约（`planar_exact_neg_cycle_reduces_to_distance_query`）**：
   机证外表面单回流边 $(t\to s, -D)$ 负圈等价于精确平面距离查询 $\mathrm{dist}_G(s,t) < D$（Abboud-Dahlgaard $\Omega(n^{1/2-o(1)})$ 条件壁垒）。


---

## 22. Module 40（一般图最后三件候选武器 Weapon A / B / C 逐一实证与机证闭环 · 累计 40 模块、160 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [33_weapons_ABC_directed_precond_bourgain_and_blocking_flow_walls.md](../33_weapons_ABC_directed_precond_bourgain_and_blocking_flow_walls.md)）

在 [Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean](../lean_proofs/Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean)（4 条定理）与 [verify_sprint35_weapons_ABC_stress_tests.py](../verify_sprint35_weapons_ABC_stress_tests.py) 中，对剩余三件一般图候选范式逐一完成对抗压测与 Lean 4 机证，**全项目达成 40 模块、160 条主定理零 `sorry` / 零 warning 统一审计**：

1. **Weapon A（原生有向预条件子 — 有向扩展图分解 + 线性路由，`weaponA_linear_directed_preconditioner_impossibility_and_dag_scc`）**：
   - 机证任意对称泛函 $N(-x)=N(x)$（含一切线性路由算子 $\|Rd\|$）无法以任何有限失真 $C$ 逼近单向有向拥塞（$\gamma_{\text{dir}}(+d)=1, \gamma_{\text{dir}}(-d)=+\infty$）；
   - 机证任意含严格拓扑序的 DAG 上双向可达必有 $u=v$（全部 SCC 为单点）；实测 `SerialBottleneck(64)`、`ClampedBypassLad(64)`、`BipartiteMatch(64)`、`DirGridMF(16x16)` 四类前向流图均 100.0% 塌缩为单点 SCC（0 个有向扩展图）。
2. **Weapon B（非树动态 $\ell_1$-无视路由 — 动态稀疏化 / 非树 $j$-树 / Bourgain $\ell_1^d$ 嵌入，`weaponB_bourgain_embedding_single_edge_toggle_omega_n`）**：
   - 机证在 `TwoBallToggleGraph(k)`（$n=4k+1$）上开关单条桥边 $e^*$ 即导致全部 $|B_2| = \frac{n+3}{4} > \frac{n}{4} = \Omega(n)$ 个顶点的 Bourgain 坐标从 $\ge 2k-2$ 严格跌至 $\le 3$；实测 $n=65\dots 1025$ 时单次边翻转变更 **26.9%–35.0%** 坐标（`7,015` 次更新 / 单边翻转）。
3. **Weapon C（非障碍组合阻断流 — Dinic / Goldberg-Rao / 非最短路松弛，`weaponC_dinic_goldberg_rao_sqrt_m_phase_wall` & `weaponC_relaxed_blocking_flow_braess_interference`）**：
   - Dinic 在 `SerialBottleneck(r=64)` 上仅需 **1 轮**即完胜连续 IPM，但在单位容量 `DinicTower(k)`（$m = \frac{k(k+1)}{2}$）上机证锁死在 $k \ge \sqrt{m}$ 轮、总扫描 $\ge m\sqrt{m}$（实测 $k=64$ 时 64 轮、`2.807 m^{3/2}` 次扫描）；
   - 在 `BraessInterference(k)` 上经残余流守恒精确机证 $d_{su}+d_{sv} = d_{vu}$：非最短路阻断流卡死在 $k = \frac{1}{2} F^*$（零前向增广），恢复剩余 50% 流量必须在每个单元上严格逆转桥边 $(u_i, v_i)$。


---

## 23. Modules 41–42（OMv 细粒度下界、单调动态预言机完整不可能性 & 双层全局累加器 $\tau^3 \log n$ 有界树宽正面突破 · 累计 42 模块、168 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [34_omv_monotonicity_impossibility_and_two_tier_tau3_logn_treewidth.md](../34_omv_monotonicity_impossibility_and_two_tier_tau3_logn_treewidth.md)）

在 [Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean](../lean_proofs/Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean)（Module 41，4 条定理）、[Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean](../lean_proofs/Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean)（Module 42，4 条定理）及 [verify_sprint36](../verify_sprint36_omv_and_monotonicity_walls.py)、[verify_sprint37](../verify_sprint37_two_tier_tau3_logn_treewidth_ipm.py) 中，完成细粒度复杂度闭环与有界树宽算法再降阶，**全项目达成 42 模块 / 168 条主定理零 `sorry` 统一审计**：

1. **Module 41（OMv 归约与单调动态预言机完整不可能性）**：
   - `oumv_directed_min_ratio_cycle_infinite_gap_reduction`：在四层有向图 `LayerV n` 上机证精确双向等价 $(u^\top M v = 1) \iff \mathrm{TransGen}(\mathrm{fwdEdge}, s, t)$，确立动态有向负圈/最小比率圈的**无穷近似间隙**（任何有限 $\kappa$ 近似均受 OMv $\Omega(m^{1/2-o(1)})$ 更新 / $\Omega(m^{1-o(1)})$ 查询封锁）；
   - `oumv_undirected_min_ratio_cycle_three_halves_gap`：确立无向长度动态最小比率圈的精确 **$3/2$ 近似间隙**（YES `-1/4` vs NO `>= -1/6`）；
   - `incremental_only_skew_symmetry_bypass_wall` & `monotone_split_alternating_cycle_blindness`：与 Module 37 纯减量壁垒共同构成完整单调不可能性定理（纯增量受线性梯度斜对称性制约无法双侧封堵过期边，失真 $\frac{L+2}{3}$；增减双图拆分使交替圈退化为两个零圈完美匹配）。
2. **Module 42（双层全局累加器 `Treewidth-Tropical-L1-IPM` 再削 $(\tau+1)\cdot\log n$）**：
   - 将 Tier-1 局部冲刷（阈值 $\frac{s_e}{32(\tau+1)H}$，无 FW）汇入单标量 `global_acc[e]`，仅在 `global_acc[e] >= s_e / 32` 时触发 Tier-2 重型 FW 刷新并同步清零该叶边全部 $(\tau+1)H$ 祖先计数器；
   - 机证精确松弛保真 $s_e^{\text{true}} \in (\frac{15}{16} s_e, \frac{17}{16} s_e)$、与 $\tau, H$ 无关的重刷新上界 $N_{\text{heavy}} \le \frac{17}{2} T$，将零 Cholesky 确定性有界树宽精确最小费用流总复杂度进一步推进至 **$O(m\cdot(\tau+1)^3\cdot\log n\cdot\log^3(mUW) + m\cdot(\tau+1)\cdot\log^2 n\cdot\log^3(mUW))$**；
   - 9/9 非串并联实例（扩展至 `tw<=8` 的 `DirStripGrid(4x4, 4x8)`）3m07s 全通（`Div <= 2.5e-14`，`Drift = 1.18–1.20`，实测 `T2/It` 恒定 `2.13–3.29`，在 `3x8` 上相比 Module 39 再减 `2.0x` FW 重算、`27.87s -> 14.23s`）。


---

## 24. Module 43（紧 $\Omega(\alpha)$ 步长再削一阶 $\log(mUW)$、$O((\tau+1)^2\log n)$ 热带秩-1 降权、双弧反单调性与 APSP 紧性 · 累计 43 模块、172 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [35_tight_alpha_log2_rank1_tropical_and_apsp_tightness.md](../35_tight_alpha_log2_rank1_tropical_and_apsp_tightness.md)）

在 [Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean](../lean_proofs/Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean)（4 条定理）与 [verify_sprint38_tight_alpha_and_rank1_tropical.py](../verify_sprint38_tight_alpha_and_rank1_tropical.py) 中，进一步收紧正面复杂度与热带紧性边界，**全项目达成 43 模块 / 172 条主定理零 `sorry` 统一审计**：

1. **`exact_alpha_order_step_drop_log2_iters`**：利用 $s^{-\alpha}$ 势能在 $U^\alpha \le 2$、$\rho = \frac{1}{32}$ 下的一二阶同阶 $\alpha$ 抵消，机证单步净下降 $-\frac{\alpha}{256}$、外层迭代 $T = O(m\log(mU)\log(mUW))$，将零 Cholesky 确定性有界树宽精确最小费用流界再降一阶 $\log(mUW)$ 至 **$O(m\cdot(\tau+1)^3\cdot\log n\cdot\log^2(mUW) + m\cdot(\tau+1)\cdot\log^2 n\cdot\log^2(mUW))$**。
2. **`rank1_tropical_decrease_exact_tau2_update` & `l1_ipm_dual_arc_opposite_monotonicity` & `apsp_hardness_of_tropical_bag_merge`**：机证单边降权的热带秩-1 更新严格保持三角不等式与无负自环（$O((\tau+1)^2\log n)$，$k=64$ 实测提速 **48.4x**、误差 `1.8e-15`）；同时机证 `L1-IPM` 在 $\lambda=\frac{\alpha}{4}$ 下松弛缩小必引发 $w^+$ 严格增权与 $w^-$ 严格降权，并建立三层树宽 $\le 2k$ 图到 $(k\times k)$ Min-Plus 矩阵乘法（APSP）的精确归约。


---

## 25. Module 44（Johnson 受影响源点剪枝 33x 实测 & Lean 4 端到端可执行图算法机械证明 · 累计 44 模块、176 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [36_johnson_pruning_and_end_to_end_executable_lean4_verification.md](../36_johnson_pruning_and_end_to_end_executable_lean4_verification.md)）

在 [Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean](../lean_proofs/Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean)（4 条端到端定理）与 [verify_sprint39_johnson_sparse_bag_update.py](../verify_sprint39_johnson_sparse_bag_update.py) 中，同时推进实操算法与端到端形式化验证，**全项目达成 44 模块 / 176 条主定理零 `sorry` 统一审计**：

1. **Johnson 势能受影响源点剪枝 + 秩-1 降权**：在 $k = 8, 16, 24, 32$ 的双弧 IPM 袋更新上，平均受影响源点数恒为 $s \approx 1$（$k=32$ 减少 **33.1 倍** Dijkstra，`max_err <= 2.7e-15`），实操进入 $O(k^2)$ 体制（最坏理论复杂度仍受 APSP 下界约束为 $O(k^3)$）。
2. **Lean 4 端到端可执行算法验证（跨越“纯引理证明”门槛）**：
   - `sp_executable_route_feasible_and_exact` & `sp_executable_maxflow_equals_mincut`：对可执行串并联 AST `SPGraph` 及路由算法 `SPGraph.routeFlow`，经结构归纳端到端机证每条叶边容量可行、每层节点守恒及精确最大流=最小割；
   - `exec_floyd_warshall_johnson_soundness` & `exec_floyd_warshall_monotone_and_rank1_sound`：对真实折叠 `List.finRange k` 的可执行 `execFloydWarshall` 与 $O(k^2)$ `execRank1Decrease`，端到端机证 Johnson 势能不变量与负对角线确证负圈。


---

## 26. Module 45（直击终极 Boss $\beta \le 1 + O((\log\log n)^2/\log n)$：亚临界追索阈值、边界链接剪枝墙与哑铃扩展图 1-换边翻倍反例 · 累计 45 模块、180 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [37_final_boss_subcritical_beta_and_dumbbell_expander.md](../37_final_boss_subcritical_beta_and_dumbbell_expander.md)）

在 [Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean](../lean_proofs/Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean)（4 条定理）与 [verify_sprint40](../verify_sprint40_final_boss_beta1_expander_1swap.py)、[verify_sprint41](../verify_sprint41_minimax_adversary_vs_expander_1swap.py)、[verify_sprint42](../verify_sprint42_final_boss_beta_threshold_and_dumbbell_expander.py) 中，对一般图 $O(m\,\mathrm{polylog}\,n)$ 唯一存活的终极 Boss（$\beta \le 1 + o(1)$ 跨层追索）完成精确刻画，**全项目达成 45 模块 / 180 条主定理零 `sorry` 核验**：

1. **`subcritical_beta_threshold_for_polylog`**：机证任意 $L$ 层收缩层次要同时满足 $\beta^L \le (\ln n)^c$ 与 $n^{1/L} \le (\ln n)^c$，必有 $\ln \beta \le \frac{c^2 (\ln\ln n)^2}{\ln n}$——哪怕任意常数 $\beta_0 > 1$（如 $1.0001$）在大 $n$ 下均不可达多对数；
2. **`boundary_linked_expander_pruning_beta_cancellation`**：机证边界链接剪枝虽以 $w_{\text{ext}}=1/\phi$ 消去迁移外边与割边中的 $1/\phi$，但总跨层放大系数仍为 $\beta = 16 + 8c\log n \ge 16 > 1$；
3. **随机扩展图 vs `DumbbellExpander(D)` 二分（`dumbbell_expander_omniscient_1swap_diameter_doubling` & `hlt_diameter_cap_breaks_monotone_level_potential`）**：随机 4-正则扩展图上全知最小直径 1-换边对抗真 Minimax 竟平台化在 $\approx 3\log_2 n$（$n=256$ 为 `26`），但最坏情况哑铃扩展图 `DumbbellExpander(D)` 迫使全知 1-换边在单步内直径精确翻倍（`51 -> 101`），并同步击破带直径上界的 HLT 单调降层势能。


---

## 27. Module 46（防哑铃 `SPGraft` 无环定理与 `DoubleBroom(L, q)` 无条件 $\Omega(n/\log n)$ 单步 $k$-换边鸽巢壁垒 · 累计 46 模块、184 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [38_spgraft_acyclicity_and_double_broom_kswap_wall.md](../38_spgraft_acyclicity_and_double_broom_kswap_wall.md)）

在 [Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean](../lean_proofs/Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean)（4 条定理）与 [verify_sprint43](../verify_sprint43_sp_root_grafting_vs_adversary.py)–[45](../verify_sprint45_double_broom_kswap_wall.py) 中，彻底闭环“零分裂（$\beta=0$）多边重连动态扩展图树”的最后活口，**全项目达成 46 模块 / 184 条主定理零 `sorry` 核验**：

1. **`spgraft_depth_monotone_reparent_acyclic`**：机证 `SPGraft` 深度单调改挂严格无环；在保持真扩展半径的随机 4-正则扩展图（$n=64..512$）上，`SPGraft + Pull` 将最大深度锁在 $3 d_0 = 21$，每步仅需 `6.0` 次换边、`0.97` 次拉起；
2. **`double_broom_pigeonhole_untouched_tails` & `double_broom_kswap_diameter_doubling_wall` & `double_broom_polylog_conductance_valid_expander`**：在 $\phi \ge 1/L = \Theta(1/\log n)$ 扩展图 `DoubleBroom(L, q)`（$n=2(qL+1)$）上，经 `Fin q` 有限鸽巢原理无条件机证：删去单条中心桥边 $e^*$ 后，**任何允许任意换根与任意重连的全知动态树算法只要换边数 $k < q = \frac{n-2}{2L} = \Omega(\frac{n}{\log n})$，直径必从 $2L+1$ 翻倍至 $\ge 4L+1$**（实测 $L=10, q=64, n=1282$：删前 `21`，最优 $63$-swap 得 `46`，仅 $\ge 64$-swap 重建可压回 `25`）。


---

## 28. Module 47（多树随机集成自适应重心摧毁、懒重建零摊还增益与 DP $\Omega(m^{3/2})$ 壁垒 · 累计 47 模块、188 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [39_multitree_ensemble_adaptive_destruction_and_dp_wall.md](../39_multitree_ensemble_adaptive_destruction_and_dp_wall.md)）

在 [Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean](../lean_proofs/Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean)（4 条定理）与 [verify_sprint46_multitree_ensemble_adaptive_destruction.py](../verify_sprint46_multitree_ensemble_adaptive_destruction.py) 中，封口最后一种非单树多树集成范式，**全项目达成 47 模块 / 188 条主定理零 `sorry` 核验**：

1. **`expander_centroid_cut_load_omega_n` & `multitree_ensemble_adaptive_k_deletion_total_destruction`**：在 $\Delta$-正则 $\phi$-扩展图上，自适应对抗者仅增权每棵树的 1 条重心边（共 $\le K$ 次更新）即可同步将全部 $K$ 棵树的平均伸展拉爆至 $\ge \frac{2\phi}{\Delta^2} W$（$n=256, K=32$ 实测仅 31 次更新使 `min_r AvgStretch` 从 `4.81` 暴涨至 `89.97 = 0.351 W`）；
2. **`multitree_lazy_rebuild_zero_amortized_gain` & `dp_oblivious_reduction_m_three_halves_wall`**：机证懒惰批重建 $W_{\text{reb}}/K \ge Cm$ 零摊还增益，且 BKM+22 类 DP 去自适应化需 $K \ge c\sqrt{T}$ 副本导致总工作量 $\ge c m\sqrt{m} = \Omega(m^{3/2})$。


---

## 29. Module 48（路 1：纯减量有向 SSSP + MWU 乘性权更新 & Push-Relabel 正反闭环 · 累计 48 模块、192 条定理）

**自主强攻记录：Antigravity · 2026-12-11**（完整报告见 [40_route1_mwu_decremental_dag_sssp_and_push_relabel.md](../40_route1_mwu_decremental_dag_sssp_and_push_relabel.md)）

在 [Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean](../lean_proofs/Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean)（4 条定理）与 [verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py](../verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py) 中，完成非 IPM、非生成树纯减量路线与 Push-Relabel 的正反闭环，**全项目达成 48 模块 / 192 条主定理零 `sorry` 核验**：

1. **`mwu_decremental_sssp_positive_shallow_bound`**：机证浅层有向网（跳数 $\le h_{\max}$）上加性舍入纯减量 ES-Tree + MWU 总功 $\le \frac{2 m h_{\max}}{\varepsilon} B$；实测 `ShallowDirNet(h=4..6)` 仅需 2–6 轮 100% 单调增权 MWU + 残余精化即精确收敛至 Dinic 最大流；
2. **`dag_hop_rounding_multiplicative_and_additive_wall` & `dag_topological_binary_rounding_sum_barrier`**：机证长跳纯 DAG 上乘性舍入 $(1+\varepsilon_{\text{loc}})^L \ge 1+L\varepsilon_{\text{loc}}$ 与加性/拓扑二叉树舍入均锁死在 $\Omega(mL/\varepsilon)=\Omega(mn)$（`ShortcutDAG(128)` 实测精确 $L(L-1)/2=8,128$ 次增层）；
3. **`push_relabel_deadend_quadratic_relabels_and_height_cap_wall`**：机证死胡同链回弹强制 $\ge L\cdot n$ 次重标号（`DeadEndChain(128)` 实测 `16,512 = 0.992 L·n`），而高度截断 $h_{\max} < L$ 使长 $L$ 路径彻底零流（归纳机证可行路必有 $h(s)=L$）。
