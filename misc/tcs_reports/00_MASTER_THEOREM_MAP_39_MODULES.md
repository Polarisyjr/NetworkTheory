# Route 1 总纲白皮书：从 $m^{1+o(1)}$ 冲向 $O(m\,\mathrm{polylog}\,n)$ 精确有向最小费用流 — 48 个 Lean 4 机证模块（192 条定理）完整谱系

**项目地址：** `/mnt/raid0/Jirong/icml/TCS_Network`
**形式化审计状态：** Lean 4.15.0 + Mathlib · **48 模块 / 192 条主定理** · 全量通过 [audit_all.sh](lean_proofs/audit_all.sh) · **0 `sorry` / 0 `admit` / 0 自定义 `axiom` / 0 warning** · 纯标准公理 `[propext, Classical.choice, Quot.sound]`
**日期：** 2026-12-11

---

## 一、执行摘要：我们证明了什么，以及哪些路被彻底封死

本轮 Route 1 自主研究围绕理论计算机科学核心开放问题——**能否将一般有向图精确最大流 / 最小费用流从 CKL+22 的 $O(m^{1+o(1)}\log(UW))$ 推进到真 $O(m\,\mathrm{polylog}\,n \log(UW))$**——展开了系统性的正面算法设计与对抗性壁垒刻画，全部核心结论均经过 **Lean 4 机械证明** 与 **34 份独立 Python 精确验证脚本**双重校验。

### 1.1 四大正面算法突破（全部 Lean 4 机证 + 端到端代码验证）

1. **任意有界树宽图（$\mathrm{tw}(G) \le \tau$）零 Cholesky、确定性 $O(m\cdot(\tau+1)^3\cdot\log n\cdot\log^2(mUW) + m\cdot(\tau+1)\cdot\log^2 n\cdot\log^2(mUW))$ 精确有向最小费用流（Modules 38–39, 42–43，`Two-Tier Treewidth-Tropical-L1-IPM`）：**
   - 完全消除线性方程组求解、动态 Cholesky 矩阵逆、低伸展生成树与 $m^{o(1)}$ 递归收缩；
   - 基于平衡树分解上的单固定尺度（$\lambda = \frac{\alpha}{4}, S=1$）热带 Floyd-Warshall + SPT 双层全局累加器（Tier-2 重型 FW 刷新上界 $N_{\text{heavy}} \le \frac{17}{2} T$ 与 $\tau, H$ 无关，紧 $\Omega(\alpha)$ 势能步长将外层迭代压缩至 $O(m\log(mU)\log(mUW))$），在含 $K_4$ 次图的非串并联链（`2x4..2x16`）与 $3\times r, 4\times r$ 有向带状网格（`tw<=8`）上 9/9 全线精确收敛（守恒误差 $\le 2.5\times 10^{-14}$，最大漂移 $\le 1.20$）；同步机证单边降权 $O((\tau+1)^2\log n)$ 热带秩-1 更新、双弧反单调性与 APSP 袋合并紧性。
2. **一般串并联图（$\mathrm{tw} = 2$）确定性 $O(m\log^2 m\log(mUW))$ 精确有向最小费用流（Modules 34, 37，`AsymBoxQuad` + SP 斜率技巧）：**
   - 单侧残差主控器 `AsymBoxQuad` 无条件将外层迭代压缩至 $T \le 6\Phi_{\text{tot}}/m = O(\log(mUW))$（零 $s_{\min}$ 依赖）；
   - 串联势能垂直加、并联下确界卷积流量水平加的精确单调次微分对偶 + 树归纳小并大合并界 $\mathrm{mergeCost}(T) \le N\log_2 N$；18/18 实例（含 `SerialBottleneck(r=128)`、`ClampedBypassLad(r=64)`、`SerialFakePathTrap(r=64)` 及随机深层嵌套 SP 图 `m=513`）全部 `0.0` 守恒误差精确收敛。
3. **一般有界松弛图纯静态 $O(m\,\mathrm{polylog}\,n)$ 精确 IPM（Modules 24–25）：**
   - 基于 Räcke 伴随预处理 + Sherman 面积凸性 + 精确消去舍入，在松弛有下界 $c_0$ 的一般有向图上实现零动态树、纯静态 $O(m\,\mathrm{polylog}\,n)$ 收敛。
4. **`BoxQuad` 四路严格分离与无条件 $O(\sqrt{m}\log(mU))$ 原对偶托底（Modules 28–31）：**
   - 严格证明 `BoxQuad` 一致支配 Sherman、加权 Laplacian 与 `Hybrid(Sherman, Lap)`，给出精确 Huber-IRLS 等价恒等式、无条件 $O(m\log^2(mU))$（$\Phi_\alpha$）与 Ye 原对偶 $O(\sqrt{m}\log(mU))$（$\Phi_{\log}$）外层上界，以及高信号体制下零动态树静态二次舍入闭环。

---

### 1.2 一般图 $O(m\,\mathrm{polylog}\,n)$ 最大流两大主流路线的精确壁垒谱系（全部紧匹配 / 显式反例机证）

#### 路线 I：静态对称预言机 + 连续外层迭代（Modules 26, 29, 32–35）

| 子路线 | 紧匹配下界 / 显式反例 | 对应 Lean 4 模块与定理 |
|---|---|---|
| 纯 Sherman $\ell_\infty$-箱 | `EqOscillation` $\Omega(m)$ 稀释壁垒 | Module 26 (`equilibrium_oscillation_dilution_wall`) |
| `Hybrid(Sherman, Lap)` | `CleanTailLad(r)` 指数衰减电压壁垒（$\Omega(r)$） | Module 29 (`hybrid_simultaneous_failure_on_tail_ladder`) |
| 软阈值 `HT-Hybrid` / 多尺度 `MS-HT` / `L1-TOLL` | 单连通 `ConnTrapLad(r)` 欠罚与 $\frac{1}{4|y_{\text{sp}}|}$ 过罚分离 | Module 32 (`p0_connected_long_light_trap_kills_ht_sherman` / `p1_l1_toll_overcharges_small_y_spine_vs_boxquad`) |
| **精确免费 `BoxQuad` 与全知 $\ell_\infty$-信赖域势能最小化器** | **线性容量 ($U\le r+2$) `SerialBottleneckChain(r)`：$\Phi_\alpha$ 紧卡 $\Omega(m\log m)$、$\Phi_{\log}$ 紧卡 $\Omega(\sqrt{m}\log m)$（严密反驳 $D=O(\mathrm{polylog}\,m)$！）** | **Module 33**（4 条定理全闭环） |
| 对称 `BoxQuad` + 无限制精确线搜索 | 仍受下一级旁路上壁截停，每步至多跨 1 级（$\Omega(\sqrt{m})$） | Module 34 (`long_step_symmetric_boxquad_single_stage_cap`) |
| **单侧有向外层 `AsymBoxQuad`（外层 $O(\log(mUW))$）的内层求解** | **与精确有向最大流 1-to-1 双向等价**；四类对称求解器全线被击穿：`DiodeDominoChain` 击穿半光滑牛顿（$r+1$ 次）、`SerialFakePathTrap(U=1)` 击穿 `HomoSherman`（$r+1$ 次）、`Lmax_AGD` 条件数 $\kappa=\varepsilon^{-2}$、移位对称箱泄漏 $\frac{\varepsilon}{2}mU$ | **Modules 34–35**（定理 34.3, 35.1–35.4） |

#### 路线 II：全动态稀疏步数据结构 / 低伸展生成树（Modules 3, 17, 22–23, 27, 34, 36–37）

| 动态树范式 | 显式反例与精确壁垒 | 对应 Lean 4 模块与定理 |
|---|---|---|
| 权单调单层动态 MSF / Link-Cut / 随机 Multi-MSF | 2D 网格单波“降权—复原”（净变化 0）永久锁死蛇形树，精确平均伸展 $\frac{\sqrt{n}+1}{2}$；随机 MSF 呈 $k^{0.569}$ 分形增长 | Module 22, Module 34 (`flat_dynamic_msf_decrease_restore_hysteresis_wall`) |
| 局部绕路守卫换边（$\tau=1$ vs $\tau>1$） | 各向异性网格死锁 vs 螺旋三角链级联膨胀 | Module 27（3 条定理） |
| 逐边伸展守卫中点换边（$\ell_T(e') > \tau w(e')$） | 2D 网格最大伸展 $\ge k-1$ 导致无不动点死循环 | Module 36 (`stretch_guarded_swap_no_fixed_point_under_max_stretch_wall`) |
| 全局总伸展 1-换边局部搜索（$\Phi_{\text{str}}(T)$） | `StarShiftLocalMin(k=2W^2, W)`：严格 1-换边局部极小（0 改进换边），但伸展比 $\ge \frac{W}{2} = \Omega(\sqrt{n}) = \Omega(m^{1/4})$ | Module 36 (`star_shift_strict_1swap_local_minimum_omega_sqrt_n`) |
| 非递归加性度量 Voronoi / MPX / FRT LDD | `TwoBallToggleGraph(k)` 翻转 1 条桥边：急迫维护每步 $\ge \frac{n+3}{4}=\Omega(n)$ 顶点追索；懒惰维护单边伸展 $\frac{n-1}{2}=\Omega(n)$ | Module 36 (`voronoi_mpx_single_edge_toggle_recourse_vs_stretch_wall`) |
| 纯减量单调边长包络 IPM + 周期重置 | 冻结包络将逃逸退化为纯加法爬行（$\ge 4(1/s_0-1)$ 步/边），在 `SerialBottleneckChain` 呈 $\Omega(m^2)$ / 卡死 | Module 37 (`monotone_envelope_additive_crawling_wall`) |
| 递归收缩 / 扩展图层次（CKL+22 / GRST21） | 精确下界 $\max(\beta^L, n^{1/L}) \ge \exp(\sqrt{\ln n\cdot\ln\beta}) = 2^{\Omega(\sqrt{\log n\log\log n})} = n^{o(1)}$ | Module 3, Module 36 (`recursive_contraction_subpolynomial_barrier`) |
| 平面图精确动态负圈预言机 | 外表面单回流边归约精确平面距离查询（Abboud-Dahlgaard $\Omega(n^{1/2-o(1)})$ 条件壁垒） | Module 39 (`planar_exact_neg_cycle_reduces_to_distance_query`) |

#### 路线 III：其余三类一般图候选武器 — 原生有向预条件子 / 非树动态嵌入 / 组合阻断流（Module 40）

| 候选武器 | 显式反例与精确壁垒 | 对应 Lean 4 模块与定理 |
|---|---|---|
| **Weapon A**：有向扩展图分解 + 线性无视路由 | 前向最大流 DAG 100% 塌缩为单点 SCC（0 扩展图）；任意对称泛函 $\|R(-d)\|=\|R(d)\|$ 对单向拥塞失真无界 | Module 40 (`weaponA_linear_directed_preconditioner_impossibility_and_dag_scc`) |
| **Weapon B**：非树动态 Bourgain $\ell_1^d$ 嵌入（+ 动态稀疏化 / 非树 $j$-树） | `TwoBallToggleGraph(k)` 翻转 1 条边即触发 $\ge \frac{n+3}{4} = \Omega(n)$ 顶点坐标坍缩（实测 26.9%–35.0% 坐标变更） | Module 40 (`weaponB_bourgain_embedding_single_edge_toggle_omega_n`) |
| **Weapon C**：组合阻断流（Dinic / Goldberg-Rao / 非最短路松弛） | 1 轮击溃 `SerialBottleneck`，但单位容量 `DinicTower(k)` 锁死 $k\ge\sqrt{m}$ 轮、$\ge m\sqrt{m}$ 扫描；非最短路在 `BraessInterference(k)` 截流 50% 并强制逆转全部桥边 | Module 40 (`weaponC_dinic_goldberg_rao_sqrt_m_phase_wall` & `weaponC_relaxed_blocking_flow_braess_interference`) |
| **OMv 细粒度归约**：有向动态负圈 / 无向 $(3/2-\varepsilon)$ 最小比率圈 | 四层图 OuMv 精确归约：有向无穷近似间隙（封锁任意有限 $\kappa$ 近似有向预言机至 $\Omega(m^{1/2-o(1)})$ 更新）、无向 $3/2$ 近似间隙 | Module 41 (`oumv_directed_min_ratio_cycle_infinite_gap_reduction` & `oumv_undirected_min_ratio_cycle_three_halves_gap`) |
| **单调动态预言机**：纯增量包络 / 增减双图拆分 | 线性梯度斜对称性无法双侧封堵过期边（失真 $\frac{L+2}{3}$）；增减拆分将交替圈变为零圈完美匹配 | Module 41 (`incremental_only_skew_symmetry_bypass_wall` & `monotone_split_alternating_cycle_blindness`) |
| **终极 Boss（跨层追索 $\beta$）**：收缩层次 / 边界链接剪枝 / 扩展图 1-换边 & $k$-换边 / 直径受限 HLT | 亚临界阈值 $\ln\beta \le \frac{c^2(\ln\ln n)^2}{\ln n}$ 封杀一切常数 $\beta_0 > 1$；边界链接剪枝 $\beta \ge 16+8c\log n$；`DumbbellExpander(D)` 击穿 1-换边与 HLT；**`DoubleBroom(L, q)`（$\phi \ge 1/L$）无条件鸽巢证明任意 $k < \frac{n-2}{2L} = \Omega(\frac{n}{\log n})$ 换边必翻倍直径** | Modules 45–46 (`subcritical_beta_threshold_for_polylog`、`double_broom_pigeonhole_untouched_tails`、`double_broom_kswap_diameter_doubling_wall`) |
| **多树随机集成 / DP 去自适应化**：$K$-Tree Ensemble + 懒重建 / BKM+22 差分隐私 | $\Delta$-正则 $\phi$-扩展图上仅 $\le K$ 次自适应重心增权同步摧毁全部 $K$ 棵树（`AvgStretch >= (2*phi/Delta^2)*W`）；懒重建 $W_{\text{reb}}/K \ge Cm$ 零摊还增益；DP $K\ge c\sqrt{T}$ 副本锁定 $\Omega(m^{3/2})$ | Module 47 (`expander_centroid_cut_load_omega_n`、`multitree_ensemble_adaptive_k_deletion_total_destruction`、`multitree_lazy_rebuild_zero_amortized_gain`、`dp_oblivious_reduction_m_three_halves_wall`) |
| **纯减量有向 SSSP + MWU / Push-Relabel** | 浅层有向网获 $O(m h_{\max}\mathrm{polylog})$ 正面解，但长跳纯 DAG 乘性/加性/拓扑二叉树舍入均锁死 $\Omega(m n/\varepsilon)$；Push-Relabel 死胡同链强制 $\Omega(n^2)$ 重标号，高度截断 $h_{\max} < L$ 彻底零流 | Module 48 (`mwu_decremental_sssp_positive_shallow_bound`、`dag_hop_rounding_multiplicative_and_additive_wall`、`dag_topological_binary_rounding_sum_barrier`、`push_relabel_deadend_quadratic_relabels_and_height_cap_wall`) |

---

## 二、48 个 Lean 4 机证模块总索引（192 条主定理）

- **Modules 1–10（基础 $\ell_1$-IPM、线性路由、M1.0 随机游走覆盖与不确定性原理，37 定理）：**
  `L1IPM_Witness`, `LinearRouting_MinRatio`, `RecursionTradeoff_Barriers`, `ExpanderMatching_HopcroftKarp`, `FlatTrie_Linearity`, `Round1_DualTrack_Theorems`, `M1_0_RandomWalkOverlay`, `M1_0_AuditClosure`, `Round2_Track1_Track2`, `Round3_Uncertainty_And_Proxy`.
- **Modules 11–15（Stage 2A 无权扩展图与静态纪元快照鞅提取，25 定理）：**
  `Stage2A_LazyOffset_Hodge`, `Stage2A2_ShiftAndCutDichotomy`, `Stage2A2b_HodgeL1_L2Sampling`, `Stage2A2b_MartingaleCycleExtraction`, `Stage2A_EpochSnapshot_Complete`.
- **Modules 16–23 & 27（Stage 2B 加权冻结、追索壁垒、蛇形反例、2-边割盲区与绕路守卫二分，31 定理）：**
  `Stage2B_WeightedBarriers_And_Freezing`, `Stage2B_RecourseWall_And_Teleport`, `Stage2B_CoreCutDecomp_Positive`, `Stage2B_MultiscaleUnfolding_Gap12`, `Stage2B_BridgePromotion_WeightedShift`, `Stage2B_MSFSwap_Cascade_And_L1Oblivious`, `Stage2B_RealIPM_SnakeRefutation`, `Stage2B_2EdgeCut_Cancellation`, `Stage2B_DetourGuarded_Swap_Dichotomy`.
- **Modules 24–26 & 28–33（Stage 3 有界松弛一般图、`Hybrid`、`BoxQuad` 四路分离、无条件 $O(\sqrt{m})$ 托底与线性容量 `SerialBottleneckChain` 终局反驳，39 定理）：**
  `Stage3_BoundedSlack_GeneralGraph_IPM`, `Stage3_RackeSherman_BatchOracle`, `Stage3_BatchLinfIPM_UnboundedSlack`, `Stage3_Hybrid_Sherman_Laplacian`, `Stage3_BoxQuad_FourWaySeparation`, `Stage3_BoxQuad_Convergence_And_QuadraticRounding`, `Stage3_HodgeTruncated_And_PrimalDual_BoxQuad`, `Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost`, `Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog`.
- **Modules 34–48（双出路 `AsymBoxQuad` 双向等价、动态树五大范式壁垒、Track 1 减量包络证伪、Track 2 精确串并联 $O(m\log^2 m\log(mUW))$、任意有界树宽零 Cholesky 双层累加器 $O(m(\tau+1)^3\log n\log^2(mUW))$、Weapons A/B/C、OMv 细粒度归约、完整单调不可能性、热带秩-1/APSP 紧性、端到端可执行算法机械证明、终极 Boss 亚临界 $\beta$、`DoubleBroom` 无条件 $k$-换边壁垒、多树集成/DP 及纯减量 MWU+有向 SSSP / Push-Relabel，60 定理）：**
  `Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis`, `Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers`, `Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall`, `Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad`, `Stage3_BoundedTreewidth_TropicalL1IPM`, `Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction`, `Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls`, `Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM`, `Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN`, `Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound`, `Stage3_EndToEnd_Verified_SP_And_Tropical_Executable`, `Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander`, `Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall`, `Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall`, `Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel`.
