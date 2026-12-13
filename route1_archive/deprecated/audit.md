# Route 1 审计与勘误

[路线图](README.md) · [受限下界](barriers.md) · [完整索引](index.md) · [重跑摘录](evidence/selected.log) · [独立检查](evidence/counterexamples.txt)

以下以正文中实际出现的假设、程序实际执行的更新和断言为准。旧报告里“端到端”“精确”“紧下界”需要分别核实。脚本正常退出与论文结论成立是两项不同的检查。

## 1　R26 的串行瓶颈链应重新开放

**判定**　保留单边增长帽和条件分段计数。撤回由现有材料推出的 $\Omega(m\log m)$ 与 $\Omega(\sqrt m\log m)$ 无条件结论。精确 BoxQuad 与真实势能最小化器的轮数各自待证。

1. [M33.1](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean#L48) 只在有指定驻点不等式时推出贴壁。在当前箱子边界上，向旁路挪流未必可行。一次局部箱优化也不等于在下一迭代点对无箱势能驻定。
2. [M33.3](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean#L181) 输入有序阶段、入口贴壁 hslam、出口越界 hcross 和增长帽 hesc。若 $(5/4)^K s_0\le1$，单阶段至少 $K+1$ 步，合计 $D(K+1)$ 步。对幂障碍，$x\le1$ 才能直接由 $x^{-1-\alpha}\ge x^{-1}$ 得增长帽，可截到首次超过 1。[M33.4](proofs/M33_Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean#L266) 已把 $d(K+1)\le T$ 写作 hT。还缺在同一条合法轨迹上构造足够多不重叠阶段，并证明统一的 $s_0$ 小到能取 $K=\Omega(\log m)$。
3. [构图](experiments/verify_sprint18_p0_serial_bottleneck_refutes_boxquad.py#L25) 的回流边费用为 $-(r+1)$，故 $W=r+1$。初始费用 $-r/2-3/4$，最优费用 $-(r+2)-r(r+1)/2$，差距 $G_0=(2r^2+4r+5)/4$。因此 $q=\Theta(r^2)$ 时 $q/G_0=\Theta(1)$。R26 写成 $\Theta(r^2)$。全程最小松弛也不能说明每阶段入口的松弛。
4. [Sprint 19](experiments/verify_sprint19_p0_alpha_vs_logbarrier_serial_chain.py#L107) 的 Alpha-OMNI 内层在固定总流增量下使用旧的 $a_t=q/G_t$。真实的对数项导数应为 $q/(G_t+c^\top d)$，通过同一个分母耦合各级。脚本用有限次牛顿迭代求替代问题，再评估真实势差。重跑 $r=32$ 得到 736 和 741 步，后者不能用作全知最优解的证据。

### 纸笔反例　只限制对称步幅和势能下降，仍有短路径

取同一条链，$r\ge4$，$m=2r+1$，$f(t)=(1-t)f_0+tf^*$，从 $t=0$ 到 $t_*=1-1/(32G_0)$。可行性由凸性给出，$G(t)=(1-t)G_0$。令 $\rho=1/[4(r+2)]$，每步增加

$$
h=\min\{t_*-t,\ (t+\rho)/32,\ (1-t)/32\}.
$$

任一松弛 $s$ 都是仿射函数。若它增加，由 $s(0)\ge1/4$、$s'\le r+2$，得 $s'/s(t)\le1/(t+\rho)$。若它减小，由 $s(1)\ge0$，得 $|s'|/s(t)\le1/(1-t)$。故每侧相对变化 $\le1/32$。取脚本的 $\alpha=1/(4\log_2m)$。全段 $s(t)\ge1/(128G_0)\ge m^{-8}$，故 $s^{-\alpha}\le4$。两侧相加给出 $\ell_e(t)|df_e|\le2\cdot4/32=1/4$，对数障碍同样成立。

每条边至多一侧松弛减小，幂障碍总导数至多 $4\alpha m/(1-t)$，而 $20m\log G$ 导数为 $-20m/(1-t)$。对数障碍总导数至多 $m/(1-t)$，取 $q=2m$ 也严格下降。前段 $t+\rho$ 每步乘 $33/32$，后段 $1-t$ 每步乘 $31/32$，末步截短，合计 $O(\log r)$ 步到差距 $1/32$。[检查脚本](checks/counterexamples.py) 在 $r=512$ 得 685 步。

这条路知道 $f^*$，仅反驳“几何本身强制长轨迹”。它没有被证明是任一局部优化器实际选择的轨迹。

## 2　正面算法声明的范围

| 原结论 | 核查与修订 |
|---|---|
| R03 的一般图多尺度 ES 路由 | [R10 §3](../../10_M1_1_2D_grid_barrier.md) 已修正。$\sqrt n$ 条单位边按步长 $\sqrt n/(C\log^2 n)$ 向上取整，总长可达 $n/(C\log^2 n)$。保留 Trie 线性和固定条件下的修复预算。 |
| R14、R20 的快照已解精确流 | [网格生成器](experiments/verify_stage3_bounded_general_graph_ipm.py#L178) 取 $f_0=1/2$，在增量箱 $[-1/4,1/4]$ 求参考流 $f_{\rm ref}$。只要它改善费用，$2f_{\rm ref}-f_0$ 在原箱仍可行，散度相同且费用更低。8×8、seed 50 的参考费用为 $-8.85142118$，可行解为 $-15.96746466$。该脚本还调用 NetworkX 最小费用流。R14 的重建间隔含 $c_0$，一般只能从所列估计得到 $m/\mathrm{polylog}\,n$ 量级的下界。 |
| R21、R23–24 的静态内层和原对偶保底已经闭合 | [M25](proofs/M25_Stage3_RackeSherman_BatchOracle.lean) 给定修正、预处理与惩罚界，未构造低成本守恒修正。[M30](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean) 活跃预算依赖 hdrop，[M31](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean) 给范数下界和球包含。须另证带双侧容量的原对偶可行性、每步更新、停止和每轮实现。 |
| R27–28 的单次近似等价精确流 | [M35](proofs/M35_Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean#L55) 以 $F^*>0$、目标比较和泄漏界为输入，只得 $d_{\rm ret}\ge13F^*/120$ 和泄漏上界。负向泄漏再小也需要修正。若已有路径分解，可删掉用非法弧的路径，损失至多泄漏之和，仍须计时。[Sprint 27](experiments/verify_sprint27_atomic1_threeway_separation_and_equivalence.py) 给 $0.4995$ 对 $2$。没有得到反向用精确流快速求一般二次内层的算法。 |
| R30 精确 SP 最小费用流 | [M37.4](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L234) 的 hT_ub、hstep_ub 已给外层次数和单次代价。[Sprint 32](experiments/verify_sprint32_track2_exact_sp_asymboxquad_mincostflow.py#L202) 实际合并会拼接、排序、遍历断点，计数器累加假想的小并大开销。依次并入不同斜率区间的单边时断点数可线性增长，逐层扫描可达二次。程序输入 $F^*$，返回迭代数、差距、守恒误差和估计开销。部分容量非整数，随机 513 边例差距仍为 0.0405。 |
| R31–36 有界树宽精确流 | [M42](proofs/M42_Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean#L74) 预设 hpack 和总质量上界，[M43](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L58) 预设真实下降所需的线性项、余项和 hprog。[M44](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L136) 仅含递归 SP 容量与可行性、矩阵不变量。 |
| R32 平面下界、R35 APSP 紧性 | [M39](proofs/M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean) 是距离阈值等价，[M43.4](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L140) 是固定 $(i,j)$ 的比较式。还需平面端点限制、归约开销及对整个矩阵输出或批量决策的论证。 |

### 树宽分支必须补的三项证明

1. **证书有效性。** 设参考时有 $g_{\rm ref}^\top C<-(\alpha/4)\ell_{\rm ref}(C)$。若只证明误差至多 $\delta\alpha\ell_{\rm ref}(C)$、当前长度至多 $(1+\epsilon)\ell_{\rm ref}(C)$，可保证的比率只有 $-\alpha(1/4-\delta)/(1+\epsilon)$（需 $\delta<1/4$）。不能原样代入 M43。需另控 $20m/G$ 的漂移并为余项留余量。
2. **摊还。** [Sprint 37](experiments/verify_sprint37_two_tier_tau3_logn_treewidth_ipm.py#L191) 中直接更新、溢出和改路径前的下推都能触发计数。要证明每笔收费有唯一来源，包括未满阈值的强制下推、重复刷新、子树内合并、全局重建。仅有势能下降不能推出费用差距单调，也不能直接把重建次数设为对数。
3. **实现。** [实际步](experiments/verify_sprint37_two_tier_tau3_logn_treewidth_ipm.py#L284) 递归展开路径，取 $0.2/\ell_{\rm cyc}$，M43 用 $1/32$ 的归一化步。程序每 20 步重算全图差距，使用预置 $F^*$，只断言差距小于 0.05、散度误差和刷新计数。旧图表中的 BagOps 忽略展开和扫描。数值曲线不能认证宣称的运行时间。

## 3　需要纠正的下界方向

- **R37 的剪枝不等号反了。** [M45.2](proofs/M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean#L88) 推出 $\mathrm{ext}+\mathrm{cutP}+\mathrm{redec}\le(16+8c\log n)t$。零工作量也符合这些标量前提。[新增机证](checks/Repairs.lean) 给出反模型。它只能说明这份分析太松，不能判定该设计失败。
- **R38–39 的量词和常数。** M46.4 只处理体积 $\le2L$、割数 $\ge2$ 的集合。M47.2 把每棵树都已坏写进 hbreak。详见[双扫帚与多树修正](barriers.md)。Sprint 45 所称的最优换边只测了一种构造，随机匹配取集合并也不保证每个叶点的度恰为 6。
- **R40 的浅层流与 DAG。** [M48](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean#L50) 的正面界假设工作上界，负面界反过来假设 $W\ge m(2D/\delta)$。取整深度不等于工作下界。[Sprint 47](experiments/verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py#L155) 在每轮残余图重建权值，每次找路径重新运行堆式 Dijkstra，并以已知 Dinic 值辅助停止。浅层原图不保证残余图仍浅。误差 $2.65\cdot10^{-5}$ 仅表明数值接近。

### Push–Relabel 的两个独立问题

[M48.4](proofs/M48_Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean#L152) 用 hrel 直接假设 $Ln\le R$。[原脚本](experiments/verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py#L295) 只断言 $R\ge\lfloor Ln/2\rfloor$。当 $L=128,n=130$ 时，$R=16512<16640$。**强常数已被反驳**，仍能对原始无全局重标号的链式实现证明二次阶。

纸笔修补如下。初始源高 $n$，中间 $L$ 个点高 0，前 $L$ 条弧容量 2，末弧容量 1。预流饱和第一弧。起初每个中间点首次到达高度 1 并向右传 2，末点向汇传 1，余下 1 个单位。此后任一时刻仅一个中间点活跃。末点此刻可通过高度 2 向左推。每次后续收到余流时，刚推入它的邻点高度比它高 1，反向残余弧存在。没有其他活跃点会在此时改该邻点的高度，因此每次重标号至多升 2。回推到源之前，点 1 高度为 $n+1$，每条下游弧流量为 1，中间点之间的正向残余弧均存在。有效高度不等式给 $h_i\ge n+1-(i-1)$。累加高度再除以 2，得 $R\ge[L(n+1)-L(L-1)/2]/2=\Omega(L^2)$。此论证限定按脚本次序扫描，末点首次高度 1 时只能向汇推，且没有启发式改标。

**高度截断零流结论也不成立。** hadm 要求同一时刻整条路径每边都可推。逐次推流允许不同时间改变高度。单位链 $s\to a\to b\to t$，限制高度 2，源高 2，预流饱和第一弧。先令 $a$ 高 1 向高度 0 的 $b$ 推，再令 $b$ 高 1 向汇推，最终可行流值 1。[可执行反例](checks/counterexamples.py) 与 [高度关系机证](checks/Repairs.lean) 分开保存。原 Python 只断言截断值小于路径长度，未运行截断算法。
