# 可复用的子定理

[路线图](README.md) · [逐条声明](index.md) · [勘误](audit.md)

**机证**仅指链接中带全部假设的 Lean 命题。**纸笔**标记补出的数学论证。**待证**表示在现有材料中没有找到足够证明。本文使用 $B^\top$ 表示散度，$s^+=u-f,\ s^-=f-l$，$L=\mathrm{diag}(\ell)$。比率只在非零方向上定义。

## 1　稀疏步 IPM 的接口

**机证 · [M01](proofs/M01_L1IPM_Witness.lean#L58)**　令 $G=c^\top f-F^*>0$，$\Delta=f^*-f$，两流可行且 $c^\top\Delta=-G$。记

$$
P=\sum_e[(s_e^+)^{-\alpha}+(s_e^-)^{-\alpha}],\qquad
\ell_e=(s_e^+)^{-1-\alpha}+(s_e^-)^{-1-\alpha},
\qquad g=\nabla(20m\log G+P).
$$

当 $\alpha>0$、两侧松弛为正、$2\alpha P\le19m$ 且 $\|L\Delta\|_1>0$ 时，$g^\top\Delta/\|L\Delta\|_1\le-\alpha$。边界条件只用于存在性，算法不能读取 $\Delta$。逐边按 $\Delta_e$ 的符号展开后有 $g^\top\Delta\le-20m+2\alpha P-\alpha\|L\Delta\|_1$。R02 更强的 $-19m$ 余量要求 $2\alpha P\le m$。若只知总势能上界，需同时限制 $G$ 的下界才能隔离 $P$。

**机证与纸笔 · [M02](proofs/M02_LinearRouting_MinRatio.lean#L51) 和 [M10](proofs/M10_Round3_Uncertainty_And_Proxy.lean#L97)**　令 $R$ 线性路由零和需求，在该子空间 $B^\top R=I$。设 $C_e=(I-RB^\top)\mathbf1_e$。则 $B^\top C_e=0$ 且 $\sum_e\Delta_e C_e=\Delta$。若 $D_e\ge\|LC_e\|_1$，只需证明

$$\sum_e|\Delta_e|D_e\le\kappa\|L\Delta\|_1.$$

三角不等式给出 $\alpha\|L\Delta\|_1\le\sum_e|\Delta_e||g^\top C_e|$，故存在 $D_e>0$ 使 $|g^\top C_e|/D_e\ge\alpha/\kappa$。零方向可删除。在严格内点，取好方向的正负号并缩放即可。M10 的逐边代理上界是更强的充分条件。若只控制无权平均伸展，$\Delta$ 可能集中在坏边上。

**条件预算 · [M01](proofs/M01_L1IPM_Witness.lean#L107)、[M21](proofs/M21_Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean)、[M43](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L58)**　若找到比率至多 $-\alpha/\kappa$ 的方向，缩放至 $\|L\,df\|_1=1/(4\kappa)$，且真实势能余项至多 $2\alpha\|L\,df\|_1^2$，每步降至少 $\alpha/(8\kappa^2)$。可用总势差 $P_{\rm budget}$ 给出 $T\le8\kappa^2 P_{\rm budget}/\alpha$。M43 的另一组常数为比率 $-\alpha/4$、步幅 $1/32$、误差 $4\alpha/32^2$，得下降 $\alpha/256$。两组都需证明可行性、余项、真实梯度质量和总预算。长度翻倍次数的收费不能直接覆盖 $20m/G$ 同时影响的全图梯度。

## 2　哪些快照结论可以跨阶段搬用

| 机证位置 | 可以引用的命题 | 还需在算法层验证 |
|---|---|---|
| [M07](proofs/M07_M1_0_RandomWalkOverlay.lean)、[M08](proofs/M08_M1_0_AuditClosure.lean) | 深度 $\le H$ 的祖先表，其子树加权体积之和 $\le H\sum_v d_v$。平稳命中和修复期望在给定概率界下可合计。 | 固定对交换性不自动覆盖由先前答案选出的更新。 |
| [M14](proofs/M14_Stage2A2b_MartingaleCycleExtraction.lean)、[M15](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L92) | 对非零向量 $h_s,h_t$，若 $p_i(e)=h_i(e)^2/\|h_i\|_2^2$，则 $\|p_t-p_s\|_1\le4\|h_t-h_s\|_2/\|h_s\|_2$。 | 当前好边集的质量、条件二阶矩、闭合环和联合失败率。R14 依赖扩展度与最小松弛。 |
| [M15](proofs/M15_Stage2A_EpochSnapshot_Complete.lean#L259) | 若 $g=(20m/G)c+b$，$\lvert g^\top df\rvert,\lvert b^\top df\rvert\le1$，则 $\lvert c^\top df\rvert/G\le1/(10m)$。 | 两个截断同时成立并保留进展。 |
| [M16](proofs/M16_Stage2B_WeightedBarriers_And_Freezing.lean) | 归一化障碍梯度绝对值 $\le\alpha$，单位宽下有进一步的导数界。 | 梯度趋稳并不保证电导 $\ell^{-2}$ 对应的图仍快速混合。 |
| [M18](proofs/M18_Stage2B_CoreCutDecomp_Positive.lean)、[M19](proofs/M19_Stage2B_MultiscaleUnfolding_Gap12.lean) | 若两部分总长度 $\le M L_c$ 且总信号绝对值 $\ge\alpha L_c$，零长度部分信号为零，则一部分比率至少 $\alpha/M$。若 $\widehat D_0\le2DB$，$\widehat D_{i+1}\le2DB^{i+2}+(2D+1)\widehat D_i$，$B\ge4D+2$，则 $\widehat D_i\le4DB^{i+1}$。 | 构造这样的分解、动态维持层内直径，计入拆分和查询。 |
| [M24](proofs/M24_Stage3_BoundedSlack_GeneralGraph_IPM.lean#L202) | $\mathbb E X\ge\mu>0$ 且 $X\le3M$ 时，$\Pr[X\ge\mu/2]\ge\mu/(6M)$。对 $\lvert\delta\rvert\le\epsilon s,\epsilon\le1/2$，$s^{-2}$ 的一阶误差至多 $16\epsilon^2 s^{-2}$。 | 先保证冻结信号和逐项上界。对 $s^{-1-\alpha}$ 应另用其导数，不能直接套平方倒数。 |

**纸笔补充**　$0<\alpha\le1$ 时取 $p=1+\alpha$，$|x|\le\epsilon\le1/2$，由二阶导数得 $|(1+x)^{-p}-1+px|\le p(p+1)2^{p+2}\epsilon^2/2\le48\epsilon^2$。取 $x=\delta/s$，乘 $s^{-p}$ 即得需要的相对误差。此修补不涉及采样器、数据结构或全程复杂度。

## 3　批步与单侧残差

**机证 · [M25](proofs/M25_Stage3_RackeSherman_BatchOracle.lean)、[M26](proofs/M26_Stage3_BatchLinfIPM_UnboundedSlack.lean)、[M29](proofs/M29_Stage3_BoxQuad_FourWaySeparation.lean)、[M30](proofs/M30_Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean)、[M31](proofs/M31_Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean)**　保留归一化割行和、给定修正向量时的箱可行性和目标损失、截断后的信号预算、逐点 Huber 恒等式、射线最优性和范数比较。例如 $S=v^\top y,\ E=\|y\|_2^2$，若 $y$ 在射线 $[0,y]$ 上最大化 $S-2\alpha E$，在缩放系数 1 处左导数非负，故 $S\ge4\alpha E$。这不提供最优 $y$ 的求解器。修正向量的范数界也不能代替散度等式。

**纸笔 + 新增机证 · [M34](proofs/M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean#L59) 和 [Repairs](checks/Repairs.lean#L7)**　给定严格内点和已知正差距 $G$，设 $d=d^+-d^-$ 为环流，$0\le d^\pm\le s^\pm/4$。令 $p(z)=z+4z^2/3$，定义

$$
J(d)=\frac{2m}{G}c^\top d+
\sum_e [p(d_e^+/s_e^+)+p(d_e^-/s_e^-)].
$$

取 $d=(f^*-f)/4$ 并按正负部分拆分。它可行，且每条边最多一项非零，$\max_{[0,1/4]}p=1/3$，故 $J\le-m/2+m/3=-m/6$。**只要内层返回任意满足这个阈值的可行步**，惩罚非负就给出 $c^\top d\le-G/12$，更新仍在内点，因而 $0\le G'\le(11/12)G$。若 $G'=0$ 则终止。于是到达 $0<\epsilon<G_0$ 至多需 $\lceil\log(G_0/\epsilon)/\log(12/11)\rceil$ 轮。若内层只保留一半改进，则改成 $J\le-m/12$ 和 $23/24$。新增 Lean 证明覆盖前一种情形的标量推导与迭代归纳。可行见证来自上面的纸笔论证。

这个推导避开了对数势能初末差。它保留了内层算法、未知最优值、可行初始化、位复杂度及精确恢复五项义务。对容许任意给定目标值的版本，若目标可由某可行流达到，可改用该流作见证，越过目标时停止。若目标不可达，仍需可验证的失败判据。

## 4　结构化图

- **[M37](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L120)** 给出串联支撑线相加、并联公共斜率认证固定总流最优、零斜率充分性。对二叉树按较小孩子的叶数收费，累计 $\le N\log_2N$，因为每次被收费的叶子所属规模至少翻倍。尚需证明断点表示、恢复和实际操作成本。
- **[M44](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L100)** 对非负容量的两端串并联表达式，递归容量取串联最小、并联求和。每个 $0\le d\le\mathrm{cap}$ 都有递归可行分配。纸笔上在叶子选该边，串联选较小子割，并联取两子割之并，得到同值割。给定表达式时缓存每个子容量，分配和取割共 $O(m)$ 次算术操作。Lean 中两个容量函数定义相同，未输出图上的割集，更未涉及费用。
- **[M38](proofs/M38_Stage3_BoundedTreewidth_TropicalL1IPM.lean)、[M39](proofs/M39_Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean)** 对给定环、正长度，$g_C+\lambda\ell_C<0\iff g_C/\ell_C<-\lambda$。已有比率 $\le-\alpha/2$ 的见证时，$\lambda=\alpha/4$ 足够。对带符号环流可先按符号定向，沿正流找环、减去瓶颈、反复分解，长度可加，故至少一个环达到整体比率。这里需要当前权值。
- **[M43](proofs/M43_Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean#L81)、[M44](proofs/M44_Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean#L203)** 若 $D$ 对角为零、满足三角不等式且 $D(v,u)+w'\ge0$，则 $\min(D_{ab},D_{au}+w'+D_{vb})$ 仍满足这些性质。若 $D$ 原本是有限最短路矩阵，单弧降权后可删除非负环，使最短路至多用一次新弧，从而得到更新公式。Johnson 势保持给出负对角的可靠性。增权、不可达、负圈见证恢复和延迟更新另证。
