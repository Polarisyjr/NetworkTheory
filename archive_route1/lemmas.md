# 可复用的子定理

[路线图](../ROADMAP.md) · [逐条声明](../index.md)

**机证**仅指链接中带全部假设的 Lean 命题。**纸笔**标记补出的数学论证。**待证**表示在现有材料中没有找到足够证明。本文使用 $B^\top$ 表示散度，$s^+=u-f,\ s^-=f-l$，$L=\mathrm{diag}(\ell)$。比率只在非零方向上定义。

## 1　稀疏步 IPM 的接口

**机证 · [M01](proofs/M01_Witness.lean#L39)**　令 $G=c^\top f-F^*>0$，$\Delta=f^*-f$，两流可行且 $c^\top\Delta=-G$。记

$$
P=\sum_e[(s_e^+)^{-\alpha}+(s_e^-)^{-\alpha}],\qquad
\ell_e=(s_e^+)^{-1-\alpha}+(s_e^-)^{-1-\alpha},
\qquad g=\nabla(20m\log G+P).
$$

当 $\alpha>0$、两侧松弛为正、$2\alpha P\le19m$ 且 $\|L\Delta\|_1>0$ 时，$g^\top\Delta/\|L\Delta\|_1\le-\alpha$。边界条件只用于存在性，算法不能读取 $\Delta$。逐边按 $\Delta_e$ 的符号展开后有 $g^\top\Delta\le-20m+2\alpha P-\alpha\|L\Delta\|_1$。更强的 $-19m$ 余量要求 $2\alpha P\le m$。若只知总势能上界，需同时限制 $G$ 的下界才能隔离 $P$。

**机证与纸笔 · [M02](proofs/M02_Routing.lean#L29) 和 [M10](proofs/M10_Proxy.lean#L49)**　令 $R$ 线性路由 $\mathrm{im}(B^\top)$ 内的需求，在该子空间 $B^\top R=I$。设 $C_e=(I-RB^\top)\mathbf1_e$。则 $B^\top C_e=0$ 且 $\sum_e\Delta_e C_e=\Delta$。取 $\kappa>0$。若 $D_e\ge\|LC_e\|_1$，只需证明

$$\sum_e|\Delta_e|D_e\le\kappa\|L\Delta\|_1.$$

三角不等式给出 $\alpha\|L\Delta\|_1\le\sum_e|\Delta_e||g^\top C_e|$，故存在 $D_e>0$ 使 $|g^\top C_e|/D_e\ge\alpha/\kappa$。零方向可删除。在严格内点，取好方向的正负号并缩放即可。M10 的逐边代理上界是更强的充分条件。若只控制无权平均伸展，$\Delta$ 可能集中在坏边上。

**条件预算 · [M01](proofs/M01_Witness.lean#L83)**　若找到比率至多 $-\alpha/\kappa$ 的方向，缩放至 $\|L\,df\|_1=1/(4\kappa)$，且真实势能余项至多 $2\alpha\|L\,df\|_1^2$，每步降至少 $\alpha/(8\kappa^2)$。可用总势差 $P_{\rm budget}$ 给出 $T\le8\kappa^2 P_{\rm budget}/\alpha$。纸笔推导的另一组常数为比率 $-\alpha/4$、步幅 $1/32$、误差 $4\alpha/32^2$，得下降 $\alpha/256$。两组都需证明可行性、余项、真实梯度质量和总预算。长度翻倍次数的收费不能直接覆盖 $20m/G$ 同时影响的全图梯度。

## 2　哪些快照结论可以跨阶段搬用

| 机证位置 | 可以引用的命题 | 还需在算法层验证 |
|---|---|---|
| [M07](proofs/M07_Subtree.lean) | 深度 $\le H$ 的祖先表，其子树加权体积之和 $\le H\sum_v d_v$。两条同根路径的边流相减，内部散度望远镜消去。 | 另证路径分布、更新成本和对自适应查询的保证。 |
| [M14](proofs/M14_Moments.lean)、[M15](proofs/M15_Snapshot.lean#L60) | 对非零向量 $h_s,h_t$，若 $p_i(e)=h_i(e)^2/\|h_i\|_2^2$，则 $\|p_t-p_s\|_1\le4\|h_t-h_s\|_2/\|h_s\|_2$。 | 当前好边集的质量、条件二阶矩、闭合环和联合失败率。应用时需跟踪扩展度与最小松弛。 |
| [M15](proofs/M15_Snapshot.lean#L219) | 若 $g=(20m/G)c+b$，$\lvert g^\top df\rvert,\lvert b^\top df\rvert\le1$，则 $\lvert c^\top df\rvert/G\le1/(10m)$。 | 两个截断同时成立并保留进展。 |
| [M16](proofs/M16_NormalizedBarrier.lean) | 归一化障碍梯度绝对值 $\le\alpha$，单位宽下有进一步的导数界。 | 梯度趋稳并不保证电导 $\ell^{-2}$ 对应的图仍快速混合。 |
| [M18](proofs/M18_SignalSplit.lean)、[M19](proofs/M19_Multiscale.lean) | 若两部分总长度 $\le M L_c$ 且总信号绝对值 $\ge\alpha L_c$，零长度部分信号为零，则一部分比率至少 $\alpha/M$。若 $\widehat D_0\le2DB$，$\widehat D_{i+1}\le2DB^{i+2}+(2D+1)\widehat D_i$，$B\ge4D+2$，则 $\widehat D_i\le4DB^{i+1}$。 | 构造这样的分解、动态维持层内直径，计入拆分和查询。 |
| [M24](proofs/M24_FrozenSignal.lean#L149) | $\mathbb E X\ge\mu>0$ 且 $X\le3M$ 时，$\Pr[X\ge\mu/2]\ge\mu/(6M)$。对 $\lvert\delta\rvert\le\epsilon s,\epsilon\le1/2$，$s^{-2}$ 的一阶误差至多 $16\epsilon^2 s^{-2}$。 | 先保证冻结信号和逐项上界。对 $s^{-1-\alpha}$ 应另用其导数，不能直接套平方倒数。 |

**纸笔补充**　$0<\alpha\le1$ 时取 $p=1+\alpha$，$|x|\le\epsilon\le1/2$，由二阶导数得 $|(1+x)^{-p}-1+px|\le p(p+1)2^{p+2}\epsilon^2/2\le48\epsilon^2$。取 $x=\delta/s$，乘 $s^{-p}$ 即得需要的相对误差。此修补不涉及采样器、数据结构或全程复杂度。

## 3　批步与单侧残差

**机证 · [M25](proofs/M25_Correction.lean)、[M26](proofs/M26_Truncation.lean)、[M29](proofs/M29_Quadratic.lean)、[M30](proofs/M30_Ray.lean)、[M31](proofs/M31_Norms.lean)**　保留归一化割行和、给定修正向量时的箱可行性和目标损失、截断后的信号预算、逐点 Huber 恒等式、射线最优性和范数比较。例如 $S=v^\top y,\ E=\|y\|_2^2$，若 $y$ 在射线 $[0,y]$ 上最大化 $S-2\alpha E$，在缩放系数 1 处左导数非负，故 $S\ge4\alpha E$。这不提供最优 $y$ 的求解器。修正向量的范数界也不能代替散度等式。

**纸笔 + 新增机证 · [M34](proofs/M34_OneSided.lean#L7) 和 [Repairs](proofs/Repairs.lean#L7)**　给定严格内点、最优目标值 $F^*$ 和已知正差距 $G$，设 $d=d^+-d^-$ 为环流，$0\le d^\pm\le s^\pm/4$。令 $p(z)=z+4z^2/3$，定义

$$
J(d)=\frac{2m}{G}c^\top d+
\sum_e [p(d_e^+/s_e^+)+p(d_e^-/s_e^-)].
$$

取 $d=(f^*-f)/4$ 并按正负部分拆分。它可行，且每条边最多一项非零，$\max_{[0,1/4]}p=1/3$，故 $J\le-m/2+m/3=-m/6$。**只要内层返回任意满足这个阈值的可行步**，惩罚非负就给出 $c^\top d\le-G/12$，更新仍在内点，因而 $0\le G'\le(11/12)G$。若 $G'=0$ 则终止。于是到达 $0<\epsilon<G_0$ 至多需 $\lceil\log(G_0/\epsilon)/\log(12/11)\rceil$ 轮。若内层只保留一半改进，则改成 $J\le-m/12$ 和 $23/24$。新增 Lean 证明覆盖前一种情形的标量推导与迭代归纳。可行见证来自上面的纸笔论证。

这个推导避开了对数势能初末差。它保留了内层算法、未知最优值、可行初始化、位复杂度及精确恢复五项义务。对容许任意给定目标值的版本，若目标可由某可行流达到，可改用该流作见证，越过目标时停止。若目标不可达，仍需可验证的失败判据。

**对称步的条件计数 · [M33](proofs/M33_Escape.lean#L114)**　给定 $D$ 个依次不重叠的阶段，每段有一条正流量边从 $x\le s_0$ 增至 $x>1$，且每步 $x'\le5x/4$。若 $(5/4)^K s_0\le1$，则每段至少 $K+1$ 步，总步数至少 $D(K+1)$。实际优化器是否形成这些阶段，尤其能否逐段保证入口 $x\le s_0$，仍待证明。

## 4　结构化图

- **[M37](proofs/M37_SeriesParallel.lean#L58)** 给出串联支撑线相加、并联公共斜率认证固定总流最优、零斜率充分性。对二叉树按较小孩子的叶数收费，累计 $\le N\log_2N$，因为每次被收费的叶子所属规模至少翻倍。尚需证明断点表示、恢复和实际操作成本。
- **[M44](proofs/M44_RecursiveFlow.lean#L49)** 对非负容量的两端串并联表达式，递归容量取串联最小、并联求和。每个 $0\le d\le\mathrm{cap}$ 都有递归可行分配。纸笔上在叶子选该边，串联选较小子割，并联取两子割之并，得到同值割。给定表达式时缓存每个子容量，分配和取割共 $O(m)$ 次算术操作。Lean 在此只验证递归流量分配，取割和缓存成本为纸笔论证。
- **[M39](proofs/M39_Threshold.lean)** 对给定环、正长度，$g_C+\lambda\ell_C<0\iff g_C/\ell_C<-\lambda$。已有比率 $\le-\alpha/2$ 的见证时，$\lambda=\alpha/4$ 足够。对带符号环流可先按符号定向，沿正流找环、减去瓶颈、反复分解，长度可加，故至少一个环达到整体比率。这里需要当前权值。
- **[M43](proofs/M43_Tropical.lean#L6)、[M44](proofs/M44_RecursiveFlow.lean#L115)** 若 $D$ 对角为零、满足三角不等式且 $D(v,u)+w'\ge0$，则 $\min(D_{ab},D_{au}+w'+D_{vb})$ 仍满足这些性质。若 $D$ 原本是有限最短路矩阵，单弧降权后可删除非负环，使最短路至多用一次新弧，从而得到更新公式。Johnson 势保持给出负对角的可靠性。增权、不可达、负圈见证恢复和延迟更新另证。

## 5　整数失衡和大容量段

- **[M49 纸笔证明](../paper_predicted_maxflow/deficit.md) · [局部机证](../paper_predicted_maxflow/proofs/M49_Deficit.lean)**　通过静态误差门槛后，整数失衡从 $B$ 降到至多 $(1-3/(8\rho))B$。含辅助弧的欧拉舍入保持该界。精确最大流还需二分和终局割验证。
- **[M50 纸笔证明](../paper_predicted_maxflow/segments.md) · [局部机证](../paper_predicted_maxflow/proofs/M50_Segments.lean)**　若有值 $2K$、小弧总用量至多 $2KL$ 的比较流，则发满 $K/2$ 前，压缩残差图距离 $d\le4L+1$。阻断、分段和路径重放需用文中图论构造。该保证只在 $L$ 小时给出目标内层成本。

## 6　跨长度阻断与分离方向

- **[M51 纸笔证明](../paper_predicted_maxflow/reference.md) · [局部机证](../paper_predicted_maxflow/proofs/M51_Reference.lean)**　设目标为 $K/2$，比较流值 $2K$。阶段距离 $d$ 给出 $\langle\sigma,g-h\rangle\ge dK$，其中 $\sigma$ 按两端标号之差取符号。一次阻断可以只发送环流，未完成时距离仍严格增长。动态树与时间为纸笔分析。
- **[M52 纸笔证明](../paper_predicted_maxflow/interpolation.md) · [局部机证](../paper_predicted_maxflow/proofs/M52_Interpolation.lean)**　若线段上存在偏差 $\le RK$ 的预算，按上述方向二分至多 $O(\log(2M))$ 次即可交付流。多候选的椭球法为条件推导。未给出一般图的候选族。

## 7　不交层、异常约束与跨尺度复用

以下三条的图与算法部分见[完整推导](../paper_predicted_maxflow/layers.md)。

- **[M53 局部机证](../paper_predicted_maxflow/proofs/M53_Layers.lean)**　对距离 $d$，按层取至少 $\lceil d/4\rceil$ 个顶点不交的相邻层对，每对比较流与预算的偏差至少 $K/2$。单个错误顶点至多影响选出的一对。
- **[M54 局部机证](../paper_predicted_maxflow/proofs/M54_Robust.lean)**　删除高正则杠杆值的行后，剩余行在真实参数方向上的负项至多占绝对值总和的四分之一。有限精度中心切实现见 [layers.py](../paper_predicted_maxflow/checks/layers.py)。
- **[M55 局部机证](../paper_predicted_maxflow/proofs/M55_Reuse.lean)**　完整残差的正减反保持原始模板的净额，当前流项消去。按二次幂试探剩余量，每尺度至多七次成功或触发猜测重试。[精确实现](../paper_predicted_maxflow/checks/reuse.py) 以等值割验证答案。

## 8　无模板更新

见[完整推导](projection.md)。约束取自原图割，更新不读取比较流。

- **[M56 局部机证](proofs/M56_Projection.lean)**　盒投影法向和误差势之间的关系、取整损失与单层下降的标量推论。按层约束来自 M53。
- **[M57 局部机证](proofs/M57_Distance.lean)**　双向距离比的有限分母估计和余量。处理不可达点、扫阈值及有理网格为纸笔部分。
- **[M58 局部机证](proofs/M58_Extension.lean)**　用全部跨层弧更新时，未选方向只能降低预算用量。累计移动与容量割的关系需要历轮求和。

## 9　逐段暴露与内点守恒

见[图上证明](serial.md)。

- **[M59 局部机证](proofs/M59_Prefix.lean) · [M60 局部机证](proofs/M60_Serial.lean)**　分别检查前缀增长、距离恒定、串联余量和计数。虚源阻断得到极大免费环流，剩余免费图无环。
- **[M61 局部机证](proofs/M61_Stars.lean)**　两端同选时加倍计费可安全地同时过松弛。实现用内点的预算失衡选方向，能量保证允许与 M58 累计证书相加。串联构造在一次修正后只需一批阻断。

## 10　静态割与几何合并

见[完整推导](lagged.md)。静态族的质量、深度和每次的平方误差预算需要另行满足。

- **[M62](proofs/M62_Averaging.lean) · [M63](proofs/M63_Hidden.lean)**　滞后修正的几何和、双侧越界和四点实例的容量计算。
- **[M64](proofs/M64_Sweep.lean)**　每次有效坐标更新的对偶增量足以支付时钟变化。单边定时器、堆和脏行队列的摊还为纸笔部分。
- **[M65](proofs/M65_Recovery.lean)**　混合需求的末次对称修复、误差预算。构造使用静态层次族，最终独立复核候选。

## 11　倒数响应和散度减半

- **[M66](proofs/M66_Reciprocal.lean) · [M67](proofs/M67_Static.lean)**　[全程计费](harmonic.md) 涵盖更新和读边通知，阶段数与重建时间另证。
- **[M68](proofs/M68_Contraction.lean) · [M69](proofs/M69_Price.lean)**　[固定阶段](contraction.md) 的误差累积可控。逆预算有路径证书，临时上界的价格仍待估计。
- **[M70](proofs/M70_Transport.lean) · [M71](proofs/M71_Tail.lean)**　[单锚弧算法](transport.md) 使用上一轮留下的非负部分做比较。首个锚损超标需要原弧触底后有大额负势差。实际轨迹上的反例见 M73。
- **[M72](proofs/M72_Cut.lean)**　[坏割](skew.md) 的反向质量和全程负势差。只涉及首个超损阶段。[静态接口](static.md) 可调用随机化近似器。
- **[M73](proofs/M73_Masked.lean)**　[三点反例](masked.md) 证明 M70 指定实现可失败。只覆盖单点栈、未合并平行边的版本。

## 12　按路径重叠联合更新

- **[M74](proofs/M74_Kernel.lean) · [M75](proofs/M75_Local.lean)**　[局部检查](local.md) 可以用初始和终止两种宽度修复。实际坐标更新、通知和局部图组成的纸笔推导还需要控制重叠类的累计检查规模。
- **[M76](proofs/M76_Quotient.lean) · [M77](proofs/M77_Boxes.lean)**　[商图](quotient.md) 按当前热行收缩，使用二维区间时钟。总通知数可控，需另计商图检查。
- **[M78](proofs/M78_Reuse.lean)**　[商图复用](reuse.md) 的第二层时钟按剩余时间的对数付费。重建次数和成本仍需控制。
- **[M79](proofs/M79_Influence.lean)**　[筛选](influence.md) 由每行影响最大值之和控制省略行的修正。
- **[M80](proofs/M80_Groups.lean)**　[按共用宽度拆分](groups.md) 后，各自的商图修正能相加，其他分量的影响按旧树行宽支付。
- **[M81](proofs/M81_Crossing.lean) · [M82](proofs/M82_Pairs.lean)**　[成对中路](paired.md) 的端部余量、单点和二点对比及扫描代价。只限制所述调度。
- **[M83](proofs/M83_Forest.lean)**　[生成森林证书](forest.md) 动态判定单个需求能否在给定森林上修复。失败时仍需一般商图检查。

## 13　隐式割

- **[M84](proofs/M84_Deferred.lean) · [M85](proofs/M85_Frontier.lean)**　[按质量下传](circuit.md) 可以在刷新时更换局部表项，保持当前步的势差正确。精确枚举的分界大小仍限制适用范围。
- **[M86](proofs/M86_Prefix.lean) · [M87](proofs/M87_Proxy.lean)**　[动态保留最宽弧](proxy.md) 后只需在旧树加少数改动的直连项。每次改动数已控制，任一时刻的分界大小仍需另证。
- **[M88](proofs/M88_Dense.lean)**　[稠密反例](dense.md) 的间隔和流量算术。只排除给定旧树下分界始终很小的保证。
- **[M89](proofs/M89_Absorb.lean)**　[吸收标签](absorb.md) 可直接修复短层次商图中的残差，覆盖 M88 指定的第二阶段。
- **[M90](proofs/M90_Promotion.lean)**　[终端筛选](promote.md) 用额外标签差吸收商图修正，筛选开销全程可控。商图重建仍开放。
- **[M91](proofs/M91_Batches.lean)**　[分批终端](batches.md) 用前缀吸收界控制重复割宽。整批合并成本已控制，历史边界和批次的当前质量仍需复核。
- **[M92](proofs/M92_Reserve.lean)**　[旧树补足容量](reserve.md) 把批次过期检查分为行残差、缩小损失及历史标签的森林最小值。
- **[M93](proofs/M93_Transfer.lean) · [M94](proofs/M94_Peel.lean) · [M95](proofs/M95_Signed.lean)**　[增长弧上的修正](conflicts.md) 能固定无冲突方向，按相反请求拆分并独立解小流。多对数分量大小是额外条件。
- **[M96](proofs/M96_Stamped.lean)**　[时间戳复用](stamped.md) 用逐弧截断损失控制一份修正跨时刻可覆盖的行。

## 14　有序顶点分裂

- **[M97](../paper_maxflow_single_chain/proofs/M97_Ordered.lean)**　[分层预切分](../paper_maxflow_single_chain/ordered.md) 对每次原始分裂加一笔块搬移费用。下层边编辑只乘多对数。当前为割稀疏器子问题。
- **[M98](../paper_maxflow_single_chain/proofs/M98_Relay.lean)**　[时钟区间界](../paper_maxflow_single_chain/relay.md) 对删线支付一次上游欠量，允许多个输入共享中间结点。
- **[M99](../paper_maxflow_single_chain/proofs/M99_Butterfly.lean)**　[配对平均](../paper_maxflow_single_chain/butterfly.md) 给出割宽和势差传递的同一份稀疏图。[剪枝](../paper_maxflow_single_chain/unit_prune.md) 用整数高度和单位推送。
- **[M100](../paper_maxflow_single_chain/proofs/M100_Escalation.lean)**　[随机升级](../paper_maxflow_single_chain/escalation.md) 以抽样时的条件均值控制自适应请求。一般参数的概率推导见纸笔证明，有限博弈的特例见 M108。
- **[M101](../paper_maxflow_single_chain/tight_tree.md) · [M102](../paper_maxflow_single_chain/shift_dual.md)**　正费用运输的供需和费用扰动、紧树恢复与对偶倍率阶段。
- **[M103](../paper_maxflow_single_chain/rooted.md)**　重心祖先激活限制真实根的改动数，森林割可由两个静态子树实现。
- **[M104](../paper_maxflow_single_chain/single_chain.md)**　单链整合的候选时间证明。待独立审查，完整动态算法未机证。
- **[M105](../paper_maxflow_single_chain/optimized.md)**　商图的压缩残项只要降到窗口大小，给出候选时间的参数优化。
- **[M106](../paper_maxflow_single_chain/diffusion.md)**　随机投影和平均给原图边界下界，单位剪枝把它转成内部扩展率。
- **[M107](../paper_maxflow_single_chain/bfs_tree.md)**　广搜逐档减少幸存边，以整数乘权给出允许次多项式损失的静态树族。
- **[M108](../paper_maxflow_single_chain/proofs/M108_Game.lean)**　当 $a=1$ 且初始和清零安装的 $p_i H_i$ 有统一上界时，有限博弈中越过顶层的概率由初始预算和重置费用控制。
- **[M109](../paper_maxflow_single_chain/proofs/M109_Ledger.lean)**　[时钟欠量](../paper_maxflow_single_chain/ledger.md) 对任意长度的有限换线历史给出区间误差和总发送量界。
- **[M110](../paper_maxflow_single_chain/proofs/M110_Closure.lean)**　[合并审计](../paper_maxflow_single_chain/closure.md) 将有限割基的得分和总变差转移接到任意深度的失败条件。
- **[M111](../paper_maxflow_single_chain/proofs/M111_ClockDepth.lean)**　[端口均分](../paper_maxflow_single_chain/clock_depth.md) 将每道配对网络的出口预算限制为入口加七，给出多层时钟的多对数界。
- **[M112](../paper_maxflow_single_chain/proofs/M112_Grid.lean)**　[固定精度](../paper_maxflow_single_chain/grid.md) 以偶数单位转发、保留余数和逐次舍入的投影重放控制位宽。
- **[M113](../paper_maxflow_single_chain/proofs/M113_Cones.lean)**　[锥形分区](../paper_maxflow_single_chain/cones.md) 在多项式容量比下直接控制基本割负载的加权和，给出 M105 所需的静态矩界。
- **[M114](../paper_maxflow_single_chain/proofs/M114_Windows.lean)**　[窗口总账](../paper_maxflow_single_chain/windows.md) 从各级前缀编辑上界及清零次数推出任意深度的安装总规模。
- **[M115](../paper_maxflow_single_chain/proofs/M115_CubeChain.lean)**　[单点割实例](../paper_maxflow_single_chain/cube_chain.md) 中的谱隙合并、扫描排除、每层放大及多项式增长。
- **[M116](../paper_maxflow_single_chain/proofs/M116_Transfer.lean)**　[固定传递](../paper_maxflow_single_chain/transfer.md) 的双端收费。延后给定点合并关系时，还能跨层放大。
- **[M117](../paper_maxflow_single_chain/proofs/M117_Blocks.lean)**　[时间块](../paper_maxflow_single_chain/blocks.md) 的整数平移与任意无通知区间净变化界。
- **[M118](../paper_maxflow_single_chain/proofs/M118_Lift.lean)**　[森林合并](../paper_maxflow_single_chain/lift.md) 后的连通关系、选中侧与块内加权净差。
- **[M119](../paper_maxflow_single_chain/proofs/M119_Refresh.lean)**　[端点刷新](../paper_maxflow_single_chain/refresh.md) 的时序条件、度数与内部边误差转割界。概率和前缀费用见手稿。
- **[M120](../paper_maxflow_single_chain/proofs/M120_Witness.lean)**　[自适应分裂](../paper_maxflow_single_chain/witness.md) 的局部割界合并、见证分离和修复计费。未给出快速查错算法。
- **[M121](../paper_maxflow_single_chain/proofs/M121_Pack.lean)**　[森林分档](../paper_maxflow_single_chain/pack.md) 的割投影、短描述和代价界，动态列举另有测试。
- **[M122](../paper_maxflow_single_chain/proofs/M122_Snapshot.lean)**　[冻结价格](../paper_maxflow_single_chain/snapshot.md) 的根请求、原像和真实割宽不变性。须同时标记旧根与新根。
- **[M123](../paper_maxflow_single_chain/proofs/M123_Streams.lean)**　[两类更新的总账](../paper_maxflow_single_chain/streams.md) 与末图两倍余量。整合后的时间是待审查的纸笔推论。
- **[M124](../paper_maxflow_single_chain/proofs/M124_Rows.lean)**　[整行抽样](../paper_maxflow_single_chain/rows.md) 的副本上限和体积、刷新扫描与实际编辑费用。
- **[M125](../paper_maxflow_single_chain/proofs/M125_Bank.lean)**　[用原尺度树矩控制越界](../paper_maxflow_single_chain/bank.md) 的条件均值、阈值与有限自适应博弈。
- **[M126](../paper_maxflow_single_chain/proofs/M126_Local.lean)**　[单分量激活](../paper_maxflow_single_chain/local_roots.md) 的两次减半、集合转发及任意深度安装费用。局部性仍为纸笔引理。
- **[M127](../paper_maxflow_single_chain/proofs/M127_Pending.lean)**　[延迟刷新](../paper_maxflow_single_chain/pending.md) 的时间次序、有限过程、联合见证和割误差。
- **[M128](../paper_maxflow_single_chain/proofs/M128_TwoWay.lean)**　[双向剪枝](../paper_maxflow_single_chain/two_way.md) 的跨边收费、回拉和改高的局部势。
- **[M129](../paper_maxflow_single_chain/proofs/M129_Cohorts.lean)**　[单层插入系数](../paper_maxflow_single_chain/cohorts.md) 的固定划分树、样本数及多次重开。层间物理投影仍单独计费。
- **[M130](../paper_maxflow_single_chain/proofs/M130_Anchors.lean)**　[物理锚点](../paper_maxflow_single_chain/anchors.md) 的两个切分边界、前缀换名、重交次数和任意深度的新增身份总量。依赖分量细化与单层插入界。
- **[M131](../paper_maxflow_single_chain/proofs/M131_Triangles.lean)**　[串联三角形](../paper_maxflow_single_chain/triangles.md) 的切边次序、乘权行界合并与末图损失。具体选树能否产生这些树仍需另证。
- **[M132](../paper_maxflow_single_chain/proofs/M132_Pins.lean)**　[输入点单独移动](../paper_maxflow_single_chain/pins.md) 的势差、请求计数和三角形报价。扩展节点的空分量管理待审查。
- **[M133](../paper_maxflow_single_chain/proofs/M133_Cross.lean)**　[辅助树跨边筛选](../paper_maxflow_single_chain/cross.md) 的相对桶、跨边端点请求数和保留边零漂移。没有证明少量参考树总能给出候选。
- **[M134](../paper_maxflow_single_chain/proofs/M134_Parallel.lean)**　[并联三角形](../paper_maxflow_single_chain/parallel.md) 的主链与支链负载、未切分支数、少跨边割损失和规模指数。
- **[M135](../paper_maxflow_single_chain/proofs/M135_FirstHop.lean)**　[首跳性质](../paper_maxflow_single_chain/firsthop.md) 的乘权预算、绕行严格性与主链价格。以源点为根，限于两类初装输入。
- **[M136](../paper_maxflow_single_chain/proofs/M136_Frozen.lean)**　[静态样本退点](../paper_maxflow_single_chain/frozen.md) 任意退点次序的三角和、强制退出、剪枝费用吸收和误差合并。静态抽样和图操作另证。
- **[M137](../paper_maxflow_single_chain/proofs/M137_Attempt.lean)**　[单次尝试](../paper_maxflow_single_chain/attempt.md) 的有限历史计费、首错截停、超时概率、隔离并列及重试期望。上游图算法到这些前提仍须纸笔推导。
- **[M138](../paper_maxflow_single_chain/proofs/M138_CutGraph.lean)**　[合并图](../paper_maxflow_single_chain/cut_graph.md) 的割宽和无候选不等式。跨层森林的物理解释及等价判据另证。
- **[M139](../paper_maxflow_single_chain/proofs/M139_Deadline.lean)**　[有限时限](../paper_maxflow_single_chain/deadline.md) 的失败率、几何预算和尾项。显式指数和原图后备算法另证。
- **[M140](../paper_maxflow_single_chain/proofs/M140_Fan.lean)**　[分层双星](../paper_maxflow_single_chain/fan.md) 的长度、锥半径、乘权、窗口及跨边预算。只排除任意外部请求历史的逐状态保证。
- **[M141](../paper_maxflow_single_chain/proofs/M141_Components.lean)**　[分量查询与重叶](../paper_maxflow_single_chain/components.md) 的度数、漂移、请求和报价。辅助点与游程合并另证。
- **[M142](../paper_maxflow_single_chain/proofs/M142_Rank.lean)**　[近紧边集](../paper_maxflow_single_chain/rank.md) 的弦误差、缓存门槛、概率计数和收缩限制。独立性和图论解释另证。
- **[M143](../paper_maxflow_single_chain/proofs/M143_Slack.lean)**　[松弛恢复](../paper_maxflow_single_chain/slack.md) 的树路总误差、倍率预算、分类和隔离区间。图上支撑和概率解释另证。
- **[M144](../paper_maxflow_single_chain/proofs/M144_Coarea.lean)**　由有限阈值分解证明任意实向量的总变差和对偶比较，见[跨模块证明](../paper_maxflow_single_chain/chain_proof.md)。
- **[M145](../paper_maxflow_single_chain/proofs/M145_Forest.lean)**　父指针展开、当前森林侧的宽度与得分。给定受保护的安装快照。
- **[M146](../paper_maxflow_single_chain/proofs/M146_Quiet.lean)**　由梯度与逐割条件推出远阶段失败判据，由显式图的逐边均价推出条件矩。
- **[M147](../paper_maxflow_single_chain/proofs/M147_Stage.lean)**　从有限抽轮分布和后缀升级递归推出整阶段的未扣费越界概率上界。需要逐历史的事件数上限。
- **[M148](../paper_maxflow_single_chain/proofs/M148_Weights.lean)**　由乘权上下更新、截断行界和轮数推出均匀抽轮的逐边价格界。
- **[M149](../paper_maxflow_single_chain/proofs/M149_Prices.lean)**　给定两个基本割的表示及价格顺序，构造冻结价格快照。
- **[M150](../paper_maxflow_single_chain/proofs/M150_Trial.lean)**　由入口混合、首错覆盖与条件总账推出重试概率、期望工作及单档单次失败率。
- **[M151](../paper_maxflow_single_chain/proofs/M151_Moments.lean)**　[静态分解](../paper_maxflow_single_chain/moments.md) 的自适应选行四阶矩界、精确与舍入分支和期望下降。投影矩展开及图谱界另证。
- **[M152](../paper_maxflow_single_chain/proofs/M152_Flat.lean)**　[单缓冲表](../paper_maxflow_single_chain/flat.md) 的退回量、缓冲余量、全建次数、扫描与输出编辑。需要每段块寿命的剪枝账目。
- **[M153](../paper_maxflow_single_chain/proofs/M153_FlatChain.lean)**　[跨层扫描总量](../paper_maxflow_single_chain/flat.md) 在给定换根和请求界时，额外扫描因子只在逐层工作中出现。
- **[M154](../paper_maxflow_single_chain/proofs/M154_Boundary.lean)**　[首次切边](../paper_maxflow_single_chain/boundary.md) 记录在同名边复用时仍精确，用一个旧锚点恢复全部分量净变化。
- **[M155](../paper_maxflow_single_chain/proofs/M155_Marks.lean)**　异色代表见证与队列覆盖。给定合法分量查询，输出恰为全部异色原弧，另证探测次数。
- **[M156](../paper_maxflow_single_chain/proofs/M156_Reports.lean)**　共享偏移的边际均匀性足够给出整块期望报告数，接入 M137 的单次抽样账目。
- **[M157](../paper_maxflow_single_chain/proofs/M157_Readout.lean)**　由未报告推出单块静默，以两棵半区时间树证明任意区间的净变化界。
- **[M158](../paper_maxflow_single_chain/proofs/M158_Cache.lean)**　由无通知及单位换算推出 M102 的缓存精度，由改缓存门槛推出两次实际安装间的必要变化。
- **[M159](../paper_maxflow_single_chain/proofs/M159_Windows.lean)**　由步数帽、全读和每层块结束规则构造整次报告总账，计入自适应分支和中途停止。
- **[M160](../paper_maxflow_single_chain/proofs/M160_Ranked.lean)**　[质量分档选树](../paper_maxflow_single_chain/ranked.md) 的逐档面积、宽度总和、按质量下降付费及递归行界，依赖 M113 的图距离和拼接性质。
- **[M161](../paper_maxflow_single_chain/proofs/M161_Routes.lean)**　[基本割与截断行](../paper_maxflow_single_chain/ranked.md) 从树上行走和基本割在树边上的取值，得到例外数、行界及 M148 的乘权轮次接口。

- **[M162](../paper_maxflow_single_chain/proofs/M162_Paths.lean)**　[两割表示](../paper_maxflow_single_chain/paths.md) 从保留边方向和根处相等推出带符号梯度和 M149 的价格见证。
- **[M163](../paper_maxflow_single_chain/proofs/M163_Spine.lean)**　根路径并扩展保持形状，未分叉段上各边的静态子树包含同一组根。
- **[M164](../paper_maxflow_single_chain/proofs/M164_Selector.lean)**　两个静态极值判断是否有正余量，另证投影不变和拆分守恒。
- **[M165](../paper_maxflow_single_chain/proofs/M165_Coins.lean)**　[退点抽样](../paper_maxflow_single_chain/targets.md) 的独立有限乘积分布、单币和整体指数矩、偏差尾界。
- **[M166](../paper_maxflow_single_chain/proofs/M166_Targets.lean)**　首次触边的系数平方和、单个带符号退点序列的失败率。
- **[M167](../paper_maxflow_single_chain/proofs/M167_Orders.lean)**　合并所有长度、顶点及符号的失败概率。
- **[M168](../paper_maxflow_single_chain/proofs/M168_Departures.lean)**　首个端点与当前度数误差对应，限制事后选取的超限点数并构造 M152 寿命记录。
- **[M169](../paper_maxflow_single_chain/proofs/M169_Interior.lean)**　由触边一次计数得到内部边误差，在稳定行和扩展前提下得到相对割精度。
- **[M170](../paper_maxflow_single_chain/proofs/M170_Projection.lean)**　[增量投影](../paper_maxflow_single_chain/flat.md) 从两次换根减半和输入寿命得到关联项工作、可见边编辑及 M153 的换根系数。
- **[M171](../paper_maxflow_single_chain/proofs/M171_Certificate.lean)**　[原图流割证书](../paper_maxflow_single_chain/read_cut.md) 从进入容量的供给等式恢复散度，以任意源汇割证明等值流最优。
- **[M172](../paper_maxflow_single_chain/proofs/M172_Threshold.lean)**　找到空的半开区间，利用残量势差证明满回边和普通阈值两种情况下的最小割结论。
- **[M173](../paper_maxflow_single_chain/proofs/M173_ReadCut.lean)**　达到倍率和误差门槛后界定正支撑松弛，给出只依赖原点势的取割条件。
- **[M174](../paper_maxflow_single_chain/proofs/M174_Heights.lean)**　[只存点高的剪枝](../paper_maxflow_single_chain/heights.md) 截断斜率的变分式、非负势和单行整度下降。
- **[M175](../paper_maxflow_single_chain/proofs/M175_Bands.lean)**　连续高度带的倍增、提前剪枝判据和边界短缺。
- **[M176](../paper_maxflow_single_chain/proofs/M176_HeightCut.lean)**　多重图余量抵消、端口总量、稳定割和薄带剪枝界。
- **[M177](../paper_maxflow_single_chain/proofs/M177_HeightTrace.lean)**　删边、升降和剪枝历史的两个前缀预算及局部操作接口。
- **[M178](../paper_maxflow_single_chain/proofs/M178_BlockBill.lean)**　把剪枝前缀接入 M168 退点寿命及 M106 外端口修剪。
- **[M179](../paper_maxflow_single_chain/proofs/M179_EarlyBuffer.lean)**　[提前刷新](../paper_maxflow_single_chain/flat.md) 单缓冲提前刷新时的静态重建量和输出寿命数。
- **[M180](../paper_maxflow_single_chain/proofs/M180_Signs.lean)**　[独立投影](../paper_maxflow_single_chain/checkpoints.md) 有限符号向量的翻转对合、二阶和四阶矩。
- **[M181](../paper_maxflow_single_chain/proofs/M181_Probe.lean)**　居中行的平方投影、安静事件及大势时的检出概率。
- **[M182](../paper_maxflow_single_chain/proofs/M182_Checkpoints.lean)**　多次独立检查、各检查点的几何预算及末轮风险合并。
- **[M183](../paper_maxflow_single_chain/proofs/M183_Terminal.lean)**　[末图测试](../paper_maxflow_single_chain/terminal.md) 需求推前与流散度的伴随式、运输证书到 M146 末端条件及违反割。
- **[M184](../paper_maxflow_single_chain/proofs/M184_Layers.lean)**　反向残量弧、最短路层数单调及同向再次饱和的次数。
- **[M185](../paper_maxflow_single_chain/proofs/M185_Expansion.lean)**　带取整的等参数剪枝保留原扩展率的八分之三。
- **[M186](../paper_maxflow_single_chain/proofs/M186_Changes.lean)**　[执行前缀与总账](../paper_maxflow_single_chain/prefix_work.md) 从逐弧真实响应、上次安装和截断倒数运动量推出任意前缀最多 32 倍步数的改缓存次数。
- **[M187](../paper_maxflow_single_chain/proofs/M187_Tickets.lean)**　从旧点与新点分流的批记录、全读、祖先安装和自建计数帽推出窗口和安装不等式。
- **[M188](../paper_maxflow_single_chain/proofs/M188_PrefixWork.lean)**　顶层读写预算、安装总量与单缓冲全链工作，覆盖空链及只执行一部分的窗口。
- **[M189](../paper_maxflow_single_chain/proofs/M189_Stopping.lean)**　分项工作单价、首错与硬时限，结合 M159 和 M150 得到单次重试及期望工作界。
- **[M190](../paper_maxflow_single_chain/proofs/M190_AdaptiveRound.lean)**　由有限符号投影和逐次分支证书证明自适应精确平均与移出的单轮期望下降。
- **[M191](../paper_maxflow_single_chain/proofs/M191_DiffusionRisk.lean)**　静态结点的条件分支树、独立检查、末轮指数衰减与单结点错误预算。
- **[M192](../paper_maxflow_single_chain/proofs/M192_StaticCalls.lean)**　按开块历史合并分解结点与带符号顺序事件的错误预算，允许自适应调用和中途停止。
- **[M193](../paper_maxflow_single_chain/proofs/M193_Combined.lean)**　代入静态规模、硬时限和阶段误差，连接 M189 与 M192 的条件单次定理。
- **[M194](../paper_maxflow_single_chain/proofs/M194_Lazy.lean)**　由多重图端口上界与同时平均公式证明列和守恒、平方下降及投影平均能量界。
- **[M195](../paper_maxflow_single_chain/proofs/M195_Decision.lean)**　移出后的重新中心化，用真实图平均或扫描证书构造 M190 的单轮记录。
- **[M196](../paper_maxflow_single_chain/proofs/M196_Size.lean)**　较小末图门槛下的窗口、缓冲和收缩条件，末图工作及单缓冲主指数系数的平衡。
- **[M197](../paper_maxflow_single_chain/proofs/M197_Levels.lean)**　按相邻水平剥离变差，给出有限有重值的扫描证书。
- **[M198](../paper_maxflow_single_chain/proofs/M198_Capture.lean)**　截断平方的逐边界，低能量和较重一侧推出合格水平及捕获量。
- **[M199](../paper_maxflow_single_chain/proofs/M199_SweepCut.lean)**　用平移后的平方和控制割大小，最小合格阈值满足完整移出条件。
- **[M200](../paper_maxflow_single_chain/proofs/M200_Projected.lean)**　把实际符号投影、正负侧选择与并集掩码接到 M195 的移出分支。
- **[M201](../paper_maxflow_single_chain/proofs/M201_Kernel.lean)**　[静态分解证明](../paper_maxflow_single_chain/static_node.md) 由度数和端口和证明同步平均的区间保持、线性及逐割流出界。
- **[M202](../paper_maxflow_single_chain/proofs/M202_Replay.lean)**　按每轮真实活点集诱导子图，重放任意平均历史并累计割的净流出量。
- **[M203](../paper_maxflow_single_chain/proofs/M203_Centered.lean)**　中心化和线性组合交换，重放符号等式与子矩阵方差界。
- **[M204](../paper_maxflow_single_chain/proofs/M204_EscapeMass.lean)**　由真实平均历史的低势推出含已移出点边界的原图割下界。
- **[M205](../paper_maxflow_single_chain/proofs/M205_OuterPorts.lean)**　按原始多重边构造剪后子图，计算丢失端口和内外割分解。
- **[M206](../paper_maxflow_single_chain/proofs/M206_CoreExpansion.lean)**　给定静止点高，直接从低势推出最终输出块的扩展率以及反向错误条件。
- **[M207](../paper_maxflow_single_chain/proofs/M207_ActiveRows.lean)**　诱导图平均与中心化交换，移出后重新中心化及势单调。
- **[M208](../paper_maxflow_single_chain/proofs/M208_Evolve.lean)**　从历史、活点和实际符号确定两分支的状态转移，构造 M190 单轮记录。
- **[M209](../paper_maxflow_single_chain/proofs/M209_NodeLaw.lean)**　静态结点的递归错误概率定义、低势排错、检查概率和初始势。
- **[M210](../paper_maxflow_single_chain/proofs/M210_NodeBound.lean)**　从图上的递归概率构造 M191 风险上界与 M192 收费记录，保留拒绝分支。
- **[M211](../paper_maxflow_single_chain/proofs/M211_CutChange.lean)**　逐边证明移出集合前后的边界变化，单轮保留量和累计割宽。
- **[M212](../paper_maxflow_single_chain/proofs/M212_Trims.lean)**　从实际剪掉的高度带序列推出外边界不增与留存过半，无需初图扩展。
- **[M213](../paper_maxflow_single_chain/proofs/M213_Split.lean)**　可达活点集的边界和大小不变量，分割与修剪两类递归的收费。
- **[M214](../paper_maxflow_single_chain/proofs/M214_Recursion.lean)**　通过较小侧计费界定递归树总切边与结点规模和。
- **[M215](../paper_maxflow_single_chain/proofs/M215_StaticNode.lean)**　代入精确版参数得到单结点错误界，连接分割和输出两类递归。

## [分区记录与森林安装](../paper_maxflow_single_chain/tree_record.md)

- **[M216](../paper_maxflow_single_chain/proofs/M216_ParentCuts.lean)**　从森林父指针和原边编号推出基本割指示函数在各树边上的精确取值。
- **[M217](../paper_maxflow_single_chain/proofs/M217_Star.lean)**　分区前的关联质量、分区后内部质量和按最早端点支付的割宽。
- **[M218](../paper_maxflow_single_chain/proofs/M218_Predecessors.lean)**　从带顺序的锥前驱与子图可行距离推出半径收缩，允许零长约化弧。
- **[M219](../paper_maxflow_single_chain/proofs/M219_Stitch.lean)**　用真实桥边和子树行走拼出逐点路径及经过中心的两端行走。
- **[M220](../paper_maxflow_single_chain/proofs/M220_FirstSplit.lean)**　每条原边在首次分开的结点付费，未分开的边沿唯一子问题递归。
- **[M221](../paper_maxflow_single_chain/proofs/M221_PartitionRow.lean)**　递归构造 M161 所需的树上行走，证明全行费用上界。
- **[M222](../paper_maxflow_single_chain/proofs/M222_RootScale.lean)**　由紧前驱的顺序、容量比与点数推出初始半径和深度余量。
- **[M223](../paper_maxflow_single_chain/proofs/M223_BallPrefix.lean)**　中心球内的前驱记录与剩余图上桥的存在条件。
- **[M224](../paper_maxflow_single_chain/proofs/M224_Intervals.lean)**　用端点入球时刻证明中心面积和任意一档的末球面积上界。
- **[M225](../paper_maxflow_single_chain/proofs/M225_RankedStop.lean)**　用有限刻度上的分组宽度推出中心和锥各有合格的停止刻度。
- **[M226](../paper_maxflow_single_chain/proofs/M226_Bins.lean)**　按整数对数给质量档分组并推出实际的分档停止式。
- **[M227](../paper_maxflow_single_chain/proofs/M227_ConeRecord.lean)**　从各结点的前驱、分区、桥、停止比较和质量档生成递归行记录。
- **[M228](../paper_maxflow_single_chain/proofs/M228_CertifiedRow.lean)**　从根记录推出基本割负载、截断行界和例外数上界。
- **[M229](../paper_maxflow_single_chain/proofs/M229_FamilyBill.lean)**　从逐轮记录和向上取整更新推出保留边的均匀抽样期望费用。
- **[M230](../paper_maxflow_single_chain/proofs/M230_Postorder.lean)**　由最近公共祖先的子树判据和后序差分等式推出基本割负载。
- **[M231](../paper_maxflow_single_chain/proofs/M231_Install.lean)**　把重定根后森林的安装费用按边重排，构造 M147 的抽轮步骤，另覆盖空边表。
- **[M232](../paper_maxflow_single_chain/proofs/M232_Drift.lean)**　按同一原边编号比较删边、换根与单边势差变化前后的森林总变差。
- **[M233](../paper_maxflow_single_chain/proofs/M233_StableLayer.lean)**　从真实改动保护、静态路径极值与势差历史构造 M146 的一层前缀。
- **[M234](../paper_maxflow_single_chain/proofs/M234_OneCut.lean)**　从局部子树割及层内恒定的移势得到单边漂移，按日期合并各层预算。

## [单棵随机执行树](../paper_maxflow_single_chain/execution.md)

- **[M235](../paper_maxflow_single_chain/proofs/M235_Credit.lean)**　升级硬币两侧的费用恒等式、自建分支的条件均价与逐个中间状态的非负性。
- **[M236](../paper_maxflow_single_chain/proofs/M236_Reserve.lean)**　按尚待恢复的层数预留费用，逐步支付升级、抽轮、恢复、超窗和越界。
- **[M237](../paper_maxflow_single_chain/proofs/M237_Fresh.lean)**　从分档树族和实际保留森林推出自建均价，核对初始硬币与计数翻倍。
- **[M238](../paper_maxflow_single_chain/proofs/M238_Phase.lean)**　阶段开始、普通重装、无候选、强制升级和结束等确定性转移的局部费用界。
- **[M239](../paper_maxflow_single_chain/proofs/M239_Accounts.lean)**　在同一状态中记录阶段、静态调用、剩余步、各层时间块和报告数。
- **[M240](../paper_maxflow_single_chain/proofs/M240_LocalDraw.lean)**　升级、自建、静态出错及时间块平移的四种条件期望不等式。
- **[M241](../paper_maxflow_single_chain/proofs/M241_Experiment.lean)**　从首错前工作和末端覆盖给同一叶的工作量与超时重试联合定价。
- **[M242](../paper_maxflow_single_chain/proofs/M242_Execution.lean)**　在单一执行树上按事件归纳，同时控制工作量与重试，无需分别给出边际历史。
- **[M243](../paper_maxflow_single_chain/proofs/M243_Fibers.lean)**　用单坐标交换给有限均匀扰动的坏集合计数。
- **[M244](../paper_maxflow_single_chain/proofs/M244_Isolation.lean)**　对每条弧固定其余费用，证明正用与不用并列至多对应一个费用值。
- **[M245](../paper_maxflow_single_chain/proofs/M245_TransportTie.lean)**　在非负实数转运可行域沿等价方向走至零坐标，推出隔离后的最优解至多一个。
- **[M246](../paper_maxflow_single_chain/proofs/M246_OneTree.lean)**　在统一扰动空间上平均同一执行树的工作与重试，允许后续历史依赖完整扰动。
- **[M247](../paper_maxflow_single_chain/proofs/M247_SingleTrial.lean)**　代入显式时限与错误预算，推出统一执行记录下单次尝试的期望工作和重试界。
- **[M248](../paper_maxflow_single_chain/proofs/M248_Cutoff.lean)**　对同一叶上的拒绝和外部中断联合计费，足够长的单档失败率至多八分之三。
- **[M249](../paper_maxflow_single_chain/proofs/M249_FlatLaw.lean)**　有限分布按依赖分支展平，保留不同索引与不同后继。
- **[M250](../paper_maxflow_single_chain/proofs/M250_Used.lean)**　仅给实际使用的坏结果记错，从独立边币构造静态块的执行分支。
- **[M251](../paper_maxflow_single_chain/proofs/M251_ProbeLaw.lean)**　由完整独立符号向量构造检查分布及接受和拒绝两项期望。
- **[M252](../paper_maxflow_single_chain/proofs/M252_NodeTape.lean)**　从图上平均历史和停止规则生成有限结点分布，证明坏结果均值等于 M209 风险。
- **[M253](../paper_maxflow_single_chain/proofs/M253_NodeCall.lean)**　将分解结点的实际符号分布按显式参数接入同一执行树。

## [正常结束与整数转运](../paper_maxflow_single_chain/recovery.md)

- **[M254](../paper_maxflow_single_chain/proofs/M254_SpanCut.lean)**　从唯一最优性排除支撑内的非零环流，用删边后能实现的散度定义基本割。
- **[M255](../paper_maxflow_single_chain/proofs/M255_CutBasis.lean)**　由非空真子集失衡推出连通性，按基本割构造任意零和供需的树流和任意费用的树势。
- **[M256](../paper_maxflow_single_chain/proofs/M256_Exchange.lean)**　由基本割构造单位环流，推出无并列条件下整数费用的非树边间隔。
- **[M257](../paper_maxflow_single_chain/proofs/M257_Scan.lean)**　由末倍率误差与违反量直接识别最优支撑，使用 M244 同一个并列事件。
- **[M258](../paper_maxflow_single_chain/proofs/M258_Prior.lean)**　用全部弧数界定扰动对每个基本环的影响，推出原费用的对偶可行性和最优性。
- **[M259](../paper_maxflow_single_chain/proofs/M259_Demand.lean)**　从中心供需扰动恢复原供需，推出正树边流量下界和还原后非负整数性。
- **[M260](../paper_maxflow_single_chain/proofs/M260_Decode.lean)**　由实际扰动和末轮松弛推出扫描边集上原供需解的唯一性、整数性和全局最优性。
- **[M261](../paper_maxflow_single_chain/proofs/M261_Endpoint.lean)**　从末阶段目标、对数和与负松弛界导出恢复预算，另证阶段步数帽的算术。
- **[M262](../paper_maxflow_single_chain/proofs/M262_Normal.lean)**　将未超时的拒绝归因于转运解码失败时，推出 M247 的正常叶证明。

## [单缓冲与跨层计费](../paper_maxflow_single_chain/table_work.md)

- **[M263](../paper_maxflow_single_chain/proofs/M263_EditSet.lean)**　按投影前后可见编号计算撤添费用，用单值归属限制外删，用净差守恒限制发布数。
- **[M264](../paper_maxflow_single_chain/proofs/M264_Publication.lean)**　对保留旧表和刷新整表两种集合转移构造 M152 的缓冲前缀。
- **[M265](../paper_maxflow_single_chain/proofs/M265_TableLog.lean)**　由逐批通知和释放记录构造单次森林安装的 Install，推出发布和扫描费用。
- **[M266](../paper_maxflow_single_chain/proofs/M266_Epoch.lean)**　从输入编号的存活区间和两次换根减半推出每次安装的投影编辑和探访量。
- **[M267](../paper_maxflow_single_chain/proofs/M267_Channel.lean)**　由父子批次的单射与前后编号匹配，证明接收的全部编辑可由父层净发布支付。
- **[M268](../paper_maxflow_single_chain/proofs/M268_RowCost.lean)**　合并每层所有安装的实际投影、传出、探访和扫描记录，构造 M153 的 Layer。
- **[M269](../paper_maxflow_single_chain/proofs/M269_Stack.lean)**　用相邻层发布映射和 M187 窗口记录构造 M188 的 Plan，额外覆盖换根端口探访。
- **[M270](../paper_maxflow_single_chain/proofs/M270_PortCounts.lean)**　按退出点的固定关联行计外删、清行和释放，预算退点按两个端口计费。
- **[M271](../paper_maxflow_single_chain/proofs/M271_BlockLog.lean)**　把静态误差、清行顺序、实际删除集合和点高轨迹接到块的退出与扫描总界。
- **[M272](../paper_maxflow_single_chain/proofs/M272_Ownership.lean)**　按时间和边编号匹配块的外删与退回，用双射导出 M265 的块账及整表剪枝费用。
- **[M273](../paper_maxflow_single_chain/proofs/M273_TableWork.lean)**　从每份块记录推出整链剪枝、投影、扫描费用，额外单价只乘一次。
- **[M274](../paper_maxflow_single_chain/proofs/M274_TopFeed.lean)**　把顶层输入寿命的撤旧添新分别单射到当次真实缓存修改。
- **[M275](../paper_maxflow_single_chain/proofs/M275_Transmit.lean)**　从顶层映射、跨层发布、窗口、实际块及原子单价构造 M189 的 Charges。
- **[M276](../paper_maxflow_single_chain/proofs/M276_NormalBill.lean)**　给定时限、分类与单价，将逐批表账和 M262 的转运恢复接到同一个正常叶。
- **[M277](../paper_maxflow_single_chain/proofs/M277_SampleCap.lean)**　从全顺序好事件的单点行及实际独立币导出样本大小，单独核算全保留档。
- **[M278](../paper_maxflow_single_chain/proofs/M278_TableCap.lean)**　由每轮副本与直接边数推导单缓冲容量的显式充分条件及稳定图规模。
- **[M279](../paper_maxflow_single_chain/proofs/M279_WeightBands.lean)**　从稳定单点割、初始权重下界和二次幂重采样推导与深度无关的权重档数。
- **[M280](../paper_maxflow_single_chain/proofs/M280_Packing.lean)**　从档内减半和副本总量给出每次全建的轮数、静态表容量与根数上界。

## [端到端审查 · 截断对数](../paper_maxflow_single_chain/end_to_end.md)

- **[M281](../paper_maxflow_single_chain/proofs/M281_Tangent.lean)**　由截断对数的切线确定单弧增益，跨截断点时仍给出二次损失上界。
- **[M282](../paper_maxflow_single_chain/proofs/M282_StepGain.lean)**　从每条弧的实际松弛变化、缓存误差、总运动量和通过的得分推出一步势增益。
