# 可复用的子定理

[路线图](README.md) · [逐条声明](index.md)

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

- **[M49 纸笔证明](deficit.md) · [局部机证](proofs/M49_Deficit.lean)**　通过静态误差门槛后，整数失衡从 $B$ 降到至多 $(1-3/(8\rho))B$。含辅助弧的欧拉舍入保持该界。精确最大流还需二分和终局割验证。
- **[M50 纸笔证明](segments.md) · [局部机证](proofs/M50_Segments.lean)**　若有值 $2K$、小弧总用量至多 $2KL$ 的比较流，则发满 $K/2$ 前，压缩残差图距离 $d\le4L+1$。阻断、分段和路径重放需用文中图论构造。该保证只在 $L$ 小时给出目标内层成本。

## 6　跨长度阻断与分离方向

- **[M51 纸笔证明](reference.md) · [局部机证](proofs/M51_Reference.lean)**　设目标为 $K/2$，比较流值 $2K$。阶段距离 $d$ 给出 $\langle\sigma,g-h\rangle\ge dK$，其中 $\sigma$ 按两端标号之差取符号。一次阻断可以只发送环流，未完成时距离仍严格增长。动态树与时间为纸笔分析。
- **[M52 纸笔证明](interpolation.md) · [局部机证](proofs/M52_Interpolation.lean)**　若线段上存在偏差 $\le RK$ 的预算，按上述方向二分至多 $O(\log(2M))$ 次即可交付流。多候选的椭球法为条件推导。未给出一般图的候选族。

## 7　不交层、异常约束与跨尺度复用

以下三条的图与算法部分见[完整推导](layers.md)。

- **[M53 局部机证](proofs/M53_Layers.lean)**　对距离 $d$，按层取至少 $\lceil d/4\rceil$ 个顶点不交的相邻层对，每对比较流与预算的偏差至少 $K/2$。单个错误顶点至多影响选出的一对。
- **[M54 局部机证](proofs/M54_Robust.lean)**　删除高正则杠杆值的行后，剩余行在真实参数方向上的负项至多占绝对值总和的四分之一。有限精度中心切实现见 [layers.py](checks/layers.py)。
- **[M55 局部机证](proofs/M55_Reuse.lean)**　完整残差的正减反保持原始模板的净额，当前流项消去。按二次幂试探剩余量，每尺度至多七次成功或触发猜测重试。[精确实现](checks/reuse.py) 以等值割验证答案。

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

- **[M97](proofs/M97_Ordered.lean)**　[分层预切分](ordered.md) 对每次原始分裂加一笔块搬移费用。下层边编辑只乘多对数。当前为割稀疏器子问题。
- **[M98](proofs/M98_Relay.lean)**　[时钟区间界](relay.md) 对删线支付一次上游欠量，允许多个输入共享中间结点。
- **[M99](proofs/M99_Butterfly.lean)**　[配对平均](butterfly.md) 给出割宽和势差传递的同一份稀疏图。[剪枝](unit_prune.md) 用整数高度和单位推送。
- **[M100](proofs/M100_Escalation.lean)**　[随机升级](escalation.md) 以抽样时的条件均值控制自适应请求。一般参数的概率推导见纸笔证明，有限博弈的特例见 M108。
- **[M101](tight_tree.md) · [M102](shift_dual.md)**　正费用运输的供需和费用扰动、紧树恢复与对偶倍率阶段。
- **[M103](rooted.md)**　重心祖先激活限制真实根的改动数，森林割可由两个静态子树实现。
- **[M104](single_chain.md)**　单链整合的候选时间证明。待独立审查，完整动态算法未机证。
- **[M105](optimized.md)**　商图的压缩残项只要降到窗口大小，给出候选时间的参数优化。
- **[M106](diffusion.md)**　随机投影和平均给原图边界下界，单位剪枝把它转成内部扩展率。
- **[M107](bfs_tree.md)**　广搜逐档减少幸存边，以整数乘权给出允许次多项式损失的静态树族。
- **[M108](proofs/M108_Game.lean)**　当 $a=1$ 且初始和清零安装的 $p_i H_i$ 有统一上界时，有限博弈中越过顶层的概率由初始预算和重置费用控制。
