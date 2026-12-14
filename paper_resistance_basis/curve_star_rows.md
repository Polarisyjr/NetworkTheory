# 只从选中的消元点出发，把每列支撑降到误差平方倒数

[原来的外端点抽样](curve_sparse_pivots.md) · [有向消元](../research_polylog_maxflow/curve_feedback.md) · [精度分配与剩余需求](curve_star_tail.md) · [程序](checks/curve_star_rows.py) · [记录](evidence/curve_star_rows.txt)

**候选定理，待独立复核与查重。** 上一版先抽外端点，再在这些点上构造稀疏 Schur 补，两次都付了精度平方倒数。这里直接处理一批消元点对应的边。入口只给这一批较大的权重，出口仍用全体边界。先保留入口和出口两份点，最后才合并同名点。

## 1　结论

沿用[稀疏消元列](curve_sparse_pivots.md)固定层版本。$L$ 为连通正电导图的拉普拉斯，$R_{vw}$ 是有效电阻。$P$ 表示规模对数、电导位宽、精度位数和失败率倒数的对数的多项式，$P_\epsilon$ 还允许依赖 $1/\epsilon$ 的多项式。取 $0<\epsilon\le1/2$。用 $(m+n)P_\epsilon$ 工作，以高概率构造 $n-1$ 个平衡列 $\widehat Y_v$，每列只有消元点是正项，满足
$$
\begin{split}
 &\|L^{\dagger/2}(\widehat Y-Y)\|\le\epsilon,\qquad
 |\operatorname{supp}\widehat Y_v|\le P/\epsilon^2,\\
 &\widehat Y_v=s_v\sum_{w\ne v}a_{vw}(e_v-e_w),\qquad
        a_{vw}\ge0,\qquad \sum_w a_{vw}R_{vw}\le P,\\
 &\sum_{v,w}a_{vw}(e_v-e_w)(e_v-e_w)^\top\preceq P L,\qquad
                 s_v^2\sum_w a_{vw}\le2 .                         \tag{1}
\end{split}
$$
$Y=LW$ 是指定的精确调和消元列，$s_v$ 是上一版的固定二进缩放。这里没有重选消元顺序。给每列的各条边独立编号，以 $a_{vw}$ 为电导，定义辅助图 $H$。其归一化散度记为 $F_H$。于是 $\widehat Y=F_H V$，$V$ 的第 $v$ 列在这些编号写 $s_v\sqrt{a_{vw}}$，$\|V\|\le\sqrt2$。

本页使用[有向消元第 2 至 5 节](../research_polylog_maxflow/curve_feedback.md)的构造，尤其需要保留两边的方差因子。单纯使用该稿第 1 节的归一化加性误差不够。若只需原来的四次方支撑上界，可继续用不依赖有向消元的版本。

## 2　保留两份边界

固定一层边界 $A$，精确 Schur 补 $S$ 的非对角电导记为 $c_{vw}$。本批消元点 $D\subseteq A$，$k=|D|$。由[分层保证](curve_resistance_basis.md)，
$$
      \sum_{w\ne v}c_{vw}R_{vw}\le P\quad (v\in D).
$$
令 $B_{vw}=c_{vw}$ 对 $v\in D,w\in A,w\ne v$，其余为零。对左右测试 $x,y$ 定义
$$
      \mathcal B(x,y)=\sum_{vw}B_{vw}(x_v-y_w)^2 .
$$
实际游走给出一个含自返质量的矩阵 $K$。记原图邻接矩阵为 $C$，$I$ 为非边界点，$d^0$ 为原图度。则
$$
             K=C_{AA}+C_{AI}L_{II}^{-1}C_{IA}.
$$
它的行列和为 $d^0_A$，非对角恰为 $c_{vw}$。先设 $I$ 非空。给 $D$ 中的行权重一，其他行权重 $\beta>0$，记为 $b$。$\beta$ 是很小的二次幂。取 $z=L_{II}^{-1}C_{IA}b$。给有向消元的四个块依次为
$$
       \operatorname{diag}(b)C_{AA},\quad
       \operatorname{diag}(b)C_{AI},\quad
       \operatorname{diag}(z)C_{IA},\quad
       \operatorname{diag}(z)C_{II}.
$$
内部点进出均为 $z_i d_i^0$，消去后得到 $K_b=\operatorname{diag}(b)K$。最大值原理给 $\beta\le z_i\le1$。$I$ 为空时跳过消元。

**保留的误差形式。** 给非负矩阵 $N$ 写 $\mathcal N(x,y)=\sum N_{vw}(x_v-y_w)^2$。所需的稀疏非负矩阵 $\bar N$ 保持两边边际，满足
$$
       |x^\top(\bar N-N)y|
             \le \delta\sqrt{\min_u\mathcal N(x,u)}
                          \sqrt{\min_v\mathcal N(v,y)}.            \tag{2}
$$
这里 $0<\delta\le1/100$。给出从前稿得到此式所需的细节。其第 3 节式 (4) 在原始权重坐标下就是 (2)。每次把内部块接回自身后，沿用那一节的 $l$ 记号，左缺损满足
$(1-2\rho-\rho^2)l^2\le\|u\|^2-\|\widetilde U^\top u\|^2$。
故取 $a=2\rho$ 时，接回后的双线性误差至多
$a(\|u\|^2-\|\widetilde U^\top u\|^2)^{1/2}
   (\|v\|^2-\|Uv\|^2)^{1/2}$。
置 $v=U^\top u$，右侧第二个根至多
$(\|u\|^2-\|U^\top u\|^2)^{1/2}$，由 $0\preceq UU^\top\preceq I$。因此更一般地，若新旧左缺损为 $\tilde l,l_0$，则
$$
                 |\tilde l^2-l_0^2|\le 2a\tilde l l_0+a^2\tilde l^2 .
$$
故二者相差因子至多 $1+O(a)$。同理对右侧，可先把上式中的新左缺损换回旧左缺损。这样每次接回仍以 $O(\rho)$ 满足 (2)，经过 $q$ 次小误差累加，总系数为 $O(q\rho)$，取 $q\rho$ 足够小。每轮中间稀疏化用 Ahmadinejad 等 <https://arxiv.org/pdf/2301.13541> Corollary 4.12 和前稿的局部乘积抽样。

还有一个末轮问题。内部质量虽小，直接贪心配平只控制绝对误差。下文仅需把双线性误差作用到两个**原图势**上，故允许在 (2) 外另加 $\xi\|x\|\|y\|$。等到剩余内部质量至多 $\xi/2$ 后配平，两种补全的逐项差绝对值之和至多 $\xi$，边际不变。$\xi$ 取到 $2^{-O(p)}$ 即可，其中 $p$ 覆盖所有位宽及对数参数。轮数仍为多对数。这里未要求零缺损方向在这最后一步保持相对误差。

## 3　自返质量不收误差

给原图点势 $x,y$，以下只读它们在 $A$ 上的值。用 $u=x,v=y$ 分别上界 (2) 的两个最小值。尽管游走可能多次回到出发点，这些测试下自返项费用为零。故
$$
 \mathcal K_b(x,x)\le 2x^\top Lx,\qquad
 \mathcal K_b(y,y)\le 2y^\top Ly .
$$
去掉输出中的自返边。对一张有向表 $N$，定义
$$
   D(N)x=\sum_{vw} N_{vw}x_v(e_v-e_w),\qquad
   L(N)=\sum_{vw} N_{vw}(e_v-e_w)(e_v-e_w)^\top .
$$
这里 $x_v$ 是入口的数值。矩阵 $D(N)$ 的列和为零。由于行和不变，
$y^\top(D(\bar N)-D(N))x=-x^\top(\bar N-N)y$，删掉自返不影响 $D,L$。若 $x$ 在 $A\setminus D$ 为零，右边第一因子可直接界为 $2\sqrt{\sum_{v\in D} S_{vv} x_v^2}$，由 $S\preceq2\operatorname{diag}(S)$ 得到。允许 $y$ 先减全图平均值。若 $J_D$ 的列为 $s_v e_v$，由此得
$$
        \|L^{\dagger/2}(D(\bar N)-D(N))J_D\|\le O(\delta).
                                                                    \tag{3}
$$
在 $A$ 外把输出补零。边际不变还给出
$y^\top(L(\bar N)-L(N))y=-2y^\top(\bar N-N)y$。因此
$$
             L(\bar N)\preceq(1+O(\delta))L(N)+\zeta L            \tag{4}
$$
其中 $\zeta$ 可取 $1/(100n)$ 或更小，吸收末轮绝对误差。这里 (4) 用的是同一个测试在两侧的费用 $\mathcal N(y,y)$，保留相对项是为了接下来取迹。

**精度修正。** 精确 $K_b$ 只是参照。把 $z$ 舍入到公共二进格点，按[有向消元第 5 节](../research_polylog_maxflow/curve_feedback.md)调整每个有入口的内部点的最大入口以平衡。若某个内部点没有直接入口，不能在那里强加舍入残差。可在每个内部点从同一个外部入口另接极小的正质量 $\omega$，先用 $L_{II}^{-1}(C_{IA}b+\omega\mathbf1)$ 替代 $z$，再舍入到使每列进量调整至多 $\omega/2$，只改这些新增项。这样平衡并保持非负。与理想 $K_b$ 之差只是新增入口经原来的吸收概率转出，质量合计至多 $2n\omega$，因为内部按行缩放不改变转移概率。取 $N$ 为这一精确平衡输入消去后的矩阵。新增质量的 $D$ 误差和 $L$ 误差均可由总量乘常数界住。$\beta,\omega,\xi$ 可逐个取足够小的二次幂，使 (3) 的附加误差至多 $\delta$，(4) 的附加项至多 $\zeta L$，并使 $L(N)\preceq 3L$。这是因为原图最大度及最小非零谱倒数、$s_v$ 和 $\|L_{II}^{-1}\|$ 均至多 $2^{O(p)}$。取 $O(p)$ 位加保护位即可。

**取迹。** $N$ 中来自 $D$ 的理想部分满足
$\operatorname{tr}(L^\dagger L(B))=\sum_{v\in D}\lambda_v\le kP$。
其他入口的理想部分至多 $2\beta L$，新增质量也可忽略。由 (4)，只保留 $\bar N$ 中起点在 $D$ 的非自返边，记为 $a$，则
$$
 \sum_{vw}a_{vw}R_{vw}\le kP,\qquad L(a)\preceq O(1)L,\quad
 \|L^{\dagger/2}(D(a)-S)J_D\|\le O(\delta).                       \tag{5}
$$
最后一式只读 $D$ 列，删掉其他入口无影响。这里若用全体边界各出发一次再对整张图取迹，第一项只能给 $|A|$ 的量级。

## 4　再按原图电阻抽一次

对 (5) 的显式表，算出所有端点对的原图电阻上界 $\bar R_e\in[R_e,4R_e]$，用同时符号投影与常数倍冗余即可。独立以 $p_e=\min(1,\alpha a_e\bar R_e)$ 保留，非零权除以概率，得到 $a'$。取 $\alpha=Cp/\delta^2$。设
$$
          h_e=L^{\dagger/2}(e_v-e_w),\qquad
          g_e=J_D^\top e_v .
$$
有 $\|h_e\|^2=R_e$，$\|g_e\|^2=s_v^2\le 2R_e$，由短接其他边界点得 $R_e\ge 1/S_{vv}$。于是
$$
   \left\|\sum a_e h_e h_e^\top\right\|\le O(1),\qquad
   \left\|\sum a_e g_e g_e^\top\right\|\le O(1) .
$$
第二式来自 $L(a)\preceq O(1)L$ 在 $A$ 上最小能量延拓给出的 $L(a)\preceq O(1)S$，再看对角。对拼接向量 $(h_e,g_e)$ 所成的加权秩一和用矩阵 Bernstein。随机中心项范数至多 $3/\alpha$，总方差范数至多 $O(1/\alpha)$。故以高概率三个块的算子误差均至多 $\delta$。左上块给谱上界，交叉块给 (5) 的列误差只增加 $\delta$。条数至多 $kP/\delta^2$，由 (5) 与独立抽样的标量尾界得出。左上块的迹也可直接按实际样本数控制，随机重标边贡献至多 $1/\alpha$，确定保留的边仍按 (5) 计。

每列的出度上界可取更紧。用点 $v$ 在边界取值一、其余边界取值零的调和势（能量 $S_{vv}$）做 (5) 和交叉块误差的单列测试，得
$$
       s_v^2 \sum_w a'_{vw}\le s_v^2 S_{vv}+O(\delta)\le 2 .
$$
本轮 $D$ 至少一半点同时有边数至多 $P/\delta^2$，且 $\sum_w a'_{vw}\bar R_{vw}\le P$，两项门槛分别取对应平均上界的四倍。交付这些点，其余从原图重算。每层至多对数轮。设总轮数上界为 $q\le P$，取 $\delta=\epsilon/(C'\sqrt q)$，常数取足，横向拼接即得 (1)。图谱上界由各轮 $L(a')$ 相加。所有概率使用给定之前历史后的新随机位。若重标后存二进近似权，用更小误差预算，把所有误差和控制在余量内，散度列仍按实际边表求和。

## 5　精度指数

取一个点 $s$ 与 $l$ 个中间点相连，每条电导 $1/l$，每个中间点再以电导一连到 $o$。边界初为全体，指定 $s$ 的归一化列为 $b=e_s-\sum_j e_j/l$。每条 $sj$ 的有效电阻至多 $3$（在所有支路上均分流到 $o$，再沿 $oj$ 返回，能量为 $2+1-2/l$），故 $\lambda_s\le3$。若平衡列 $b'$ 漏掉至少 $l/2$ 个中间点，则因 $L\preceq2\operatorname{diag}(\deg)$，
$$
                     E(b-b')\ge 1/(8l).
$$
取 $l=\lfloor1/(16\epsilon^2)\rfloor$ 且 $\epsilon$ 足够小，就必须保留 $\Omega(1/\epsilon^2)$ 点。故对指定列的能量误差，(1) 的精度次数达到了这一量级，未声称对任意重新选择的坐标系有此下界。

## 6　核查口径

[程序](checks/curve_star_rows.py)在单位三维网格、单桥和非均匀加权网格、交替强弱边路径上，实际消去内部点并加入微小入口平衡修正。用归一化矩阵 $M\mapsto(1-\rho)M+\rho MM^\top M$ 作满足两侧缺损界的非零扰动，检查保度、误差块的半正定性、自返项、原图白化迹与独立重抽样。这个扰动由奇异值上的 $\rho s(1-s^2)$ 给出所需界，本身未稀疏化。记录的 self/exit 为自返质量与实际退出度的最大比，op_err 为组合列误差。

另核对[后续推论](curve_star_tail.md)的逆展开、分档求和和重抽样的协方差，用精确系数、示例精度分档、终端能量正交基作小图代用，未实现快速有向稀疏化、全套单次求解和渐近抽样参数。使用稠密最小二乘求解第 5 节中漏掉一半中间点的最优误差，利用置换对称性只需一组支撑。
