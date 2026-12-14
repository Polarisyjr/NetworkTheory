# 只抽外端点，给调和消元的每一列限制支撑

[有效电阻正交基](curve_resistance_basis.md) · [整组终端流](../paper_terminal_operator/curve_sparse_lift.md) · [程序](checks/curve_sparse_pivots.py) · [记录](evidence/curve_sparse_pivots.txt)

**候选定理，依赖分层引理，待独立复核与查重。** 通常的稀疏 Schur 补只限制边数之和。要从任何一小批消元点出发，还要控制每个选定点的邻边条数，同时保持把所有列线性组合后的误差。这里分两次缩小问题。先抽取一组保留点，再把组合度过大的少量列放到下一轮重新处理。

## 1　保证

给连通正电导无向图，$L$ 是拉普拉斯，$E(b)=b^\top L^\dagger b$，$R_{uv}=E(e_u-e_v)$。令 $p$ 覆盖规模对数、位宽、精度位数及失败率倒数的对数，$P=\operatorname{poly}(p)$，$P_\epsilon=\operatorname{poly}(p,1/\epsilon)$。取 $0<\epsilon\le1/2$。

沿用[正交基第 3 节](curve_resistance_basis.md)的嵌套边界 $A_i$、消元点 $U_i=A_i\setminus A_{i+1}$，每层 $S_i$ 为精确 Schur 补，$d_v=(S_i)_{vv}$ 对 $v\in U_i$。取固定二进缩放 $s_v\sqrt{d_v}\in[0.99,1.01]$，令 $W_v=s_v H_{A_i}e_v$，$H_{A_i}$ 为调和延拓。$Y=LW$ 的第 $v$ 列正是 $s_v S_i e_v$ 向全图补零。令 $G=W^\top L W$，有 $\|I-G\|_{1\to1}<0.55$。

在前稿的静态求解器模型下，用 $(m+n)P_\epsilon$ 工作可高概率构造以下显式对象。

* 一个 $n\times(n-1)$ 的零列和矩阵 $\widehat Y$。每列只有主点为正，其余非零点为负，支撑在主点所在层的 $A_i$ 内。每列至多 $P/\epsilon^4$ 项，且
$$
             \|L^{\dagger/2}(\widehat Y-Y)\|\le\epsilon .         \tag{1}
$$
* 一张固定辅助图 $H$，用 $F_H$ 表示其关联矩阵乘电导平方根。$L_H=F_HF_H^\top\preceq P L$。有显式矩阵 $V$，每列至多 $P/\epsilon^4$ 项，不同列使用不同的带编号边，满足
$$
                    F_H V=\widehat Y,\qquad \|V\|\le2.             \tag{2}
$$
  所以把很多列一起送出时，流的平方能量至多为系数平方和的四倍。电导谱上界已把不同编号的平行边全部相加。

另可在分层时要求更小的同层关联，从而得到**恰好 $n-1$ 列**的显式矩阵 $Q$，每列零和、至多 $P_\epsilon$ 项、只有一个正项，满足
$$
              (1-\epsilon)L\preceq QQ^\top\preceq(1+\epsilon)L .    \tag{3}
$$
此版建表和辅助图的参数可依赖 $1/\epsilon$ 的多项式。这里允许一列涉及多个点。没有声称有一棵树能满足该谱界。

**对照口径。** 拉普拉斯的近似稀疏 Cholesky 分解可对照 Kyng 与 Sachdeva <https://arxiv.org/abs/1605.02353>。这里要同时对准一套由反向访问选出的调和列、给出逐列最坏支撑界和固定边表。第 4 节可有同层非对角项，没有要求矩阵为三角形。单靠列数等于秩不足以判断新颖性。

## 2　先只处理一个边界的一批点

省略层下标，精确矩阵 $S$ 作用在 $A$ 上，非对角电导 $c_{vw}=-S_{vw}$。若需和全图矩阵运算，自动在外部补零。取 $D\subseteq U$，$k=|D|\ge1$。用 $J_D$ 表示列为 $s_v e_v$ 的矩阵，$v\in D$。已知
$$
 \lambda_v=\sum_{w\in A\setminus\{v\}}c_{vw}R_{vw}\le P
                    \quad(v\in D),\qquad
                  \|S^{1/2}J_D\|\le 2.                             \tag{4}
$$
后一式也可直接用 $S\preceq2\operatorname{diag}(S)$，此处 $\operatorname{diag}(S)$ 表示度对角阵。

**端点引理。** 给 $0<\delta\le1/4$，可在 $(m+n)P_\delta$ 工作内取出 $D\subseteq C\subseteq A$，满足
$$
          |C|\le kP/\delta^2,\qquad
        \|L^{\dagger/2}(S-S_C)J_D\|\le 2\delta .                   \tag{5}
$$
$S_C$ 是原图在 $C$ 上的精确 Schur 补。$|C|=1$ 时它为零。

**证明。** 先只在分析中独立抽每条 $D$ 到 $A\setminus D$ 的边，概率
$$
            p_e=\min(1,\alpha c_e R_e),\quad
            \alpha=C_0p/\delta^2 .
$$
保留时除以概率。其他边不动，所得图记为 $S'$。在 $S^{\dagger/2}$ 坐标中，第 $e$ 条原边是秩一项 $M_e$，其范数是 $c_eR_e$，因为 Schur 补保持边界电阻。所有边的和是常数正交补上的恒等。随机中心化项的范数至多 $1/\alpha$，方差和由 $M_e^2=c_eR_e M_e$ 至多 $I/\alpha$。矩阵 Bernstein（例如 Tropp <https://arxiv.org/abs/1004.4389>）给出 $\|S^{\dagger/2}(S'-S)S^{\dagger/2}\|\le\delta$。由边界需求能量不变和 (4)，
$$
             \|L^{\dagger/2}(S'-S)J_D\|\le 2\delta.
$$
只要 $C$ 含 $D$ 和全部被抽到的外端点，$S'J_D$ 的每一列就都支撑在 $C$。

以 $\langle b,b'\rangle_E=b^\top L^\dagger b'$ 作零和需求的内积。$S_C J_D$ 是 $SJ_D$ 在支撑于 $C$ 的零和子空间中的正交投影。因为两者的电势限制到 $C$ 后均为 $J_D$ 的相应列加一个常数。对任何列组合，该投影误差至多使用 $S'J_D$ 的误差，得 (5)。等价地，误差 Gram 阵是 $J_D^\top(S-S_C)J_D$。这一步直接给所有组合的共同保证。

**怎样跳过逐边抽样。** 对 $w\in A\setminus D$，记
$$
                  \mu_w=\sum_{v\in D}c_{wv}R_{wv}.
$$
其被抽到的概率至多 $\min(1,\alpha\mu_w)$。不同外点的命中事件独立，因为它们对应互不相交的边集。故只需独立抽外点，概率为 $\min(1,\alpha\bar\mu_w)$，其中 $\mu_w\le\bar\mu_w\le4\mu_w+2^{-b}$。给定合格的上界，可用每个外点一枚共同的均匀数将两次选点耦合，使实际集合包含分析集合。保留更多点只减小投影误差。取 $b$ 使 $n\alpha 2^{-b}\le1$。由 $\sum_w\mu_w\le\sum_{v\in D}\lambda_v\le kP$，独立标记的总数以高概率至多 $kP/\delta^2$。

用独立随机符号边输入 $g$ 和原图归一化散度 $F$ 求 $y=L^\dagger Fg$，令 $a$ 是 $D$ 的指示向量。对 $w\notin D$ 同时取得
$$
   -[S(a\circ y^{\circ2})]_w+2y_w[S(a\circ y)]_w-y_w^2[Sa]_w
               =\sum_{v\in D}c_{wv}(y_v-y_w)^2 .                  \tag{6}
$$
右端期望为 $\mu_w$，二阶矩至多 $3\mu_w^2$，由符号和四阶矩与 Cauchy 得到。常数个取平均，独立 $O(p)$ 组取中位数，取得两侧小常数相对误差。三次 $S$ 乘法均可用接地求解。数值上各项先做到 $2^{-b}/100$ 的绝对误差，再放大并向上舍入得到 $\bar\mu_w$。无需分辨极小量和零。对前史条件化后重新取符号与标记。

## 3　逐轮交付低度列

由 (5) 得到 $C$ 后，从原图调用一次 ApproxSchur，取正电导图 $\widehat S_C$ 到 $1\pm\delta$，边数至多 $|C|P/\delta^2$。这里用 Durfee、Kyng、Peebles、Rao、Sachdeva <https://arxiv.org/pdf/1611.07451> Theorem 2.2，所用精度参数取 $\delta$ 的常数小倍。由 $S_C\preceq S$（均补零）及边界能量不变，
$$
 \|L^{\dagger/2}(\widehat S_C-S_C)J_D\|
           \le\delta\|S_C^{1/2}J_D\|\le2\delta .
$$
因此当前批的误差至多 $4\delta$，限制到任意一部分列仍成立。取 $\delta$ 足够小，例如至多 $1/32$，(5) 也保证 $C$ 不会只有一个点，因为每个目标列的能量范数至少 $0.99$。

从整层 $D=U$ 开始。在 $\widehat S_C$ 里，各点的**边条数**之和至多 $kP/\delta^4$，故至少一半 $D$ 点有至多 $P/\delta^4$ 条关联边。交付其中度数最小的上半数（按点数向上取整），只保留这些点的相应列 $s_v\widehat S_C e_v$。余点构成下一批。每次从同一份精确 $S$ 的乘法开始选点，前一轮的小图不作为下一轮的底图。于是每层至多 $1+\lceil\log_2 n\rceil$ 轮。设所有层的总轮数上界为 $q\le P$。不同轮交付的列编号不交，故由横向拼接，整个误差至多 $4\sqrt q\,\delta$。取 $\delta\le\epsilon/(8\sqrt q)$ 得 (1)。

**边表。** 每轮只存交付点的关联边，每个交付点一套私有边编号，与原小图同电导。一条小图边至多复制两次。各轮的拉普拉斯至多 $2(1+\delta)L$，求和给出 $L_H\preceq 3qL$。对交付的每列，用它专属的编号从主点向邻点送出 $s_v c'_e$ 物理流，$c'_e$ 是该轮电导。归一化后该列平方范数为
$$
               s_v^2(\widehat S_C)_{vv}\le(1+\delta)s_v^2 d_v<2.
$$
不同列没有共同编号，故得 (2)。图里允许这些编号对应相同的原点对。所有输出列都精确平衡。

**位宽。** 沿用前稿的高精度静态拉普拉斯求解与所引 ApproxSchur 的算术模型。$S$ 的乘法由原图求解，原图最大度和非零特征值的倒数至多 $2^{O(p)}$，因此 (6) 的加性误差要求只增加多项式位数。小图权若需定点输出，可在每次谱误差预算内留一半余量，按电阻直径上界删去总权重足够小的边，再对余下权重作小相对误差舍入。实际输出用边权和固定的二进缩放相乘，主点项用负项求和取反。平方根是归一化记号，存物理流即可。这里没有独立验证外部求解器的位复杂度。

## 4　把列数压到秩，同时接近等距

若只需常数谱比，(1) 在固定小精度下就够了，因为 $Y^\top L^\dagger Y=G$，其谱在 $[0.45,1.55]$。为得 (3)，在[建层算法](curve_resistance_basis.md)中取 $\theta=\epsilon/100$，要求同层归一化非对角行和至多 $\theta$。用 $\theta/16$ 的标点率，保证同层行和至多 $\theta/2$ 且 $\lambda_v\le16$ 的标点必留下，仍拒绝 $\lambda_v>32$ 的点。因归一化非对角总和至多当层点数 $a$，留下数的期望至少
$$
                 a(\theta/16-2(\theta/16)^2/\theta-\theta/128)
                    \ge a\theta/32 .
$$
故以 $\Omega(\theta)$ 概率可去掉至少 $a\theta/64$ 个。把层数上限改为 $H=C\theta^{-1}\log(2n)$，把补点参数改为 $M=10^5(H+1)/\theta$。按原证明，每阶段总补点至多 $a\theta/256$，总层数在上限内。各门槛精度、重试数、杠杆分数上限和轮数都是 $P_\epsilon$。同层 $s_v\sqrt{d_v}$ 用符号估计与二进舍入做到 $1\pm\theta$，需要 $P_\epsilon$ 次乘法。于是 $\|G-I\|\le4\theta$。

用这套层重新执行第 2、3 节，令 (1) 的精度为 $\theta$，所得 $Q=\widehat Y$ 在 $L^{\dagger/2}$ 坐标下与 $L^{\dagger/2}Y$ 的奇异值相差至多 $\theta$。所有 $n-1$ 个奇异值的平方都在 $[1-\epsilon,1+\epsilon]$，像为整个常数正交补，得到 (3)。第 1 节的固定层版本仍用原来的参数。多分量逐分量构造，总列数等于拉普拉斯的秩。

**支撑代价的例子。** 一颗中心连 $l$ 个叶子的等权星若只看中心，将目标列除以 $\sqrt l$ 后能量为一。只保留 $s$ 个叶子，丢掉叶边上每个 $1/\sqrt l$ 的电流，平方误差至少 $1-s/l$。此时中心的 $\lambda=l$，不满足 (4)。这也说明不能对任意预定消元顺序要求同样结论。

## 5　核查范围

[程序](checks/curve_sparse_pivots.py)在小图上显式列出分析用抽样边，耦合实际外点标记，逐轮核对投影、Gram 差、谱误差、列支撑和辅助流，再对照整组终端的最坏方向。抽样率取示例值，稠密矩阵代替快速求解。终端测试用真逆平方根代替稀疏电势表，按行范数阈值选取共同支撑，再实际测量最坏误差。没有运行全套矩阵乘权、快速建表或第 4 节的渐近参数。记录中 omitted 是各批没有标出的外点数之和，lift 是最大平方能量比，residual 是最大残差能量比的平方根。
