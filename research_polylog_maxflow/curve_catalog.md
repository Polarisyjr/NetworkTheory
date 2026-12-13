# 任意图上的固定尺度环割抽样表

[基本环与割](curve_skew.md) · [带权选树 M113](../paper_maxflow_single_chain/cones.md) · [压缩检查](checks/test_curve_catalog.py)

**静态存在定理草稿，待独立复核。** 对任意有向图和给定的正尺度，不依赖当前残差，存在一份含 $m\,\mathrm{polylog}$ 个条目的抽样表。每一项只根据一个输入坐标的读数，指定一个实际简单环或基本割。其一阶下降和归一化绝对变化界同时适用于**全部残差**。若尺度彼此相差至多多对数倍，所选不同方向的显式支撑总长度也能做到 $m\,\mathrm{polylog}$。

这里没有给出近线性时间构造。一般尺度时，条目引用的方向也可能需要很长的表示。与[截面路由](curve_slices.md)相比，本页取消了固定状态下的所有几何要求，但仍缺这份表的快速构造、执行和跨尺度维护。

[逐行稀疏逆因子](../paper_inverse_frame/curve_resolvent_frame.md)已给出一般图上割空间的显式构造，允许方向为任意点势的梯度。对一般图环流空间仍缺对应的近线性构造。

[两轴分解](curve_product_frame.md)在外平面图的笛卡尔积及相应轴权重上补齐环流表。[按行选步](curve_frame_execute.md)和[少量坐标改权](curve_frame_mix.md)给出这类表在受限漂移下的执行方法。

## 1　先找一个对所有向量通用的分布

用 $m$ 表示每对只取一条正向边后的边数，包括回弧。忽略自环，不连通时取生成森林。给定尺度 $s_i>0$，$S=\operatorname{diag}(s)$，$\max s_i/\min s_i\le 2^{O(P)}$。每个生成树 $T$ 给出[基本环割矩阵](curve_skew.md) $V_T$。非树列等于一个带符号简单环乘 $S$ 再除以本边尺度，树列等于一个基本割乘 $S^{-1}$ 再乘本边尺度。$V_T+V_T^\top=2I$，$A_T=|V_T|$ 对称非负。绝对值均逐项取。

**引理。** 存在树分布使 $A=\mathbb E A_T$ 的谱范数至多 $K_0=O(P^3)$。

给定非负单位向量 $a$，取 $\bar a_i=\max(a_i,1/\sqrt m)$，故 $\|\bar a\|^2\le2$。将 $\bar a_i/s_i,\bar a_i^2$ 各向上舍入到二次幂作为容量和乘权，各自可统一放大取整。按 [M113 第 1 节](../paper_maxflow_single_chain/cones.md) 和[静态伸展计算](curve_skew.md)，存在 $T$ 使
$$
 a^\top A_T a\le \bar a^\top A_T\bar a
 \le(1+8P_0)\|\bar a\|^2\le K_0 .
$$
其中 $P_0=O(P^3)$，由尺度比及 $\bar a$ 范围统一确定。

对半正定 $X$ 且 $\operatorname{tr}X=1$，取 $a_i=\sqrt{X_{ii}}$，有 $X_{ij}\le a_i a_j$，故 $\min_T\langle A_T,X\rangle\le K_0$。这蕴含树矩阵凸包中存在 $A\preceq K_0 I$。具体地，若凸包与 $\{Y:Y\preceq K_0 I\}$ 不交，在 Frobenius 范数下取最近两点 $A_*,Y_*$，因一侧紧且另一侧闭可取到。$X=A_*-Y_*$ 在凸包上取内积最小值于 $A_*$，在后一集合取最大值于 $Y_*$，两值有严格差。后一集合允许减去任意半正定矩阵，故 $X\succeq0$。按迹归一就与上界矛盾。最后 $|x^\top A x|\le |x|^\top A|x|$，给出谱范数结论。

## 2　把有符号列变成正半定覆盖

取 $K=2K_0$，$v=\sum_{k\ge0}(A/K)^k{\bf1}$，有 $v\ge{\bf1}$，$Av\le K v$。对每棵树上每个列号 $i$，令 $c=(V_T)_{:i}$，赋质量
$$
       \lambda=\Pr(T)\,\frac{v_i}{v^\top |c|}.
$$
保留列的环或割类型。对所有这些项求和，写
$$
        M=\sum\lambda c c^\top,\qquad
        G=\sum\lambda |c||c|^\top .
$$
有 $Gv=Av\le K v$。按 $v$ 对角相似后最大行和至多 $K$，故 $\|G\|,\|M\|\le K$。反方向，对任意 $x$，利用每棵树的反对称恒等式和加权 Cauchy 不等式，
$$
 \|x\|^4
 =\left(\mathbb E_T\sum_i x_i\, c^\top x\right)^2
 \le (x^\top Mx)\sum_i x_i^2(Av)_i/v_i
 \le K\|x\|^2 x^\top Mx .
$$
所以 $M\succeq I/K$。两类列分别位于 $S\ker D$ 和 $S^{-1}\operatorname{im}D^\top$，这两个空间正交互补。故各自的和 $M_p,M_d$ 在对应子空间上均有同样下界。还得到
$$
       \sum\lambda\|c\|_1^2={\bf1}^\top G{\bf1}\le Km .              \tag{1}
$$

## 3　抽样所需的矩阵估计

给出一个自含的期望估计。设独立同分布实对称矩阵 $X_j$ 的阶数为 $d$，$\|X_j\|\le1$。记 $V=\|\mathbb E X_j^2\|$，取 $r$ 个样本，则对绝对常数 $C$，
$$
 \mathbb E\left\|\sum_{j=1}^r(X_j-\mathbb E X_j)\right\|
 \le C\left(\sqrt{rV\log(2d)}+\log(2d)\right).                     \tag{2}
$$

证明如下。对固定对称矩阵 $H_j$、独立标准高斯 $g_j$，设 $Y=\sum g_j H_j$，$p=\lceil\log(2d)\rceil$。高斯密度分部积分给
$$
 \mathbb E\operatorname{tr}Y^{2p}
 =\sum_j\sum_{\ell=0}^{2p-2}
    \mathbb E\operatorname{tr}(H_jY^\ell H_jY^{2p-2-\ell})
 \le(2p-1)\left\|\sum H_j^2\right\|
          \mathbb E\operatorname{tr}Y^{2p-2}.
$$
在 $Y$ 的特征基内，每项系数为 $(H_j)_{uv}^2$，把 $|\xi_u|^\ell|\xi_v|^{2p-2-\ell}$ 用两端幂的加权算术平均界定，交换 $u,v$ 后得到上式。$p=1$ 直接取迹。递推后取 $2p$ 次根，得 $\mathbb E\|Y\|\le C_1\sqrt{\log(2d)}\|\sum H_j^2\|^{1/2}$。给定高斯符号后对幅度作条件期望，独立随机正负号的同一估计只多一个 $1/\mathbb E|g_1|$。

用独立副本替换均值，交换副本等价于乘独立正负号，再用三角不等式分开两份，(2) 的左侧至多 $C_2\sqrt{\log(2d)}(\mathbb E\|\sum X_j^2\|)^{1/2}$。对 $X_j^2$ 重复此步，写 $u=\mathbb E\|\sum X_j^2\|$。由 $X_j^4\preceq X_j^2$ 得 $u\le r V+C_2\sqrt{\log(2d)}\sqrt u$。解二次不等式再代回即得 (2)。矩形矩阵用自伴扩张 $\left(\begin{smallmatrix}0&X\\X^\top&0\end{smallmatrix}\right)$，平方后分别看 $XX^\top,X^\top X$。

一个方便的推论如下。若待近似量是 $Q\mathbb E X$，$\|X\|\le1,\ Q\|\mathbb E X^2\|\le K'$，则取
$$
             r\ge C_3 Q(K'/\eta^2+1/\eta)\log(2d)                 \tag{3}
$$
次独立抽样，用 $Q/r$ 乘样本和，范数误差以至少 $7/8$ 的概率不超过 $\eta$。直接由 (2) 及 Markov 不等式，取足够大的绝对常数。

## 4　先选整列，再选触发坐标

**第一次。** 取 $Q_1=\operatorname{tr}M\le Km$，按 $\lambda\|c\|^2/Q_1$ 抽整列。样本矩阵是块对角阵，两个块为 $cc^\top/\|c\|^2$ 和 $|c||c|^\top/\|c\|^2$。这是正交投影，乘 $Q_1$ 后的期望为 $\operatorname{diag}(M,G)$。在 (3) 用 $\eta=1/(2K)$，$K'=K$，取右侧向上取整的样本数，重赋每个选中项质量 $Q_1/(r\|c\|^2)$，重复项可合并。于是新矩阵 $\bar M,\bar G$ 同时满足
$$
           \bar M\succeq I/(2K),\qquad \|\bar G\|\le2K .
$$
环和割仍分别只作用于各自子空间。

设 $D_*=\max s_i/\min s_i$。每列的非零绝对值比至多 $D_*$，故
$\|c\|^2|\operatorname{supp}c|\le D_*\|c\|_1^2$。由 (1)，样本总支撑的期望至多 $(r/Q_1) D_* Km$。$Q_1\ge m/K$，故由 Markov 不等式可同时要求总支撑不超过 $O(D_* m K^4\log(2m))$。当 $D_*$ 很大时只保留列数界 $O(m K^4\log(2m))$，不能从中推出实际存储近线性。

**第二次。** 用 $\bar\lambda$ 记第一次留下的质量。为每个方向 $c$ 选择 $\|c\|\le h_c\le2\|c\|$，可取二次幂。置
$$
  t_i=\sum_c\bar\lambda h_c |c_i|,\qquad
  b_{ci}=\|c\|_1+h_c t_i/(2K),\qquad
  q_{ci}=\bar\lambda |c_i| b_{ci}.
$$
有 $\|t\|^2\le\|\bar G\|\sum_c\bar\lambda h_c^2\le16K^2m$。这是将列为 $\sqrt{\bar\lambda}|c|$ 的矩阵作用在 $(\sqrt{\bar\lambda} h_c)_c$ 上。故
$$
       Q_2=\sum q_{ci}={\bf1}^\top\bar G{\bf1}+\|t\|^2/(2K)\le10Km .
$$
按 $q_{ci}/Q_2$ 抽触发对 $(c,i)$，返回
$$
 X=\frac{\operatorname{sign}(c_i)c{\bf e}_i^\top}{b_{ci}} .
$$
用三个块分别保留环、割和绝对值矩阵。不属于该类型时对应块为零。乘 $Q_2$ 的期望为 $\bar M_p,\bar M_d,\bar G$。各块范数至多一。由 $b_{ci}\ge\|c\|_1$，任一带符号块的 $Q_2\mathbb E XX^\top$ 在半正定序下至多为同类型的 $\bar M$，绝对值块则至多为 $\bar G$。另一侧 $Q_2\mathbb E X^\top X$ 为对角阵，在 $t_i>0$ 处第 $i$ 项至多
$$
 \sum_c\bar\lambda |c_i|\|c\|^2/b_{ci}
 \le (2K/t_i)\sum_c\bar\lambda |c_i|h_c=2K .
$$
$t_i=0$ 的坐标没有质量。这里 $h_ct_i/(2K)$ 专为控制这侧方差而设。

对自伴扩张用 (3) 和 $K'=2K$。给定多对数 $D_0\ge1$，令 $\eta=1/(32KD_0^4)$。存在 $O(m K^4 D_0^8\log(2m))$ 个触发对，赋每对系数
$\omega=Q_2\operatorname{sign}(c_i)/(r b_{ci})$。按类型记 $H_p,H_d$ 为 $\omega c{\bf e}_i^\top$ 之和，$G_*=\sum |\omega| |c|{\bf e}_i^\top$。有
$$
 \|H_p-\bar M_p\|,\ \|H_d-\bar M_d\|\le\eta,\qquad \|G_*\|\le3K.      \tag{4}
$$
同一个方向可供很多条记录引用，表中每条记录只读一个输入坐标。第二次抽样不改变实际的方向。第一步的支撑界依然有效。

## 5　同一张表允许逐边尺度偏移

回到[成对坐标](curve_split.md)。记第 $j$ 对的 $v_j$ 长度为 $\sqrt{d_j}$，$l_j=v_j/d_j$。混合前的向量为单弧 $z$。令
$$
 y_j=z^\top v_j/\sqrt{d_j},\qquad
 R_{jj}=\tau_j/(s_j\sqrt{d_j}),\qquad
 D_0^{-1}\le R_{jj}\le D_0 .
$$
这里 $y$ 只是残差的投影坐标。代理 $s$ 固定，$\tau,v,d$ 取各对的当前缓存。环列 $c$ 对应物理净流 $S^{-1}c$，按当前比例分流；割列对应物理势差 $Sc$。归一化列在单位向量 $v_j/\sqrt{d_j}$ 上的系数分别为 $Rc$ 和 $R^{-1}c$。定义 $g_p=Ry,g_d=R^{-1}y$。对一条环或割记录 $(c,i,\omega)$，抽样系数为 $\omega(g_p)_i$ 或 $\omega(g_d)_i$，只用一对缓存。

令 $\Pi_p,\Pi_d$ 为第 2 节两个正交子空间的投影。由 $\langle g_p,g_d\rangle=\|y\|^2$，
$$
  \|y\|^2\le D_0\|y\|(\|\Pi_p g_p\|+\|\Pi_d g_d\|).
$$
分别在两子空间用第一次抽样的下界，再用 (4)，得到
$$
 g_p^\top H_p g_p+g_d^\top H_d g_d
 \ge \left(\frac1{4KD_0^2}-2\eta D_0^2\right)\|y\|^2
 \ge \frac{\|y\|^2}{8KD_0^2}.
$$
局部同增同减另用[成对公式](curve_split.md)，恰好补回 $Z-\|y\|^2$。把所有系数同时乘 $8KD_0^2$，即可将一阶下界恢复为 $Z$。没有要求重新抽表，也没有假定残差与表独立。

第 (4) 式的绝对值块保证 $\Lambda$。令 $a^*_j=a_{j+}+a_{j-}$。归一化的每个列在第 $j$ 对上最大坐标至多 $D_0|c_j|$。故未乘公因子时，环割费用至多
$$
 D_0(a^*)^\top G_*(|g_p|+|g_d|)\le O(KD_0^2)Z .
$$
局部动作按原界。步幅标签可固定为 $U_c=D_0\|c\|_\infty$，由 $F\le a_j$ 同样控制总质量。实际系数 $g_p,g_d$ 分别为 $\tau_j z^\top l_j/s_j,\ s_j z^\top v_j/\tau_j$，不需要计算平方根。取二次幂代理和多对数位舍入系数时，可在 (4) 中预留一半误差。列分量比、条目数和 $|\omega|$ 均在 $2^{O(P)}$ 内（各列本边为一且 $b_{ci}\ge1$），因此逐条二进绝对误差 $2^{-P^2}$ 对大规模足够。物理步幅按[补偿舍入](curve_slices_updates.md)处理。

## 6　执行条件与尚缺的步骤

已给定表时，按触发编号和类型存静态子表，质量为 $|\omega|U_c$。外层只需按相应 $|g_i|$ 和子表总质量存一棵前缀和树。每次刷新只改自己的编号。允许方向的来源树不同。若 $D_*$ 为多对数，可逐条显式执行并重读支撑，因为
$$
       U_c\,|\operatorname{supp}c|
                   \le D_0 D_* \|c\|_1 .
$$
把上述左端乘 $F|\omega g_i|$ 求和，仍由第 5 节绝对值块乘 $D_*$ 控制。于是单次长动作的显式扫描也能用[直接抽样的期望费用](curve_draw.md)支付。对于任意大 $D_*$，只得到触发记录数、归一化移动和一阶界，未得到显式扫描的同阶时间。

[检查脚本](checks/test_curve_catalog.py)在一张带缺边网格上取十二棵树，显式计算正向量上界、两次压缩和尺度变化后的二次型。试验用共同随机平移的分位点寻找候选，随后用有理矩阵消元直接验收；理论 (3) 使用独立抽样。候选表的检验只针对列出的尺度。脚本保留一组压缩过度的负主元例子。第 1 节的凸分离没有给出近线性构造；第 4 节即使只留下少量样本，也没有证明能廉价取得这些样本。未涵盖一般图上不同代理间的动态换表。
