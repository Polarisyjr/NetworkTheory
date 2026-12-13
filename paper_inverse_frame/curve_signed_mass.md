# 让投影表的抽样代价与建表精度分开

[原带符号拟合](curve_signed_fit.md) · [偏置核](../research_polylog_maxflow/curve_feedback.md) · [改边查询](../research_polylog_maxflow/curve_signed_block.md) · [程序](checks/curve_signed_mass.py) · [记录](evidence/curve_signed_mass.txt)

**候选加强，待复核。** 前稿的稀疏矩阵近似保留加性谱误差，但把精度倒数也带进了绝对值范数。改为对每个方向用稀疏表自己的列能量归一化，可以消掉这个因子。再把每项交给一个端点保存，使得任何事后选择的子块都能按两侧维数之和读出。

## 1　结论

沿用[前稿](curve_signed_fit.md)的二进输入和求解器模型，$p$ 覆盖规模的对数、位宽和失败概率倒数的对数，$2^{-p}\le\epsilon\le1/2$。对任意加权无向图的归一化电流投影 $J$，用 $(m+n)\operatorname{poly}(p,1/\epsilon)$ 工作和空间，以高概率得到显式对称表 $Z$，满足
$$
          \|Z-J\|\le\epsilon,\qquad
          \|\,|Z|\,\|\le H=O(p\log(2+n)).                           \tag{1}
$$
每个非零项交给一个行或列编号保存。每个编号只保存 $O(H^2 p/\epsilon^2)$ 项。对任意 $S,T$，用 $\widetilde O((|S|+|T|)H^2/\epsilon^2)$ 工作读出 $Z_{ST}$，对 $J_{ST}$ 的算子误差仍至多 $\epsilon$。$I-Z$ 有同样结论。所有集合可在看过表后选择。

这个保证还使[按列抽样](../research_polylog_maxflow/curve_packets.md)的单次二阶矩界为 $O(H)$。对高精度表，抽样次数只需按 $H$ 和输入能量计费。建表仍需支付精度倒数的多项式。

## 2　用一次经过偏置的稀疏耦合回答测试

令 $G,W,B$ 满足前稿 (2)，$W$ 行随机。给定行权 $a_i>0$，$w=W^\top a$。本节需要非负稀疏表 $\widehat W$，使
$$
 \widehat W\mathbf1=\mathbf1,\quad \widehat W^\top a=w,\quad
 \|\operatorname{diag}(\sqrt a)(\widehat W-W)
       \operatorname{diag}(1/\sqrt w)\|\le\zeta.                     \tag{2}
$$
先按精确边际说明。对实际梯度，前稿第 3 节的偏置构造给出这个保证，舍入见第 3 节。这里加强了前稿抽象引理对非负近似器的要求。

取迹一半正定测试 $Y$，Gram 向量为 $u_i,v_j$。记 $s_i=\|u_i\|$，$t_j=\|v_j\|$，$c_{ij}$ 为单位方向内积，零方向按零处理。取 $a_i\ge s_i^2$，$\sum_i a_i\le 3$，例如 $a_i=s_i^2+1/m$。定义
$$
 d_j=\sum_i W_{ij}s_i^2 c_{ij}^2,\qquad
 \widehat d_j=\sum_i \widehat W_{ij}s_i^2 c_{ij}^2 .
$$
由前稿 (2) 逐列 Cauchy，
$$
           \sum_{ij}G_{ij}s_i t_j c_{ij}
                  \le B\sum_j t_j\sqrt{d_j}.                       \tag{3}
$$
**各列之和的误差。** 取 $\sigma_j$ 为 $\widehat d_j-d_j$ 的符号。$c_{ij}^2$ 是两边单位方向的二次张量内积。用 (2) 的矩阵与恒等算子作张量积，左右向量的各块分别是这些张量乘 $s_i^2/\sqrt{a_i}$、$\sigma_j\sqrt{w_j}$。于是
$$
 \sum_j|\widehat d_j-d_j|
 \le\zeta\sqrt{\sum_i s_i^4/a_i}\sqrt{\sum_j w_j}
 \le 2\zeta,\qquad
 \sum_j t_j|\sqrt{\widehat d_j}-\sqrt{d_j}|\le\sqrt{2\zeta}.       \tag{4}
$$
这里允许许多列只保留很少的质量，没有用逐列相对误差。

**实际回应。** 只在稀疏支撑上写
$$
          X_{ij}= B\,\widehat W_{ij}s_i c_{ij}/\sqrt{\widehat d_j}. \tag{5}
$$
分母为零时整列写零。则 $\sum_i X_{ij}^2/\widehat W_{ij}\le B^2$。由行和为一以及逐列 Cauchy，$\|\,|X|\,\|\le B$。而 $\sum_{ij}X_{ij}s_i t_j c_{ij}= B\sum_j t_j\sqrt{\widehat d_j}$，故
$$
       \langle Y,\mathcal D(G-X)\rangle\le2B\sqrt{2\zeta},           \tag{6}
$$
其中 $\mathcal D$ 为对称扩张。式 (5) 对稀疏核给出了列约束下的最优回应。即便分母很小，单项绝对值也至多 $B\sqrt{\widehat W_{ij}}$。

## 3　短向量和有限精度

要实现前稿的目标误差 $\tau$，可取 $\zeta=(\tau/(10^4 B))^2$。用[前稿第 2.2 节](curve_signed_fit.md)的共同随机投影，保证两边长度相对误差、单位方向内积加性误差均至多 $\theta=\tau/(10^4 B)$，再按总平方和归一化，预先把投影误差预算缩小常数倍。对短向量直接重做 (2) 至 (6)，将 $a_i$ 向上舍入使总和至多三。对任意满足 $\|\,|M|\,\|\le2B$ 的矩阵，比较原、短两次测试时
$$
 \left|\sum_{ij} M_{ij}(s_it_j c_{ij}-s'_it'_j c'_{ij})\right|
        \le 5\theta\, s^\top |M|t\le10\theta B .
$$
原矩阵和短向量选出来的回应都可用。无需保证 (5) 的分母在投影前后相对稳定。

**边际。** 对偏置耦合 $\operatorname{diag}(a)W$ 的两部分分别用[内部消元第 5 节](../research_polylog_maxflow/curve_feedback.md)和圆周平移。若求解舍入使实际输入 $B'$ 有小的逐项相对变化，令 $F'$ 为舍入后两部分的精确耦合之和。它与 $F=\operatorname{diag}(a)W$ 逐项相差至多 $O(\nu)$ 的相对误差，行列和也如此。把 $F'$ 按实际行和归一化得到 $W'$。由于 $|W'-W|\le O(\nu) W$，式 (3) 右边用 $W'$ 的 $d'_j$ 只损失 $O(B\nu)$，由 $d_j\le w_j$ 即得。对 $W'$ 使用其实际行权 $a'$。为保证 $a'_i\ge s_i^2$，开始取 $a_i=(1+1/8)s_i^2+1/m$ 并向上细舍入。两块归一化误差各至多 $\zeta/2$ 时，合并后至多 $\zeta$，因为将子块按总度归一化只在两侧各乘一个对角收缩。取 $\nu\le\zeta/100$ 即足够。输出稀疏表除以实际行和后精确保行随机。全程可用多项式位整数或有理数记边际。

**分母。** 短向量可让每个 $u'_i$ 为二进有理向量乘共同归一化常数。对每个非零 $v'_j$，式 (5) 可直接用未归一化的内积 $(u'_i)^\top v'_j$ 替换 $s_i c_{ij}$，分母也用同一替换。各列的公共正因子完全约去。以共同网格记录耦合和短向量，非零内积与非零分母平方都有 $2^{-\operatorname{poly}(p,1/\tau)}$ 下界。即使除以不同的行和，求和也只需对非负项作高精度相对近似，零通过内积判定。最后将回应在现有支撑上舍入到 Frobenius 误差 $\tau/1000$，绝对值范数至多 $2B$。

**外层。** 把上面的误差相加，原测试值至多 $\tau/8$。按[前稿第 2.3 节](curve_signed_fit.md)做矩阵乘权，宽度直接取 $4B$，得到 $\|X-G\|\le\tau$ 及 $\|\,|X|\,\|\le2B$。所需调用数仍为 $\operatorname{poly}(p,B,1/\tau)$。特别地，在图上 $B^2=4\log(n+1)$。前稿第 4 节的积分长度为 $O(p)$，拼列矩阵绝对值范数平方至多 $O(p\log(n+1))$。同一节的正对角缩放及乘积压缩给出显式对称表 $Z_0$，误差目标取 $\epsilon/2$，绝对值范数上界记为 $H_0$。

## 4　每项只交给一个端点

这个步骤适用于任意显式对称矩阵 $Z_0$。令 $M=|Z_0|$，把 $H_0\ge\max(1,\|M\|)$ 向上舍入到二次幂。用截断几何和算正向量 $v=\sum_{h=0}^{\lceil\log_2(2m)\rceil}(M/(2H_0))^h\mathbf1$，有 $Mv\le2H_0v$。保留对角。对每个非零无序对 $i,j$ 独立抽样，概率至少为
$$
       \min(1,\ b M_{ij}\max(v_i/v_j,v_j/v_i)),
       \qquad b=CpH_0/\epsilon^2.                                 \tag{7}
$$
向上取二次幂，命中时将两项都除以实际概率。把该对交给 $v$ 较小的一端，平手按编号。每端保管数期望至多 $4bH_0$，Chernoff 并合给出所需上界。抽样的每个随机误差矩阵范数至多 $1/b$，方差和为对角阵，每行至多
$$
         \sum_j M_{ij} v_j/(b v_i)\le2H_0/b .
$$
由矩阵 Bernstein <https://arxiv.org/abs/1004.4389> 同时对带符号矩阵和绝对值矩阵取误差 $\epsilon/2$。于是得到 (1)。提取子块时扫描 $S\cup T$ 中各编号保管的对，只写所需方向，使用字典查集合。每个有效项必被扫描到。

这里**没有保证每行自身稀疏**。例如星形矩阵的中心可有很多项。若要由某列向所有行抽样，另建[按列抽样第 2 节](../research_polylog_maxflow/curve_packets.md)的索引即可。两种索引都只对静态表预处理。
