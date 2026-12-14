# 在两张图之间转移电流

[带符号表](curve_signed_mass.md) · [斜投影](../research_polylog_maxflow/curve_oblique.md) · [在线需求](../research_polylog_maxflow/curve_cross_energy.md) · [核查](checks/curve_cross_transfer.py) · [记录](evidence/curve_cross_transfer.txt)

**条件推论，待独立复核。** 只要能在一张图上压缩归一化投影，就能在相同精度量级上处理两张图之间的电流。输入边和输出边可以完全不同。证明只用正电导并图，不需要知道如何在一张图上逐条铺设另一张图的边。

## 1　转换

两图同点集，$F_i=D_i C_i^{1/2}$ 是带电导平方根的散度，$L_i=F_i F_i^\top$，$J_i=F_i^\top L_i^\dagger F_i$。只要求 $L_H\preceq\kappa L_G$，$\kappa\ge1$。这已保证每条 $H$ 边的端点在同一个 $G$ 分量。考虑
$$
    X=F_G^\top L_G^\dagger F_H,\qquad
    K=F_H^\top L_G^\dagger F_H=X^\top X .
$$
第一张表输出边电流，第二张表在输入边上读电势差。两者范数分别至多 $\sqrt\kappa,\kappa$。设 $N$ 是总点边数，$p$ 覆盖规模对数、位宽、精度位数和失败率倒数的对数，$P=\operatorname{poly}(p)$，以下假设给定 $\kappa\le P$。

* 给 $2^{-p}\le\epsilon\le1/2$，由[带符号表](curve_signed_mass.md)可在 $N\operatorname{poly}(p,1/\epsilon)$ 工作内分别构造显式稀疏表，算子误差至多 $\epsilon$，逐项取绝对值后范数仍至多 $P$。这个范数界不含 $1/\epsilon$ 的幂。每个编号负责存储 $\operatorname{poly}(p,1/\epsilon)$ 项，可按所选行列数之和乘同一多项式读任意子块。
* 给 $h\le p$，由[斜投影第 6 节](../research_polylog_maxflow/curve_oblique.md)可在 $NA_2$ 工作内分别给出误差 $2^{-h}$ 的电路，深度 $P$，内部先取绝对值的范数至多 $A_2=\exp(O(p^{2/3}\log^{1/3}(2+p)))$。下篇在有额外结构时降低这个指数。

## 2　只用正参数外推

将 $G$ 和电导乘 $z>0$ 的 $H$ 并排，保留平行边。把 $X,K$ 中的逆换成 $(L_G+zL_H)^\dagger$ 得 $X(z),K(z)$。并图归一化投影的右上角和右下角分别为 $\sqrt z X(z)$ 和 $zK(z)$。极小 $z$ 会过度放大投影误差。

取二次幂 $a\in[\sqrt\kappa,2\sqrt\kappa)$，$d$ 也取二次幂。令
$$
 z_j=(j/(2ad))^2,\qquad
 \alpha_j=\prod_{l\ne j}\frac{l^2}{l^2-j^2}
 =(-1)^{j-1}\frac{2(d!)^2}{(d-j)!(d+j)!},\quad 1\le j\le d .
$$
这是在零点的 Lagrange 权，$\sum|\alpha_j|\le 2d$。在 $\operatorname{im}L_G$ 上令 $U=L_G^{\dagger/2}F_G,V=L_G^{\dagger/2}F_H$。$UU^\top=I$，$VV^\top\preceq\kappa I$。于是 $X(z)=U^\top(I+zVV^\top)^{-1}V$，$K(z)$ 只需把左侧换成 $V^\top$。对任意特征值 $\lambda$，
$$
 (1+z_j\lambda)^{-1}
 =\sum_{l=0}^{d-1}(-z_j\lambda)^l+
           (-z_j\lambda)^d/(1+z_j\lambda).
$$
前一段加权后恰为一，余项模至多 $4^{-d}$。两表各自的外推误差至多 $2d\kappa 4^{-d}$。取 $d=O(1+\log(\kappa/\epsilon))$ 使它至多 $\epsilon/4$。从并图两块直接作线性组合，系数绝对值之和均至多
$$
             M=2d(2ad)^2 .
$$
每张并图表只需 $\epsilon/(4M)$ 精度。各块限制不增范数，绝对值上界只乘 $M$，负责存储的项数按 $d$ 张表相加。右下角可以保持对称。所有并图电导均为原位宽加 $O(\log(ad))$ 位。系数可先按有理数计算，再用 $O(p+\log M)$ 位小数近似，每项误差控制到 $\epsilon/(16d)$，因并图近似投影范数至多二，余量足够。显式表最后按对称位置成对舍入，逐项误差之和取至多 $\epsilon/4$。对电路取 $\epsilon=2^{-h}$，并行各份再用加法树汇总即可。

**范围。** 这一步是静态并图建表。给出新 $H$ 时仍需支付并图规模的费用。因此即使[任意终端图](../paper_graph_recovery/curve_terminal_graph.md)能在查询时快速生成，也不能在这里免费接上它。若直接给出 $H$ 边上的任意输入 $y$，用[列抽样](../research_polylog_maxflow/curve_packets.md)处理 $Xy$ 时，费用仍随 $\|y\|^2$ 变化。要按相消后的电流收费还需压缩输入。
