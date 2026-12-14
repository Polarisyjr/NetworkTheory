# 谱等价参考图上的在线需求压缩

[两图转换](../paper_terminal_operator/curve_cross_transfer.md) · [乘积图逆](curve_product_inverse.md) · [一般点需求](curve_demand_sample.md) · [程序](../paper_terminal_operator/checks/curve_cross_transfer.py) · [记录](../paper_terminal_operator/evidence/curve_cross_transfer.txt)

**候选推论，依赖带符号表和参考图的高精度逆，待独立复核。** 目标图可以破坏乘积结构。对于固定目标图，在参考图上每次只改少量系数，查询按目标图上相消后的电流能量付费。无需展开参考图上的整条电流，也不调用一般图的递归森林。

## 1　条件与结果

沿用[两图转换](../paper_terminal_operator/curve_cross_transfer.md)的符号，增设
$$
        \kappa^{-1}L_H\preceq L_G\preceq\kappa L_H,\qquad
        1\le\kappa\le P,\quad P=\operatorname{poly}(p).
$$
两图分量相同。给定参考图 $H$，要求在 $NP$ 工作内以任意 $O(p)$ 位精度构造
$$
  F_H^\top L_H^\dagger\simeq WZ,\qquad
  \|W^\top W-I\|\le1/4 .
$$
这里 $\simeq$ 表示算子误差至多指定的二进精度，$W$ 每行、$Z$ 每列至多 $P$ 项。[乘积图逆](curve_product_inverse.md)给出一个候选来源。记
$$
          A_1=\exp(O(\sqrt{p\log(2+p)})).
$$

用 $NA_1$ 工作预处理这两张静态图。在线改写点需求 $b$ 的一个条目只需 $P$ 工作。对分量内平衡的需求，记 $x=F_G^\top L_G^\dagger b$，$E_G=\|x\|^2$。以高概率在
$$
                 (1+E_G/\eta^2)A_1                                \tag{1}
$$
工作内返回稀疏向量，所有坐标同时误差至多 $\eta$。给定 $u$ 项新需求另付 $uP$ 即可。对在线改写的归一化边输入 $y$，用 $b=F_G y$ 得同一结论，此时 $E_G=\|J_G y\|^2$，任意大的环流部分在算需求时抵消。输入位宽和 $\log^+(1/\eta)$ 计入 $p$。每次查询取新随机数，预处理成功事件对所有合法输入同时成立。

## 2　把近似核夹在两个参考图算子之间

先用精确算子证明。记
$$
    D=F_G^\top L_H^\dagger F_H,\quad
    X=F_G^\top L_G^\dagger F_H,\quad K=F_H^\top L_G^\dagger F_H .
$$
二者分量相同，故
$$
    D^\top X=J_H,\qquad DK=X,\qquad DKD^\top=J_G,\qquad
    \|D\|,\|X\|\le\sqrt\kappa .
$$
关键是 **$D$ 及转置都有廉价电路**。由假设 $D^\top\simeq W(ZF_G)$。即使 $G$ 一条边的两端在 $H$ 上很远，$ZF_G$ 每列也只有 $2P$ 项。因 $W$ 最小奇异值至少 $\sqrt{3}/2$，$\|ZF_G\|\le 2(\sqrt\kappa+1)$。对每行至多 $s$ 项的矩阵 $M$，逐行 Cauchy 给出 $\|\,|M|\,\|^2\le s\max_j\sum_i M_{ij}^2\le s\|M\|^2$，每列稀疏时取转置。故这两个门以及它们的转置绝对值范数均至多 $P$。先把 $ZF_G$ 合并成显式列，避免分开取绝对值。用 $F_H$ 代替 $F_G$ 也得到 $J_H$ 的同类电路。

令 $d=\lceil\sqrt{p\log_2(2+p)}\rceil$。用[两图转换第 1 节](../paper_terminal_operator/curve_cross_transfer.md)的显式版本求对称 $K_0$，误差 $\delta=2^{-d}/(2\kappa)$，$\|\,|K_0|\,\|\le P$。置
$$
             B=D K_0 D^\top,\qquad R=I-B .
$$
则 $B=J_G B J_G$ 且 $\|B-J_G\|\le2^{-d-1}$。特别地 $R$ 在环空间上恒等，在梯度空间上压缩。给精度位数 $h\le O(p)$，取 $q=\lceil(h+\log_2(2+\kappa)+4)/d\rceil$。使用
$$
     M_J=I-R^q,\qquad
     M_X=\sum_{i=0}^{q-1}R^i D K_0 J_H .
$$
由 $BX=D K_0 J_H$ 得 $M_X=(I-R^q)X$。因 $J_G X=X$，两式分别以误差至多 $2^{-h-2}$ 逼近 $J_G,X$。这里不能把近似 $K_0$ 当成保持梯度的精确映射，右端的 $J_H$ 过滤了输入环流。

**实现与精度。** 所有 $D,J_H$ 门改用上述电路。$\|F_G\|,\|F_H\|$ 至多 $2^{O(p)}$，预留相应位数即可使每门误差 $\xi\le 2^{-h-O(p)}$。把每项按门逐个替换，$O(q^2)$ 次替换，每次代价至多 $\xi P^{O(q)}$，总误差可压到 $2^{-h-2}$。显式表需要 $N\operatorname{poly}(p,1/\delta)\le NA_1$ 工作。各门内部先取绝对值的范数至多 $P$，全电路至多 $P^{O(q)}\le A_1$，深度 $P$。表的系数只需保留到 $O(p)$ 位，先给舍入预留误差，按总条目数分配。后续电路算术可用多项式位定点，沿路径分母的二进指数相加。两式均不需要显式展开矩阵幂。

## 3　在线输入和相消

存 $c=Zb$ 和维护 $\sum c_i^2$ 的二叉树。取 $h$ 足够大以覆盖输入范数上界、目标门槛和下式中的多项式。由谱等价及 $W$ 条件数，
$$
  \|c\|\le2(\sqrt\kappa\|x\|+2^{-h}\|b\|),\qquad
  X F_H^\top L_H^\dagger b=x.
$$
所以 $\|M_X W c-x\|\le 2^{-h} P(\|b\|+\|x\|)\le\eta/8$。$p$ 覆盖输入和权重位宽，用简单路径界 $\|x\|\le 2^{O(p)}\|b\|$ 就能事先选取 $h=O(p)$。对边输入可以先把电导平方根系数舍入到统一高精度，更新保持两端严格相反，附加误差至多 $\|F_G^\top L_G^\dagger\|\|\Delta F_G\|\|y\|$。始终从当前存储的条目增量维护，精度无需随改写次数线性增长。

对 $M_X W$ 建[按列抽样器](curve_packets.md)。设列样本 $Y_j$ 的逐行二阶矩之和至多 $C^2\le A_1$。当 $c\ne0$ 时，以 $c_j^2/\|c\|^2$ 抽 $j$，返回 $\|c\|^2Y_j/c_j$。均值为 $M_X W c$，各行二阶矩至多 $C^2\|c\|^2$。每组取 $O(1+C^2\|c\|^2/\eta^2)$ 个独立样本求均值，再取多组逐行中位数。只访问命中过的编号，缺失补零。$c=0$ 直接返回零。这证明 (1)。将总误差设为 $\eta/8$ 并在 $3\eta/4$ 过滤即可包括全部幅度至少 $\eta$ 的边，排除幅度低于 $\eta/2$ 的边。

## 4　额外有双向稀疏映射时，按环流能量收费

这节另需给定两个每列至多 $P$ 项、范数至多 $P$ 的矩阵 $U,V$，
$$
             U F_G^\top=F_H^\top,\qquad V F_H^\top=F_G^\top .
$$
在有界长度、有界拥塞的双向路径表示中，按电导平方根比值带符号累加即可，另须核实范数。记 $Q_i=I-J_i$。对于边输入 $y$ 存
$$
           a=(I-VU)y,\qquad c=W^\top Uy-ZF_H Uy .
$$
这一节用[乘积图逆第 4、5 节](curve_product_inverse.md)的方阵版本，要求 $\|WW^\top-I\|\le 2^{-h}$。每项改写只改 $P$ 个系数。$a$ 和 $Q_H U y$ 均在输入梯度上消失，故
$$
  \|a\|+\|c\|\le P(\|Q_G y\|+2^{-h}\|y\|),\qquad
  a+VWc\simeq y-V J_H U y .
$$
后一式误差至多 $2^{-h}P\|y\|$，因为 $Wc$ 近似 $Q_H U y$。又 $VJ_H U y$ 是 $G$ 梯度，故对拼接向量 $(a,c)$ 使用电路 $(I-M_J)[I\ \ VW]$ 就得到 $Q_G y$ 的报告，(1) 中的能量换成 $\|Q_G y\|^2$。只知两图谱等价时，尚未得到这一节所需的稀疏映射。

## 5　三维网格边界

取 $H$ 为完整单位盒网格，允许 $G$ 任意非乘积改权到 $[1/P,P]$，再删去一批边。若所有缺边均有长度至多 $P$ 的保留边绕路，每条保留边最多用于 $P$ 条绕路，逐路 Cauchy 后求和得 $L_H\preceq (P+P^3)L_G$，反向直接成立。两图梯度之间沿绕路和限制即可得到第 4 节的映射。例如在互不共边的单位方格中各删一条边，可删线性条。对第 1 节的点需求，还可增加任意一批总拉普拉斯至多 $P L_H$ 的边，无需逐条给出回路。

若在两个半盒的公共面只留一条跨面边，半盒指示势使 $L_H/L_G$ 的能量比达到面面积，取完整盒作参考会失败。一般[点对查询](curve_demand_sample.md)仍适用。这里没有解决任意缺边、在线改阻或一般有向最大流。小图程序只核对代数、外推、迭代和能量界，使用稠密逆代替前稿的快速建表。
