# 事后新增任意边，一般底图上的带符号电流

[一般终端势](curve_harmonic_read.md) · [终端图](../paper_graph_recovery/curve_terminal_graph.md) · [有电阻限制的版本](curve_particle_rewire.md) · [核查](../paper_resistance_basis/checks/curve_reverse_landmarks.py) · [记录](../paper_resistance_basis/evidence/curve_reverse_landmarks.txt)

**条件推论，待独立复核。** 给任意正电导底图 $G$。沿用[一般终端势](curve_harmonic_read.md)的参数和模型。用 $(m+n)P_\epsilon$ 工作预处理，之后可以任意指定

* 新增正电导边 $E$，允许跨分量、平行和大幅增权，
* 底图输入边集 $I$ 与读数边集 $S$，或 $u$ 项平衡点需求和读数边集 $S$。

以高概率在 $(1+|E|+|I|+|S|+u)P_\epsilon$ 工作内，在 $S\cup E$ 上返回新图的归一化梯度投影或环投影读数，二范数误差至多 $\epsilon$ 乘支撑在 $I\cup E$ 的输入范数。对点需求返回电流，误差至多 $\epsilon$ 乘新图完整电流范数。按新分量检查需求平衡。静态底图可以是任意改权、缺边的三维网格。没有按新增电导的增幅或底图电阻直径收费，位宽仍计入。每次按相对固定底图的全部新增边付费。

## 1　把大电导放在约束里

取所有给定点及涉及边的端点为 $T$。记 $U$ 为在每个底图分量内和为零的终端向量空间，$M$ 是底图 $L_G^\dagger$ 限制到终端并在两侧投影到 $U$ 的矩阵。$F$ 表示散度矩阵乘电导平方根。调用[终端图](../paper_graph_recovery/curve_terminal_graph.md)，得到 $T$ 上的正电导图 $H$，有 $\operatorname{im}F_H=U$，
$$
           J_H/\kappa\preceq K=F_H^\top M F_H\preceq\kappa J_H,
       \qquad J_H=F_H^\top L_H^\dagger F_H,\quad\kappa\le P .
$$
孤立终端允许无边。形如 $K y$ 的乘法用[一般终端势](curve_harmonic_read.md)的精度 $\delta$ 处理 $F_H y$，再乘 $F_H^\top$。对任意测试向量 $a$ 代入 $b'=F_H a$ 得乘法误差至多 $\delta\kappa\|y\|$。这里不假设每次求解返回同一张线性表。

投影查询取 $b=F_I a+F_E d$，点需求直接给 $b$。如同[固定端点](curve_terminal_rewire.md)，解
$$
     \min_{F_H y+F_E z=b}
       \tfrac12 y^\top (K+I-J_H)y+\tfrac12\|z\|^2 .                 \tag{1}
$$
固定 $z$，底图所需需求是 $F_Hy$，底图最小能量为 $y^\top K y$。解 $w_*=(y_*,z_*)$ 在 $H$ 上无环流，所求完整电流范数 $B$ 满足 $\|w_*\|\le\sqrt\kappa B$。投影时 $B\le\|(a,d)\|$。新边读数为 $z_*$，底图读数为 $F_S^\top M F_H y_*$。因读数边两端都在终端集里，固定终端势的最小能量至少支付读数边能量，故 $F_S F_S^\top\preceq M^\dagger$，从而 $\|F_S^\top M F_H\|\le\sqrt\kappa$。一般终端势对这个算子的读出误差至多 $\delta\sqrt\kappa\|y\|$。

## 2　容许每步不同的误差

令 $A=[F_H\ F_E]$，$Q=I-A^\top(AA^\top)^\dagger A$，$w_f=A^\top(AA^\top)^\dagger b$，$D=\operatorname{diag}(K+I-J_H,I)$。从 $w_f$ 开始，迭代
$$
        w\gets w_f + Q(w-w_f-Dw/\kappa).
$$
精确映射在全空间的收缩率至多 $1-1/\kappa^2$，不动点为 $w_*$，且 $\|w_f\|\le\|w_*\|$。$Q,J_H$ 和初值只需小图拉普拉斯求解。将投影乘法的相对输入误差、初值能量相对误差和一般终端势的 $\delta$ 都取到 $\epsilon/(10^4\kappa^4)$。当 $\|w\|\le5\sqrt\kappa B$ 时，代入一步的附加误差至多 $40\delta\sqrt\kappa B$。误差总和至多再乘 $\kappa^2$，归纳保证所用范数上界。取 $O(\kappa^2\log(2\kappa/\epsilon))$ 次，误差至多 $\epsilon B/(8\sqrt\kappa)$。按上节读回，环投影用输入减回，均在预算内。数值精度按[固定端点第 4 节](curve_terminal_rewire.md)留保护位。各步只需对实际调用的输入条件化失败率。

## 3　同样允许一批有谱余量的减权

另给底图边集 $D_-$，删除或减少其中的电导，记 $R$ 为电导减量的散度矩阵乘减量平方根。将端点也列入 $T$。若给定
$$
          L_G-RR^\top\succeq\mu L_G,\qquad 0<\mu\le1,
$$
则费用另加 $|D_-|$ 对应的输入规模，并允许乘 $\operatorname{poly}(1/\mu)$。无须对新增边设上界。证明是先在底图上实现减权后的终端势。由 $RR^\top\preceq(1-\mu)M^\dagger$ 及逆的秩更新，
$$
      M_-=M+MR(I-R^\top M R)^{-1}R^\top M,\qquad
      M\preceq M_-\preceq M/\mu .
$$
第一式由把减量从终端 Schur 补直接减去再求逆得到。计算 $M_-b$ 时从 $v=0$ 迭代 $v\gets R^\top M(b+Rv)$。精确收缩率至多 $1-\mu$，不动点范数至多 $\|b\|_M/\mu$。若 $\|v\|\le3\|b\|_M/\mu$，一次用误差 $\eta$ 的一般终端势使扰动至多 $4\eta\|b\|_M/\mu$。取 $\eta=\delta\mu^2/100$ 并做 $O(\mu^{-1}\log(2/(\mu\delta)))$ 步，误差至多 $\delta\|b\|_M/4$，再对 $b+Rv$ 取一次势。对所有 $b'$ 的双线性误差至多 $\delta\|b\|_M\|b'\|_M$，也满足用 $M_-$ 计的界。上面两节用 $\kappa/\mu$ 代替 $\kappa$，读取、输入均用更新后的电导，删掉的边直接去除。这里没有覆盖减权造成底图断连的情况，也未把谱余量的核验列入费用。

这一结论仍需为 $1/\epsilon$ 支付多项式。对于总输入能量很大、门槛很小的逐项报告，不能直接得到近线性总时间。也没有把相对固定底图的费用改为相邻版本之差。

[程序](../paper_resistance_basis/checks/curve_reverse_landmarks.py)在一个盒与两个分离的盒上取精确终端图作为预条件器，每一步独立调用带扰动的势查询。比较新增边读数和直接最小二乘解。另将三条边的电导减去原先的 $49\%$，对比减权后的终端能量范数误差。没有在这些测试中运行隐式点对打包。
