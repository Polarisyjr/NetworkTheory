# 一般加权图的电流投影可以显式稀疏化到加性谱误差

[有向消元](../research_polylog_maxflow/curve_feedback.md) · [投影抽样](../research_polylog_maxflow/curve_packets.md) · [早期谱等价表](../paper_inverse_frame/curve_resolvent_frame.md) · [检查](checks/curve_signed_fit.py) · [数值记录](evidence/curve_signed_fit.txt)

**候选定理，待独立复核及查重。** 一次静态预处理，构造显式带符号稀疏矩阵，在算子范数中逼近完整的正交投影。允许任意正电导、局部缺边和慢混合。代价随精度倒数多项式增长。这里没有保证输出严格满足基尔霍夫定律。后文分别列出能保留和不能保留的抵消。

## 1　结论

令 $D$ 为点边关联矩阵，$C$ 是正电导对角阵，$\nabla=C^{1/2}D^\top$，$L=\nabla^\top\nabla$，$J=\nabla L^\dagger\nabla^\top$。给 $0<\epsilon\le1/2$，$p$ 覆盖输入二进位宽、规模与失败概率倒数的对数。以高概率在 $(n+m)\operatorname{poly}(p,1/\epsilon)$ 工作内构造一个显式对称矩阵 $Z$，使
$$
 \operatorname{nnz} Z\le (n+m)\operatorname{poly}(p,1/\epsilon),
 \qquad \|J-Z\|\le\epsilon,\qquad \|\,|Z|\,\|\le\operatorname{poly}(p,1/\epsilon).       \tag{1}
$$
绝对值逐项取。也可保留两层的半正定乘积形式。$I-Z$ 同时逼近环流投影。孤点、自环可直接分开。下文将无孤点部分一起处理。允许使用高精度静态拉普拉斯求解器。若只追求存在性，已有的电流局部性界 <https://arxiv.org/abs/2605.24130> 结合稠密抽样已能给出稀疏近似。这里的目标是在近线性工作内找到支撑和系数。

## 2　一个带符号矩阵的拟合引理

设 $G$ 有 $m$ 行 $n$ 列，$W\ge0$ 各行和为一，每列都非零，满足
$$
             \max_j\sum_i G_{ij}^2/W_{ij}\le B^2,\qquad B\ge1,      \tag{2}
$$
零分母要求分子为零，此项记零。按列 Cauchy 再按行求和，$\|\,|G|\,\|\le B$。只需能高精度乘 $G,G^\top$，以及对每个正的 $a$，能稀疏近似以下非负收缩
$$
      w=W^\top a,\qquad K(a)_{ij}=\sqrt{a_i/w_j}\,W_{ij}.          \tag{3}
$$
调用只要求 $a_i$ 在 $[1/(2m),3]$ 内、误差为逆多项式，近似非负。行权允许自适应。给定 $0<\tau\le1/2$，用 $\operatorname{poly}(p,B,1/\tau)$ 次调用及每次与维数和历次输出大小线性相关的额外工作，得到稀疏 $X$ 使
$$
             \|G-X\|\le\tau,\qquad \|\,|X|\,\|\le O(B^2/\tau).    \tag{4}
$$
这里 $p$ 也覆盖 $\log B$。先说明精确算术版本。

### 2.1　对一个矩阵测试给出稀疏回应

任取迹一半正定矩阵 $Y$，用 $u_i,v_j$ 表示其 Gram 向量，分属前 $m$ 和后 $n$ 个编号。记 $c_{ij}=\langle\widehat u_i,\widehat v_j\rangle$ 为单位方向的内积，零向量的方向取零。令
$$
 a_i=\|u_i\|^2+1/m,\quad
 T=\sum_{ij}G_{ij}\langle u_i,v_j\rangle,\quad
 R_0=\sum_{ij}K(a)_{ij}\|u_i\|\|v_j\|c_{ij}^2 .
$$
有
$$
 |T|^2\le B^2\sum_{ij}W_{ij}\|u_i\|^2 c_{ij}^2
 \le B^2 \sum_{ij} W_{ij}\sqrt{a_i}\|u_i\| c_{ij}^2.                \tag{5}
$$
第一步使用 (2) 和 $\sum_j\|v_j\|^2\le1$。为使最后一项也带上 $\|v_j\|$，保留第一次 Cauchy 后的列和。写 $d_j=\sum_i W_{ij}\|u_i\|^2 c_{ij}^2$。再次 Cauchy 给出更有用的式子
$$
 |T|^2\le B^2\left(\sum_j\|v_j\|\sqrt{d_j}\right)^2
 \le B^2\left(\sum_j\|v_j\|\sqrt{w_j}\right)
         \left(\sum_j\|v_j\|d_j/\sqrt{w_j}\right)
 \le 2B^2 R_0.                                                    \tag{6}
$$
最后一步用 $\sum_j w_j\le2$。取 $\lambda=32B^2/\tau$。理想回应为 $X_0=\lambda K(a)\circ c$，逐项相乘。令 $\mathcal D(M)$ 为以 $M,M^\top$ 作非对角块的对称矩阵。则
$$
 \langle Y,\mathcal D(G-X_0)\rangle
    =2(T-\lambda R_0)\le B^2/\lambda,\qquad
 \|\,|X_0|\,\|\le\lambda .                                        \tag{7}
$$
这是只需要非负表的原因。每个位置的符号由当前测试的方向产生，不查询 $G_{ij}$。

### 2.2　怎样读出测试的方向

用 $\zeta=\tau/(10^5\lambda)$。先对 $Y^{1/2}$ 的行作共同随机符号投影到 $O(\zeta^{-2}\log((m+n)/\xi))$ 维，得到短向量。条件于本轮之前的历史，以至少 $1-\xi$ 的概率同时保持行长相对误差 $\zeta$，单位内积加性误差 $10\zeta$。对原单位向量及其两两和差用 JL 即得。以短向量计算 $a'$ 和 $c'$。$a',W^\top a'$ 同时逐项相差至多 $3\zeta$ 的相对误差，故 $|K(a')-K(a)|\le10\zeta K(a)$ 逐项成立。调用 (3) 得非负 $\widehat K$，算子误差 $\zeta$。只在其支撑上写
$$
                          X_i=\lambda\widehat K\circ c'.
$$
对任意矩阵 $M$，$\|M\circ c'\|\le\|M\|$。把每个坐标送到该坐标乘相应单位方向，再在两侧之间作用 $M\otimes I$ 即得。因而 $\|X_i-X_0\|\le 25\lambda\zeta$，且 $\|\,|X_i|\,\|\le2\lambda$。代回 (7) 测试值至多 $\tau/8$。这里比较的是原测试 $Y$，没有对依赖随机投影选出的矩阵套用独立性。

### 2.3　同时覆盖所有输入

设 $M_i=\mathcal D(G-X_i)$，初始 $S_0=0$。每轮先用 $Y=\exp(S_{i-1})/\operatorname{tr}\exp(S_{i-1})$ 构造回应，再令 $S_i=S_{i-1}+\alpha M_i$。取 $H=4\lambda$，$\alpha=\tau/(8H^2)$，轮数 $q=\lceil 8\log(m+n)/(\alpha\tau)\rceil$。因 $\|M_i\|\le H$，Golden–Thompson 和 $e^x\le 1+x+x^2$ 在 $|x|\le1$ 上给出
$$
 \log\operatorname{tr}\exp S_q
 \le\log(m+n)+q(\alpha\tau/8+\alpha^2H^2).
$$
故 $\lambda_{\max}(S_q)/(\alpha q)\le 3\tau/8$。对称扩张的最大特征值正好是对应算子范数，平均 $X=q^{-1}\sum_i X_i$ 满足 (4)。对实际调用逐轮条件并合。

**精度。** $\|S_i\|\le q\alpha H=:U$ 为多项式量，$Y$ 每行对应的 Gram 长度至少 $e^{-U}/\sqrt{m+n}$。可用 Taylor 多项式乘 $\exp(S_i/2)$ 到 $e^{-O(U+p+\log(1/\zeta))}$ 精度，次数 $O(U+p+\log(1/\zeta))$，常数取足够大。用投影后全部长度平方和归一化，长度和方向的误差只改变上述绝对常数。若每个矩阵乘法误差至多 $2^{-b}$ 倍输入范数，按多项式逐次相乘，累积误差至多 $2^{-b}(2+U)^{O(U+p+\log(1/\zeta))}$ 乘初始向量范数。取多项式位数即可。对 $a'$ 取二进近似，$\widehat K$ 支撑上的最终系数也舍到公共网格，保证额外 Frobenius 误差至多 $\lambda\zeta$。可把投影精度再提高常数倍，仍在 (7) 后的预算内。每轮保留舍入后的实际回应，防止递推分母增长。给 (3) 和求解器分配同样的总失败预算。

## 3　给梯度找到非负表

固定 $t>0$，写 $P_t=(I+tL)^{-1}$，$G_t=\sqrt t\nabla P_t$。$P_t$ 非负且保常数。对边 $e=uv$ 和点 $j$ 取
$$
          W_{ej}=\tfrac14(P_t(u,j)+P_t(v,j)+2/n).
$$
这是行随机矩阵。对 $z=P_t\mathbf e_j$ 逐边用
$$
 \frac{(z_u-z_v)^2}{z_u+z_v+2/n}
 \le(z_u-z_v)(\log(z_u+1/n)-\log(z_v+1/n)).
$$
乘 $t C_e$ 并求和，得到
$$
  \sum_e (G_t)_{ej}^2/W_{ej}
   \le 4(\mathbf e_j-z)^\top\log(z+\mathbf1/n)
   \le4\log(n+1).                                                 \tag{8}
$$
这一步也见[调和基的对数测试](../paper_inverse_frame/curve_harmonic_records.md)。小的均匀项避免依赖最小转移概率。

用[有向消元第 5 节](../research_polylog_maxflow/curve_feedback.md)实现 (3)。$E$ 每行在边的两端各放一半。$W$ 是 $EP_t$ 与均匀核各一半。对前者取近似，均匀核的偏置版是乘积耦合，直接用该文第 4 节的圆周平移法。合并时按各自出口度除以总出口度的平方根比例右乘，再各乘 $1/\sqrt2$，两个误差至多相加。出口度由一次 $P_t E^\top a$ 求解得到，相对精度取调用误差的百分之一即可。均匀核可在总质量乘 $n$ 后作整数平移。$G_t$ 及转置的乘法也只需静态求解。故 (4) 在任意正电导图上适用。

## 4　积分和显式单层矩阵

逐个非零特征值有
$$
   J=\int_{-\infty}^{\infty} G_{e^u}G_{e^u}^\top\,du,\qquad
   f_\mu(u)=e^u\mu/(1+e^u\mu)^2 .
$$
标量积分为一，且 $|f'_\mu|\le f_\mu$。用 $c_{\min}/n^2\le\mu\le2\sum_e c_e$，取二次幂端点使下端 $t_{\min}\mu\le\epsilon/32$、上端 $t_{\max}\mu\ge32/\epsilon$ 对所有非零特征值成立。两端尾和至多 $\epsilon/16$。中间长度为 $s=O(p+\log(1/\epsilon))$。按对数步长至多 $\epsilon/32$ 作左端矩形积分，误差至多 $e^{\epsilon/32}-1$。可以用公比 $1+2^{-b}$ 的二进有理网格，末段截到上端。

每个节点用 $\tau=\epsilon/(64(1+s))$ 的 (4)，得到 $X_t$。因 $\|G_t\|\le1/2$，替换一项的误差至多 $\tau+\tau^2$。乘步长求和，得到 $\|J-XX^\top\|<\epsilon/2$，其中 $X$ 把 $X_t$ 乘步长平方根后横向拼接。$\|\,|X|\,\|^2\le O(sB^4/\tau^2)$。步长和平方根可再舍到多项式位，保留误差余量。这给出了两层形式。

要显式单层，对每列作带符号的乘积耦合。直接使用一般列的 $\ell_1$ 边际，度矩阵可能太大。先作共同的对角缩放。

写 $V=|X||X|^\top$，取已知 $H\ge\max(1,\|V\|)$，令 $v=\sum_{i=0}^{\lceil\log_2(2m)\rceil}(V/(2H))^i\mathbf1$，则 $Vv\le2Hv$。对每列改用 $y=\operatorname{diag}(v)|x|$，按[有向消元第 4 节](../research_polylog_maxflow/curve_feedback.md)的圆周平移法稀疏 $yy^\top$，只在支撑上操作，度为 $\|y\|_1 y$，精度 $\rho=\epsilon/(8H)$。取与转置的均值，再乘回该列的左右符号并在两侧除以 $v$。对任意测试向量 $z$，按度的归一化误差给出总二次型误差至多
$$
        \rho\sum_i z_i^2(Vv)_i/v_i\le 2\rho H\|z\|^2 .
$$
稀疏后的无符号和仍把 $v$ 送到 $Vv$，从而支配 $|Z|$ 且范数至多 $2H$。可用二次幂 $H$ 与定点 $X$ 精确计算 $v$，位数只乘对数倍。总工作按全部列支撑乘多项式计。至此得到 (1)。

## 5　对稀疏查询的实际含义

按[按列抽样第 2 节](../research_polylog_maxflow/curve_packets.md)对 $Z$ 作预处理。对任意看完表后指定的 $k$ 项输入 $x$，用
$$
     \operatorname{poly}(p,1/\epsilon)(1+k+\|x\|^2/\eta^2)
$$
工作，以高概率得到稀疏读数，所有坐标的误差同时至多 $\eta+\epsilon\|x\|$。对 $I-Z$ 同样成立。更精确地，未被抽样误差覆盖的偏差向量总平方至多 $\epsilon^2\|x\|^2$，故误差超过 $2\eta$ 的位置至多 $\epsilon^2\|x\|^2/\eta^2$，位置未知。表是对所有输入同时成立，查询抽样用新随机位。

当 $\|x\|/\eta=\Theta(\sqrt k)$，直接令 $\epsilon=O(1/\sqrt k)$ 要付出关于 $k$ 的多项式预处理代价。即使 $x$ 完全是环流，$Zx$ 也未必为零。故还没有一般图高精度逐项查询、按真实输出能量计费的保证或动态改权结论。下一步的验收点是能否以同阶工作找出遗漏位置，或给出误差本身可继续抽样的表示。

[小图程序](checks/curve_signed_fit.py)直接使用稠密矩阵核对几何恒等式，另测圆周耦合、非对称接回误差、加权缺边网格上的拟合与积分。没有实现文献的全局稀疏化子程序，也没有实测理论运行时间。
