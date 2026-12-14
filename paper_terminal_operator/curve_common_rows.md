# 用少量稀疏求解，为整个输入空间选择同一批行

[反向访问分解](../paper_resistance_basis/curve_reverse_landmarks.md) · [单次终端查询](curve_harmonic_read.md) · [终端电路](curve_terminal_circuit.md) · [程序](checks/curve_common_rows.py) · [记录](evidence/curve_common_rows.txt)

**候选算法引理，待独立复核。** 输入空间有 $q$ 维，输出维数可远大于 $q$。已知对任何单位输入，输出的一范数至多 $L$。逐个求所有基向量可能付出 $q$ 倍代价。本页用矩阵乘权选测试分布，每轮只求少数向量。验收时用最小二乘残差，在看过支撑后仍能低成本计算损失矩阵的乘法。

## 1　接口

令 $M\in\mathbb R^{n\times d}$ 有满行秩，$Z\in\mathbb R^{d\times q}$ 只在 $b$ 个行编号 $B$ 上非零，已知
$$
          M^\top X=Z,\quad D=MM^\top,\quad
          I/K\preceq D\preceq K I,\quad
          \|Z\|,\|X\|\le K,\quad \|X\|_{2\to1}\le L .
$$
取 $K,L\ge 1$。$X$ 不显式给出。设 $p$ 覆盖输入规模和失败率倒数的对数及精度位数。取 $0<\epsilon\le1/2$。假定

* $Z$ 在已知支撑上的双向乘法费用为 $T$。
* 给任意 $S\subseteq[n]$，可以按 $(1+b+|S|)\operatorname{poly}(p,K,1/\nu)$ 工作取得 $M_{SB}$ 和 $D_{SS}$ 的算子误差 $\nu$ 近似表，后者对称。表可双向乘向量，费用同阶。近似要对自适应集合合格。
* 给向量 $g$，可得到稀疏 $w$，使 $\|w-Xg\|\le\nu\|g\|$，支撑和工作至多 $(T+1+b+q+L^2)\operatorname{poly}(p,K,1/\nu)$。允许每次用新随机位。

则能在 $(T+1+b+q+L^2)\operatorname{poly}(p,K,1/\epsilon)$ 工作内，以高概率找到一个支撑 $S$ 和一个固定线性电路 $V$，电路正反运行费用同阶，满足
$$
          \operatorname{supp}_{\rm row} V\subseteq S,\qquad
                       \|V-X\|\le\epsilon .                         \tag{1}
$$
这里使用表的精度倒数均至多 $\operatorname{poly}(K,1/\epsilon)$。若单次求解返回很多行，总能只保留绝对值最大的 $O(L^2/\nu^2)$ 行。因为单位输入的真解按幅度排序，第 $k$ 个至多 $L/k$，从而丢弃部分的二范数至多 $L/\sqrt k$。对近似解使用最佳稀疏截断，按三角不等式再损失两倍求解误差。故 $|S|\le L^2\operatorname{poly}(p,K,1/\epsilon)$。

## 2　可读的损失

用 $M_S$ 表示 $M$ 的整行限制，$I_S$ 表示从全向量中抽取这些行。定义
$$
 U_S=D_{SS}^{-1}M_{SB} Z_B,\qquad
 E_S=Z_B^\top Z_B-Z_B^\top M_{SB}^\top D_{SS}^{-1}M_{SB} Z_B .      \tag{2}
$$
空集取第二项为零。对任意 $g$，
$$
 g^\top E_Sg
  =\min_u\|Zg-M_S^\top u\|^2
  =\|M^\top(X-I_S^\top U_S)g\|^2 .
$$
所以 $0\preceq E_S\preceq K^2I$，增加行只使损失下降。若已知 $S$ 外真解很小，取 $u=I_S Xg$ 作候选，有
$$
 E_S\preceq K X^\top(I-I_S^\top I_S)X,\qquad
 \|X-I_S^\top U_S\|^2\le K\|E_S\| .                               \tag{3}
$$
特别要用 $D_{SS}$。改用 $M_{SB}M_{SB}^\top$ 会丢掉 $B$ 之外应取零的约束。

设 $\zeta=\epsilon^2/(100K)$，$\nu=\zeta/(1000K^6)$。在 (2) 中换成近似表，逆用步长 $1/(2K)$ 的零初值 Richardson 迭代，固定步数 $O(K^2\log(2K/\nu))$ 使其距近似表的精确逆至多 $\nu$。所有主块最小特征值至少 $1/K$。逆扰动公式给出总逆误差至多 $3K^2\nu$。代入乘积，用 $\|M_{SB}\|\le\sqrt K$ 和 $\|Z_B\|\le K$ 得 $\|\hat E_S-E_S\|,\|\hat U_S-U_S\|\le\zeta$。$\hat E_S$ 对称。以后使用这张固定电路，不把近似误差随外层乘法次数逐项累加。

## 3　对一份密度矩阵选行

给任意半正定 $Y$，迹为一，能用 $Y^{1/2}$ 乘向量。令 $J$ 为 $q\times r$ 独立符号矩阵除以 $\sqrt r$，$r=O(p)$，$G=Y^{1/2}J$。由随机符号投影的长度保证，以指定高概率，同时对 $XY^{1/2}$ 和 $Y^{1/2}$ 的所有行，乘 $J$ 后的长度平方在原值的 $[1/2,2]$ 内。可以对任一固定行用符号和的次高斯尾界，再对 $r$ 个独立平方的均值用 Bernstein，最后对行并合。这里只需常数精度。

对 $G$ 的每列调用稀疏求解器，精度 $\theta=\sqrt{\zeta/(100K)}$，将输出支撑取并为 $S$。允许实际测试矩阵 $\tilde G$ 有 $\|\tilde G-G\|_F\le\theta/(10K)$ 误差，求解精度和截断合计按 $\theta$ 计。$\|G\|_F\le\sqrt2$，故
$$
 \|(XG)_{\bar S}\|_F\le \theta\|\tilde G\|_F+K\|\tilde G-G\|_F
                         \le 3\theta .
$$
投影保证逐行成立，故即使 $S$ 依赖测试，仍有
$$
             \langle Y,E_S\rangle\le K\|(XY^{1/2})_{\bar S}\|_F^2
                             \le18K\theta^2\le\zeta .               \tag{4}
$$
这是对所有行同时保持长度的用途。只保持整张矩阵的 Frobenius 范数不够。

## 4　让同一批行服务所有方向

令 $H=4K^2$，$\alpha=\zeta/(2H^2)$，$m_0=\lceil 2\log(2q)/(\alpha\zeta)\rceil$。累计矩阵 $A_0=0$。第 $j$ 轮用 $Y_j=\exp(A_{j-1})/\operatorname{tr}\exp(A_{j-1})$ 选 $S_j$，取
$$
             C_j=\hat E_{S_j}+\zeta I,\qquad A_j=A_{j-1}+\alpha C_j .
$$
由 (4) 有 $E_{S_j}\preceq C_j\preceq HI$ 且 $\langle Y_j,C_j\rangle\le3\zeta$。按[带符号拟合第 2.3 节](curve_signed_fit.md)同一迹势论证，Golden–Thompson 及 $e^x\le1+x+x^2$ 给出
$$
       \log\operatorname{tr}\exp A_{m_0}
           \le\log q +m_0(3\alpha\zeta+\alpha^2H^2).
$$
取 $S=\bigcup_j S_j$。由 (2) 的单调性，
$$
             E_S\preceq m_0^{-1}\sum_j E_{S_j}
                        \preceq A_{m_0}/(m_0\alpha)\preceq4\zeta I .
$$
**最终在并集上重新做一次 (2)**，令 $V=I_S^\top\hat U_S$，由 (3) 得 (1)。可以用完即弃各轮测试电路。

计算 $G$ 时对 $\exp(A_{j-1}/2)$ 作 Taylor 乘法。实际直接将未经归一化的各列送进稀疏求解器。分析时把输入和实际得到的输出同时除以真实迹的平方根。因为相对误差和坐标支撑在这个共同缩放下仍成立，不要求求解器本身是线性的。$\|A_j\|\le m_0\alpha H$ 是多项式，且 $A_j\succeq0$，归一化前的分母不会指数小。取 $O(m_0\alpha H+p+\log(K/\theta))$ 项并留多项式位，确保除以真实迹平方根后的绝对误差满足第 3 节。计算无须显式形成 $q$ 阶矩阵。每次乘 $A_j$ 至多调用 $j$ 张小表，内层的迭代次数也是多项式。按历史条件化随机投影和求解器成功事件。两类表都可以采用固定定点线性电路，实际求值舍入另留常数比例误差。若 $Z$ 由几项相消得到，须在合并后达到所需算子精度，不能先按大项的相对误差截断。
