# 整组终端共用稀疏辅助流，允许小能量的散度残差

[逐列稀疏的消元](../paper_resistance_basis/curve_sparse_pivots.md) · [共同选行](curve_common_rows.md) · [原终端电路](curve_terminal_circuit.md) · [单点对捷径](../research_polylog_maxflow/curve_resistance_paths.md) · [程序](../paper_resistance_basis/checks/curve_sparse_pivots.py) · [记录](../paper_resistance_basis/evidence/curve_sparse_pivots.txt)

**条件候选推论，待独立复核。** 多对需求一起送出时，各自的短路可能挤在同一条边上。这里改用固定图中的消元列。每个终端集只选其中少量列，列的合计系数控制能量。所付代价是允许剩下一个需求，其最小能量很小。此处给出的较短证明可以避开原终端电路对带符号拟合及有向消元的依赖。

## 1　结论

给静态无向正电导图，$E(b)=b^\top L^\dagger b$。参数和求解器模型同[消元列](../paper_resistance_basis/curve_sparse_pivots.md)，记 $P=\operatorname{poly}(p)$，$P_\epsilon=\operatorname{poly}(p,1/\epsilon)$，$0<\epsilon\le1/2$。用 $(n+m)P_\epsilon$ 工作预处理得到固定图 $H$，$F_H$ 为其归一化散度，$F_HF_H^\top\preceq P L$。事后给任意 $t$ 个终端 $T$，用 $(1+t)P_\epsilon$ 工作取出 $H$ 的至多 $(1+t)P_\epsilon$ 条边，以及同规模的线性电路 $V_T$。以高概率，对全部支撑在 $T$ 的平衡需求同时满足
$$
               \|V_T b\|^2\le 16 E(b),\qquad
               E(b-F_H V_T b)\le\epsilon^2 E(b).                  \tag{1}
$$
残差支撑在终端和选中边的端点上，可能含非终端。电路可以同时输出其稀疏条目。还能在相同工作界内构造一张固定对称电路，二次型在 $1\pm\epsilon$ 内估计所有终端需求的能量。

对单次给定的 $b$ 若允许求出的流随 $b$ 非线性变化，不需粗终端图及共同选行。分量分别处理。以下只写非平凡连通图。

## 2　所有用到的子块都能直接读

取[逐行稀疏电势](../paper_inverse_frame/curve_resolvent_frame.md)的 $B$，在平衡需求上 $\|B^\top b\|^2$ 与 $E(b)$ 在 $P$ 倍内。用[消元列第 1 节](../paper_resistance_basis/curve_sparse_pivots.md)的固定层版本，给定精度 $\rho$，得到
$$
 Y=LW,\quad G=W^\top Y,\quad
 \|L^{\dagger/2}(\widehat Y-Y)\|\le\rho,\quad \widehat Y=F_H V .
$$
沿用实际二进缩放的 $W$。定义
$$
       M=Y^\top B,\qquad D=MM^\top,\qquad x(b)=G^{-1}W^\top b.
$$
因 $W$ 在模常数的势空间中为基，$Yx(b)=b$，$M^\top x(b)=B^\top b$ 且 $E(b)=x(b)^\top Gx(b)$。按[反向访问界](../paper_resistance_basis/curve_reverse_landmarks.md)，对 $t$ 项输入有
$$
       \|x(b)\|\le 1.5\sqrt{E(b)},\qquad \|x(b)\|_1\le P\sqrt{tE(b)} .
$$
对任意 $a$，$\|M^\top a\|^2$ 在 $P$ 倍内逼近 $a^\top G a$，故 $D$ 的谱在 $[1/P,P]$。

直接形成 $\widehat M=\widehat Y^\top B$，每行至多 $P_\rho$ 项，$\|\widehat M-M\|\le P\rho$。$P$ 可先统一放大，使 $\widehat D=\widehat M\widehat M^\top$ 和 $D$ 的误差也至多 $P\rho$。$\widehat M$ 的绝对值矩阵范数至多 $\sqrt{P_\rho}\|\widehat M\|$，由逐行 Cauchy 即得。对任意行集 $S$，读出 $\widehat M_{S:}$ 全部条目并给用到的中间列重新编号。由此可在 $(1+|S|+|J|)P_\rho$ 工作中得到 $\widehat M_{SJ}$ 和 $\widehat D_{SS}$ 的乘法，后者使用所有中间列。没有要求 $D$ 本身显式稀疏。

还可直接取得 $G$ 的近似。每层取 $\widehat Y$ 在同层消元点上的主块，左乘这些点的缩放对角阵，最后与转置取平均，拼成分块对角 $\widehat G$。因为 $W_v$ 在该层边界上恰为 $s_v e_v$，且对应的所有列都支撑在该边界，未对称化前的块正是 $W_i^\top\widehat Y_i$。因此 $\|\widehat G-G\|\le 2\rho$，取任意主块只需读入选编号对应的原列。

## 3　取出系数电路

先讲单个输入。按[单次终端算法第 4 节](curve_harmonic_read.md)的第一次迭代，在上面的 $\widehat M,\widehat D$ 上从零起步。对目标相对误差 $\nu$，将 $P\rho$ 压到 $\lambda=\nu^2/(10^6P^{20})$ 以内。令 $z=B^\top b$，$\tau=\lambda\|z\|/\sqrt t$，$z=0$ 时直接返回。每步用[列抽样](../research_polylog_maxflow/curve_packets.md)求
$$
                 v+(\widehat M z-\widehat D v)/(2P)
$$
的逐项 $\tau$ 近似，再软阈值 $2\tau$。真实仿射迭代收缩因子至多 $1-1/(4P^2)$。对送入抽样的精确向量 $a$，阈值输出 $v^+$ 满足
$$
     \|v^+-x\|^2\le\|a-x\|^2+6\tau\|x\|_1.
$$
由上节各界和 $Dx=Mz$，迭代 $O(P^2\log(P/\lambda))$ 步即得 $\|v-x(b)\|\le\nu\sqrt{E(b)}$。迭代范数至多 $P\sqrt E$，每步支撑至多 $tP_\nu$，列抽样费用同阶。矩阵乘法电路的绝对值范数允许依赖 $1/\nu$ 的多项式。以上只用 $\widehat M$ 的显式稀疏表。

再讲整组需求。按[粗终端图](../paper_graph_recovery/curve_terminal_graph.md)取 $F_*$，列数 $q\le tP$，满足
$$
              S_T/\kappa\preceq F_*F_*^\top\preceq\kappa S_T,
                 \qquad \kappa\le P .
$$
在全图补零。定义 $Xg=x(F_*g)$，$Z_0=B^\top F_*$，有 $M^\top X=Z_0$。$Z_0$ 的非零行局限于 $B$ 的终端行接触的至多 $tP$ 个编号 $J$，$\|X\|\le 1.5\sqrt\kappa$，$\|X\|_{2\to1}\le P\sqrt{t\kappa}$。上面的单次求解和第 2 节的直接读块满足[共同选行引理](curve_common_rows.md)的全部乘法接口。对不同所需精度可统一使用最低误差的表，$\rho^{-1}$ 仍至多 $P_\epsilon$。

取 $\gamma=\epsilon/100$，令选行目标误差为 $\gamma/\sqrt\kappa$。由该引理的主块最小二乘构造，得到 $|S|\le tP_\epsilon$ 及只通过 $Z_0$ 接收输入的电路。将其输入改为 $B^\top b$，即
$$
      v(b)=I_S^\top N_S\widehat M_{SJ}(B^\top b)_J ,
$$
其中 $N_S$ 是对 $\widehat D_{SS}^{-1}$ 的固定多项式逼近。由选行结论，$\|v(F_*g)-x(F_*g)\|\le\gamma\|g\|/\sqrt\kappa$。取满足 $F_*g=b$ 的最小范数解，有 $\|g\|\le\sqrt{\kappa E(b)}$，故
$$
         \|v(b)-x(b)\|\le\gamma\sqrt{E(b)},\qquad
         \|v(b)\|\le2\sqrt{E(b)}.                                 \tag{2}
$$
这个最小范数解只用于证明。无须先在小图上精确解出它。

## 4　把系数交给固定边表

取 $\rho\le\gamma$，输出 $V_T b=Vv(b)$，只读选中列的私有边。由 $\|V\|\le2$ 和 (2)，第一条能量界成立。又
$$
  \sqrt{E(b-F_HV_T b)}
    \le \|G\|^{1/2}\|x-v\|+\rho\|v\|
    \le (2\gamma+2\rho)\sqrt{E(b)} .
$$
这证明 (1)。用同一个 $v$，输出对称电路的二次型 $v^\top\widehat G v$，误差至多
$$
        2\rho\|v\|^2+\|G\|\|v-x\|(\|v\|+\|x\|)\le\epsilon E(b).
$$
输入先在各终端分量减均值即可在常数方向上为零。精度、门数和失败率按共同选行稿分配。构造只需静态近似 Schur 补、稀疏电势表、列抽样和分层引理。整组版本另需粗终端图和矩阵乘权。未用稠密调和梯度的拟合。

**能否精确修复。** 可以定量说明直接用[上一轮捷径](../research_polylog_maxflow/curve_resistance_paths.md)付多少。记 $r=b-F_HV_T b$，$u=|\operatorname{supp}r|$。取最优运输方案，可沿路径从正点直送负点；若支撑含环，沿环调整到某一项变零且费用不增，故有至多 $u$ 对。逐对改走捷径，归一化流的二范数至多其一范数，因而至多
$$
                A T(r)\le AP\sqrt{u E(r)}
                        \le AP\epsilon\sqrt{u E(b)} .
$$
这里用[有效电阻基](../paper_resistance_basis/curve_resistance_basis.md)的一范数界。这是存在性推算，未支付寻找最优运输方案的时间。$u$ 的上界含 $t$ 和 $1/\epsilon$ 的多项式，故不能据此主张精确修复仍只付常数或次多项式能量。继续对残差原样迭代也会扩张点支撑。尚未得到任意多点需求的高精度加性时间界或在线改权。
