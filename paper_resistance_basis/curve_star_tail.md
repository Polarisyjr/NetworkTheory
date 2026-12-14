# 按系数分配精度，控制剩余散度的支撑与能量乘积

[每列平方倒数支撑](curve_star_rows.md) · [单次终端求解](../paper_terminal_operator/curve_sparse_lift.md) · [有效电阻基](curve_resistance_basis.md) · [核查](checks/curve_star_rows.py) · [记录](evidence/curve_star_rows.txt)

**条件推论，待复核。** 先给出一个同时控制能量与运输费的稀疏基，再对单次需求给出多对数精度下的支撑界。后者允许每次重新选列，与[所有终端需求共用电路](../paper_terminal_operator/curve_sparse_lift.md)的量词不同。

## 1　一个可显式写下的稀疏需求基

沿用[前稿](curve_star_rows.md)的 $p,P,Y,\widehat Y,V,H$。$T(b)$ 是按有效电阻平方根计价的点对运输费，$E$ 是原图最小能量。$Y$ 与 $\widehat Y$ 的逆均在平衡需求上取。取
$$
       a=\lceil\sqrt{p\log_2(2+p)}\rceil,\qquad
       \epsilon=2^{-a-4},\qquad A=\exp(O(\sqrt{p\log(2+p)})).
$$
在 $(m+n)A$ 工作内得到固定 $\widehat Y$，每列仅 $A$ 项，对所有平衡需求同时有
$$
 \|\widehat Y^{-1}b\|^2\asymp E(b),\qquad
       T(b)/P\le\|\widehat Y^{-1}b\|_1\le A T(b).                  \tag{1}
$$
其中 $\asymp$ 表示绝对常数倍。

由 $Y^\top L^\dagger Y=G$ 的谱界与前稿的逼近，二范数等价且 $\widehat Y$ 满列秩。每列 $\hat y_v$ 有显式星形运输方案，费用由 Cauchy 至多
$$
  s_v\sum_w a_{vw}\sqrt{R_{vw}}
        \le \left(s_v^2\sum_w a_{vw}\right)^{1/2}
             \left(\sum_w a_{vw}R_{vw}\right)^{1/2}\le P .
$$
这给 (1) 的一范数下界。由[反向访问分解](curve_reverse_landmarks.md)对点对求和，$\|Y^{-1}b\|_1\le P T(b)$。令 $N=I-Y^{-1}\widehat Y$，则
$\|N\|\le2\epsilon$ 且 $\|N\|_{1\to1}\le P$。取 $j=\lceil(p+1)/a\rceil$，前 $j$ 项的 Neumann 和在一范数下至多 $P^{O(j)}$，余项一范数算子至多 $\sqrt n(2\epsilon)^j/(1-2\epsilon)\le1$。代入 $\widehat Y^{-1}=(I-N)^{-1}Y^{-1}$ 即得。

这个基给出一个精确线性流 $V\widehat Y^{-1}b$。它在固定辅助图上可行，平方能量至多 $O(E(b))$，按**原图电阻距离**计的运输费至多 $A T(b)$。可以按层前推求全向量。每层对角块左乘缩放矩阵后是 $G_i$ 的 $O(\epsilon)$ 算子扰动，故可用固定步长迭代至指定位数。物理量前推至多经过 $O(\log n)$ 层，每层尺度比至多 $2^{O(p)}$，每步多保留 $O(p^2)$ 位可吸收误差。整图一次作用费用为 $(m+n)A$。不能由 (1) 推出只看 $t$ 行就能精确解稠密的逆。

## 2　单份需求的稀疏近似流

独立于第 1 节，现在取目标 $0<\eta\le1/4$。允许 $(m+n)P_\eta$ 工作预处理和 $(1+t)P_\eta$ 工作查询。在一张预先固定、满足 $L_H\preceq P L$ 的辅助图中，对于任意事后给定的 $t$ 项平衡需求 $b$，可以高概率找流 $z$ 和剩余需求 $r=b-F_Hz$，使
$$
 \begin{gathered}
    \|z\|^2\le16 E(b),\qquad E(r)\le\eta^2 E(b),\\
    |\operatorname{supp}z|+|\operatorname{supp}r|\le P t/\eta^2,
    \qquad |\operatorname{supp}r| E(r)\le P t E(b).                 \tag{2}
 \end{gathered}
$$
此处 $P$ 只依赖位数等对数参数。查询的**工作量**仍可有 $1/\eta$ 的更高次幂。若 $b=0$ 则直接返回。

令 $x=Y^{-1}b$。由反向访问界和能量界，$\|x\|_1\le P\sqrt{tE(b)}$，$\|x\|\le1.5\sqrt{E(b)}$。先按[单次终端求解第 3 节](../paper_terminal_operator/curve_sparse_lift.md)得到 $\|v_0-x\|\le(\eta/100)\sqrt{E(b)}$。取
$$
             s=\left\lceil(100P/\eta)^2t\right\rceil ,
$$
保留 $v_0$ 的最大 $s$ 项为 $v$，必要时取全部。$x$ 丢掉最大 $s$ 项以外的部分的二范数至多 $\|x\|_1/\sqrt s$。用最佳截断和三角不等式得
$$
 \|v-x\|\le 3\eta\sqrt{E(b)}/100,\quad
 \|v\|\le 2\sqrt{E(b)},\quad
 \|v\|_1\le \|x\|_1+\sqrt{s}\|v-x\|\le P'\sqrt{t E(b)} .             \tag{3}
$$
最后一步只在 $v$ 的支撑上应用 Cauchy。

**按幅度分档。** 将非零 $v$ 按二次幂分为至多 $J\le P$ 档，每档最大幅度不到最小幅度的两倍。为限定档数，可先丢掉低于 $\eta\|v\|/(100n)$ 的项，额外误差至多 $2\eta\sqrt{E(b)}/100$。零向量不需分档。对每档向量 $v_j$ 令 $s_j$ 为其支撑大小，取
$$
          \epsilon_j=\min\left(\frac14,\frac{\eta\|v\|}{20J\|v_j\|}\right)
$$
再向下舍至相邻二次幂。预处理只需 $\eta/(40J_{\max})$ 附近到 $1/4$ 之间的所有档位，对**同一套** $Y$ 构造前稿 (1) 的逼近，边编号分开。图谱代价相加只付 $P$。输出拼在不同编号上的 $V_j v_j$，$V_j$ 是对应精度的边表。由 (3) 及 $\|L^{\dagger/2}Y\|<2$，
$$
     \sqrt{E(r)}
        \le 2\|x-v\|+\sum_j\epsilon_j\|v_j\|
        \le\eta\sqrt{E(b)}.
$$
能量由 $\|V_j\|\le\sqrt2$ 及各档支撑不交得出。边数至多
$$
    P\sum_j s_j/\epsilon_j^2
       \le P'\left(s+\frac{J^2\sum_j s_j\|v_j\|^2}{\eta^2\|v\|^2}\right)
       \le P''t/\eta^2 .
$$
这里 $s_j\|v_j\|^2\le4\|v_j\|_1^2$，且 $\|v\|\ge\sqrt{E(b)}/2$，后者由 $x^\top Gx=E(b)$ 和误差得出。每边至多贡献两个残差点，得 (2)。

## 3　下一步的界线

(2) 将分档支撑增加与能量下降配平。假设在一张新抽取的小终端图上表示 $r$，可进一步得到一个**无偏**的稀疏剩余需求。记 $u=|\operatorname{supp}r|$，取[粗终端图](../paper_graph_recovery/curve_terminal_graph.md)的归一化散度 $F$，在原图点上补零。存在 $F y=r$，$\|y\|^2\le P E(r)$ 且列数 $d\le Pu$。可取小图电流，以下写精确算术。对每个非零 $y_j$ 独立以 $p_j=\min(1,t y_j^2/\|y\|^2)$ 保留并除以概率，记为 $\tilde y$，令 $\tilde r=F\tilde y$。零输入单独处理。期望保留不超过 $t$ 项，且
$$
 \mathbb E\tilde r=r,\quad
 \operatorname{Cov}(L^{\dagger/2}\tilde r)
          \preceq P\eta^2 E(b)I/t,\quad
 \mathbb E E(\tilde r)\le P E(b).                                  \tag{4}
$$
每项方差至多 $\|y\|^2/t$，$\|L^{\dagger/2}F\|^2\le P$。取迹时用秩至多 $u$ 及 (2)。相同协方差界也适用于 $F_G^\top L^\dagger\tilde r$，其中 $F_G$ 是原图的归一化散度。

(4) 对固定线性后续算子可直接使用。第 2 节需要根据看到的需求重新选系数及精度。不能假设下一轮残差算子独立于本轮抽样，也不能从协方差直接推出下一轮的均值下降。单靠 (2) 也未界定精确消除所有残差时的总支撑。尚未得到逐项高精度加性查询或最大流时间界。
