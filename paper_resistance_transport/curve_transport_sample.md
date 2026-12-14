# 按需求配平消元表，精确送流与无偏压缩同时控制两种代价

[反向访问与运输费](../paper_resistance_basis/curve_resistance_basis.md) · [加权入口](../paper_resistance_basis/curve_star_rows.md) · [原来的剩余需求](../paper_resistance_basis/curve_star_tail.md) · [小图程序](checks/curve_transport_sample.py) · [数值记录](evidence/curve_transport_sample.txt)

**条件候选定理，待独立复核和查重。** 允许根据一份需求选辅助图。把消元点的势放进入口质量，按符号和大小分开，在每组内同时保留入口和出口总量。这样即使压缩改变了每个消元点连向哪些点，组合后的散度仍然相同。这个量词允许绕过逐列逼近的精度代价。

## 1　定理

给正电导连通无向图，拉普拉斯为 $L$，记
$$
 E(b)=b^\top L^\dagger b,\qquad d_{ij}=\sqrt{E(e_i-e_j)},\qquad
 T(b)=\min_{\operatorname{div} f=b}\sum_{i<j}|f_{ij}|d_{ij}.
$$
运输可用任意点对。$p$ 覆盖输入位宽、规模及失败率倒数的对数，$P$ 为可放大的 $\operatorname{poly}(p)$。采用[入口加权稿](../paper_resistance_basis/curve_star_rows.md)的求解、稀疏化和算术模型。

给一份平衡需求 $b$，以 $(m+n)P$ 工作得到至多 $nP$ 条带电导 $c_e$ 的边和物理流 $f$，高概率满足
$$
 \operatorname{div} f=b,\qquad L_c\preceq P L,\qquad
 A=\sum_e f_e^2/c_e\le P E(b),\qquad B=\sum_e |f_e|d_e\le P T(b).    \tag{1}
$$
边可以带重数。若事先完成[终端图](../paper_graph_recovery/curve_terminal_graph.md)预处理，对事后指定的 $u$ 项需求只需 $(1+u)P$ 工作，所有边都在支撑内。还可并入一张终端谱近似图并给新增边零流。

由此对任意正整数 $k$，再用 $(1+k)P$ 工作得到一份平衡随机需求 $b_*$，**每次**只用原支撑内至多 $2k$ 个点。条件于建表成功且固定所得表，令 $z=L^{\dagger/2}(b_*-b)$，有
$$
 \begin{split}
 &\mathbb E b_*=b,\qquad T(b_*)\le P T(b),\\
 &\mathbb E zz^\top\preceq \frac{P E(b)}{k} I,\qquad
 \mathbb E\|z\|^2\le \frac{P T(b)^2}{k}.                           \tag{2}
 \end{split}
$$
零需求直接返回零。第二行分别控制任意固定方向和全部方向之和。若取 $k$ 约为 $T(b)^2/E(b)$，则总能量只增加多对数倍。可以直接用表上的两个代价估计这个比值。单独从协方差取迹会付 $u$，这里可以远小于 $u$。

## 2　按实际消元势分组

先用整个输入图，不假设有终端图。按[电阻基](../paper_resistance_basis/curve_resistance_basis.md)取嵌套边界 $A_i$、消元集 $U_i$、精确 Schur 补 $S_i$、消元度 $d_v^i=(S_i)_{vv}$ 和缩放 $s_v\asymp 1/\sqrt{d_v^i}$。使用未正交化的 $Y=LW$，每列为 $s_v S_i e_v$ 在原图补零。令 $x=Y^{-1}b$，则
$$
 \|x\|^2\le P E(b),\qquad \|x\|_1\le P T(b),\qquad
 \lambda_v^i=\sum_{w\ne v}-(S_i)_{vw}d_{vw}^2\le P\quad(v\in U_i).
$$
第二式也可由[反向访问](../paper_resistance_basis/curve_reverse_landmarks.md)的两点界对最优运输求和得到。$x$ 可用 $G^{-1}W^\top b$ 计算，$G=W^\top LW$ 分层成块且条件数有常数界。各层只需多对数次接地求解和 Schur 乘法。

先以足够精度算出系数，记实际使用的消元势为 $a_v\simeq s_v x_v$，第 4 节处理舍入。每层去掉零项，其余按符号和 $|a_v|$ 的二次幂档分组。固定一组 $D$，取带符号的档底 $h$，使 $q_v=a_v/h\in[1,2)$。在本节理想式子中，其余入口取零。写 $K$ 为[入口加权第 2 节](../paper_resistance_basis/curve_star_rows.md)的含自返质量的边界转移表。它的非对角恰为 $-(S_i)_{vw}$。置
$$
 N_{vw}=\mathbf1_{v\in D}q_v K_{vw},\qquad
 \mathcal L(N)=\sum_{vw}N_{vw}(e_v-e_w)(e_v-e_w)^\top.
$$
于是 $\mathcal L(N)\preceq4L$，因为每条无向 Schur 边至多被计两次，每次乘不到二，且补零的 $S_i\preceq L$。另有
$$
 \operatorname{tr}(L^\dagger\mathcal L(N))\le 2\sum_{v\in D}\lambda_v^i\le P|D|,
 \qquad \mathcal L(N)_{vv}\le4d_v^i\quad(v\in A_i).               \tag{3}
$$

## 3　保留边际的作用

用[入口加权第 2、3 节](../paper_resistance_basis/curve_star_rows.md)的有向消元，取常数精度，在最后一次独立重抽边**之前**停下。入口权可整体除二再还原，最大值原理和两侧方差估计不变。先写无附加误差版本，所得非负表 $M$ 保留 $N$ 两边的边际，且 $\mathcal L(M)\preceq 2\mathcal L(N)$。这里用到的是两个测试势取相同值时的相对误差。普通归一化加性误差不能直接处理自返质量。

对每个非自返条目取 $c_{vw}=M_{vw}$，流为 $hM_{vw}$，从行端指向列端。因为整组只乘**同一个**数，
$$
 h(M\mathbf1-M^\top\mathbf1)
 =h(N\mathbf1-N^\top\mathbf1)
 =\sum_{v\in D}a_v S_i e_v .                                     \tag{4}
$$
自返质量在差中消失。若先压缩未加权的 $K$，再分别乘 $a_v$，出口需要的是 $M^\top a$，保存 $M^\top\mathbf1$ 不保证这个量。

记 $m_D=\sum_{v\ne w} M_{vw}$。理想表的非零行都在 $D$，故
$$
 m_D\le\sum_{v\in D}\mathcal L(M)_{vv}\le 8\sum_{v\in D}d_v^i.
$$
本组能量为 $h^2m_D\le 8\sum_{v\in D}a_v^2d_v^i$。本组运输费至多
$$
 |h|\sqrt{m_D\operatorname{tr}(L^\dagger\mathcal L(M))}
 \le P |h|\sqrt{|D|\sum_{v\in D}d_v^i}.
$$
为把最后一项换成一范数，在第 2 节分组时**再按 $d_v^i$ 的常数倍估计分二次幂档**，同组最大与最小度之比有常数上界。因此上式至多 $P\sum_{v\in D}|a_v|\sqrt{d_v^i}$。所有组的能量、运输费分别相加即得 (1)，谱代价按组数相加。即使每组重跑全图，层数和两个档数也都只用多对数。

## 4　用小流修复所有有限精度误差

按[入口加权第 3 节](../paper_resistance_basis/curve_star_rows.md)给组外入口极小正权，给内部点添加微小入口以补齐舍入，记实际平衡输入精确消元后的表为 $N'$。理想 $N$ 已使用舍入后的 $a_v$。可使 $\|N'-N\|_{\mathrm{entry},1}\le\xi$，其中下标指所有条目绝对值之和。输出 $M$ 保留 $N'$ 的边际，且 $\mathcal L(M)\preceq2\mathcal L(N)+\xi I$，常数可通过多留若干位吸收。保留**所有**非自返条目，包括组外小行。组外总质量至多 $\xi$，所以 $m_D$ 上界只多 $(1+n)\xi$，迹上界只多 $\xi\operatorname{tr}L^\dagger$。式 (4) 的散度误差一范数至多 $2|h|\xi$。

非零定点输入下 $E(b),T(b)$ 均至少 $2^{-O(p)}$，原图最小非零特征值和最小正电导也有该下界。所有理想势、缩放及上界只需 $2^{O(p)}$。将系数绝对误差、$\xi$ 和末次写表的总绝对误差取为 $2^{-Cp}$，常数 $C$ 充分大。层数和档数仍为多对数。谱附加项在常数方向为零，其余方向可吸收到 $L$。实际边和流以公共二进格点存储，可先舍入质量再乘带符号的二次幂，零质量不建边。组内计费因而仍是实际质量乘 $h^2$ 和 $|h|d_e$。残差直接用输入减去实际散度精确算出。沿原图任意生成树作子树求和送完残差，使用原电导的新编号。每边流至多残差一范数，因而附加能量和运输费可各压到原预算以内。这给出精确散度，且谱上界只多 $L$。

终端版本在取出的粗终端图上运行以上全部过程，包括树修复。该图与 $S_{\operatorname{supp}b}$ 谱等价，故能量及支撑内点对距离相差多对数倍。运输方案可去环、分解为供需路径再直送端点，费用由三角不等式不增，因此允许支撑外中转不降低最优费用。小图上的 (1) 于是传回原图。这里的终端图构造只需执行一次。

## 5　同时控制迹和最坏方向

删掉零流条目。写 $g_e=L^{\dagger/2}(e_v-e_w)$，$\|g_e\|=d_e$。按以下两种概率等权混合，独立抽 $k$ 次，每次输出点对需求 $f_e(e_v-e_w)/\pi_e$，最后取平均。
$$
 \pi_e=\frac12\left(\frac{f_e^2/c_e}{A}+\frac{|f_e|d_e}{B}\right).
$$
均值由精确散度得出。单次样本的白化二阶矩 $M_2$ 满足
$$
 M_2=\sum_e(f_e^2/\pi_e)g_e g_e^\top\preceq2A L^{\dagger/2} L_c L^{\dagger/2},
 \qquad \operatorname{tr}M_2\le 2B^2.
$$
左右分别使用概率的第一项和第二项。单次运输费也至多 $2B$。减均值再平均给出 (2)。实际只需常数倍近似各边距离，可在当前小图上用随机符号右端求解，或用多对数近似距离并放大 $P$。取每项概率的二次幂下舍入，剩下质量给零样本，幅度按实际概率修正。可把 $k$ 向上取到二次幂，若需严格 $2k$ 支撑则向下取相邻二次幂。由此分母位数不会在合并需求时连乘。无偏性是针对固定表和实际抽样概率的恒等式。

**总二阶矩的下界。** 任意平衡 $s$ 项需求 $r$ 在其支撑的精确 Schur 补上走最小能量流，Cauchy 及总杠杆分数给出 $T(r)^2\le(s-1)E(r)$，零需求另计。于是任何无偏、至多 $2k$ 项的平衡输出 $r$ 都有
$$
 \mathbb E E(r)\ge\max\left(E(b),\,T(b)^2/(2k)\right).
$$
第一项用能量凸性，第二项用运输费凸性及上面的逐样本界。(2) 的总二阶矩在多对数倍内达到这一下界。这个比较针对总二阶矩，未声称中心化方差的乘性最优。

## 6　跨多轮时能用到哪一步

设后续确实有固定的线性传递 $R_j$，令 $r_j=R_j b_{j-1}$，对 $r_j$ 用 (2) 生成 $b_j$。只需对当前历史条件无偏。展开最后一个向量，噪声项都是固定后缀乘 $b_j-r_j$，不同步的交叉矩为零。因此可按后缀的能量算子范数平方加总协方差。若 $T(r_j)\le C_j T(b_{j-1})$，还有逐样本 $T(b_j)\le P C_j T(b_{j-1})$。例如在每轮能量算子范数和 $C_j$ 均为多对数、轮数为 $O(\sqrt{p/\log(2+p)})$ 时，这些损失合计为 $\exp(O(\sqrt{p\log(2+p)}))$。仍须支付每个 $r_j$ 在重抽前的实际支撑与计算。

这里的辅助图随需求改变。把 (1) 的边表当成早已预处理过的[两图电流转换](../paper_terminal_operator/curve_cross_transfer.md)输入会漏算重新建表的费用。对[上一稿](../paper_resistance_basis/curve_star_tail.md)按样本自适应选择的剩余算子，也不能用固定后缀展开。尚未得到一般图的高精度加性电流查询或最大流时间界。

## 7　核验

[程序](checks/curve_transport_sample.py)在四组小图上用精确 Schur 补，尝试保边际的二乘二换边并直接核对所需谱界。按势的符号、幅度及消元度分档，核查组内迹、质量和运输费。另一次先做未加权换边再乘各行势，记录组合后的散度差。对实际加权表枚举单次抽样全部结果，核验均值、二阶矩、迹和单次运输费。没有实现快速有向稀疏化、终端恢复和有限位求解器。[记录](evidence/curve_transport_sample.txt)中 moved 为实质改变的组数，bare_err 为未加权对照误差。强弱交替的路径也有一组发生换边。
