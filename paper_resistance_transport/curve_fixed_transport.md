# 一张固定稀疏图上的线性送流，同时控制能量和电阻运输费

[上一版按需求配平](curve_transport_sample.md) · [调和基](../paper_resistance_basis/curve_resistance_basis.md) · [偏置入口](../paper_resistance_basis/curve_star_rows.md) · [核查](checks/curve_fixed_transport.py) · [数值记录](evidence/curve_fixed_transport.txt)

**候选定理，依赖前稿，待独立复核和查重。** 上次把消元势写进入口权，输入一变就要换图。这里预先按消元度选点。把每个消元列绝大部分的质量留在电阻直径小的扩展图中。少量丢失同时在两种范数下收缩。只需对整批的平均越界质量负责，漏得多的点单独开下一批。

## 1　结论与成本

沿用[按需求配平](curve_transport_sample.md)的模型。连通无向正电导图 $G$ 的拉普拉斯为 $L$，记 $\|b\|_E^2=b^\top L^\dagger b$，$r_{vw}=\|e_v-e_w\|_E$，$T$ 为按距离 $r$ 的最小运输费。$p$ 覆盖对数规模、位宽、精度位数和失败率倒数的对数，$P$ 为可增大的 $\operatorname{poly}(p)$。

用 $(m+n)P$ 工作，以高概率构造原点集上一张固定图 $H$，边数至多 $nP$，以及一个固定线性映射 $U$。对所有平衡需求 $b$ 同时有
$$
 \begin{split}
 & L/P\preceq L_H\preceq P L,\qquad \operatorname{div}_H U b=b,\\
 & \sum_{e\in H}(U b)_e^2/c_e\le P\|b\|_E^2,\qquad
   \sum_{e\in H}|(U b)_e|r_e\le P T(b).                             \tag{1}
 \end{split}
$$
$c_e$ 为辅助电导，$U b$ 为物理流。整向量作用用 $(m+n)P$ 工作。等式指理想线性算子，有限位求一份流时可精确修复散度，详见第 6 节。运输费用**原图两端的电阻平方根**计，不能擅自换成 $1/\sqrt{c_e}$。边可有重数。多分量独立处理。

任给 $b$，把所得流交给[上一稿第 5 节](curve_transport_sample.md)的混合抽样，原来的无偏性、协方差、总能量与运输费界全部保留，抽出的点对来自预先固定的边表。此时可能出现原需求支撑以外的点。若希望对一组固定终端封闭，可先取[粗终端图](../paper_graph_recovery/curve_terminal_graph.md)，再在小图上建一次表。

## 2　两种误差都要小

取[反向访问分层和消元度控制](../paper_resistance_basis/curve_resistance_basis.md)中的边界 $A_i$、消元点 $U_i$ 和 Schur 补 $S_i$。固定一层写 $d_v=(S_i)_{vv}$，$k_{vw}=-(S_i)_{vw}$ 对 $v\ne w$，$k_{vv}=0$。用实际二进缩放 $s_v\sqrt{d_v}\in[.99,1.01]$，所有层共 $n-1$ 列
$$
 Y_v=s_v\sum_w k_{vw}(e_v-e_w),\qquad
 \lambda_v=\sum_w k_{vw}r_{vw}^2\le P_0 \quad(v\in U_i).
$$
取足够大的先验多对数 $P_0$，同时有
$$
 \|Y^{-1}b\|_2\le 2\|b\|_E,\qquad
 \|Y^{-1}b\|_1\le P_0 T(b).                                       \tag{2}
$$
第一式来自 $Y^\top L^\dagger Y$ 的分块 Gram 谱界，第二式从两点界求和。按层及 $d_v$ 的常数倍估计分档，档内 $D\le d_v\le C D$，$C$ 为绝对常数。每档每次至少交付一半，故总批数有先验多对数上界 $J$。

要构造流矩阵 $V$，其散度为 $Y'$。对每批交付列要求
$$
 \|(Y-Y')x\|_E\le (16\sqrt J)^{-1}\|x\|_2,\qquad
 T(Y_v-Y'_v)\le (8P_0)^{-1}.                                     \tag{3}
$$
各批只在对应列上计。另要求 $\|Vx\|_{c^{-1}}\le P\|x\|_2$ 及每个流列的运输费至多 $P$。各批边独立编号。合并后 $N=I-Y^{-1}Y'$ 满足
$$
 \|N\|_{2\to2}\le1/8,\qquad \|N\|_{1\to1}\le1/8
$$
（第一式用批间 Cauchy）。所以 $U=V(I-N)^{-1}Y^{-1}$ 满足流量和两项费用保证。谱上界由建图给出，谱下界由每个 $b$ 的最小能量至多该可行流能量得到。

## 3　给一批点选出能留在块内的边

令 $B$ 为当前档尚待交付的点，$q=|B|$。分析中用图 $X$，对每个 $v\in B,w\ne v$ 放一条电导 $k_{vw}$ 的无向边。两端都在 $B$ 会有两条。写 $\mu_w$ 为 $X$ 的度，则
$$
 L_X\preceq 2S_i\preceq 2L,\quad
 Dq\le \sum_{v\in B}d_v\le CDq,\quad
 \sum_{e\in X} k_e r_e^2\le P_0 q.                                \tag{4}
$$
所有边界矩阵都在外面补零。取小参数 $\theta$ 为逆多对数，使
$2\sqrt\theta\le1/(32\sqrt J)$ 且 $2\sqrt{P_0\theta}\le1/(16P_0)$。下文的 $P$ 可依赖 $1/\theta$ 的多项式。取 $\xi=c\theta$，常数 $c$ 足够小。

**稀疏代理。** 用[入口加权第 2、3 节](../paper_resistance_basis/curve_star_rows.md)取入口权在 $B$ 上为一，其余极小。保留有向消元后的**整表**，合并同名点、忽略自返、每个条目视为无向边。由该稿式 (2) 对同一个测试势的两侧使用相同势作候选，结合边际守恒，绝对二次型误差至多 $2\delta$ 倍真实二次型加极小舍入误差。取常数 $\delta$。可得 $nP$ 边的 $M$，满足
$$
        L_X/2-\nu I\preceq L_M\preceq 2L_X+\nu I .                 \tag{5}
$$
$\nu=2^{-C_1p}$ 可任意预留，组外入口和补平误差由该稿第 3 节控制。这里需要两边的相对项，未用该稿最后的逐行抽边。特别地 $L_M\preceq 5L$，总权至多 $3CDq$。选 $C_1$ 使 $n\nu\ll \xi D$。

**小直径和小边界。** 先删去 $M$ 中电导小于 $\xi D/(10(1+|E(M)|))$ 的边。用原图电阻平方根的 $O(p)$ 维坐标，满足
$r_{vw}\le\|z_v-z_w\|_\infty\le P r_{vw}$，见[捷径构造第 3 节](../research_polylog_maxflow/curve_resistance_paths.md)。以随机平移方格分块，边长 $K/\sqrt D$。由并合界，在真图 $X$ 上期望跨格质量至多
$$
  P\sqrt D\sum_{e\in X}k_e r_e/K
       \le P\sqrt{C P_0}\,D q/K .
$$
取多对数 $K$ 使之至多 $\xi Dq/100$。对任意分割，跨块权是各块指示向量能量和的一半。因此 (5) 把两张图上的跨块权相互控制，附加项至多 $n\nu$。只在显式代理上验收跨格权至多 $\xi Dq$，独立重试 $O(p)$ 次。离散平移可用公共二进格点和二次幂边长，坐标舍入预留常数裕量。

每格内部再作加权扩展图分解，要求总新增跨块权至多 $\xi Dq$，内部非平凡块的电导率至少逆多对数。可用 Li 等 <https://arxiv.org/pdf/2203.00751> Theorem 1.6，取充分小的逆多对数扩展参数。删轻边后权比至多规模乘多对数，可统一缩放、舍入到多项式有界的整数再还原，常数损失预留在阈值内。小格若需将成功率放大到全局，可按[扩展核验](../paper_maxflow_single_chain/butterfly.md)的幂迭代在度归一化矩阵上测试，并核对总切重后重试。自环补度可去掉。记最终保留的显式内部边图为 $H_B$，度为 $h_w$，块为 $C(w)$。有
$$
 L_{H_B}\preceq 5L,\qquad
 r_{vw}\le K/\sqrt D\ \text{若同块},\qquad
 \sum_w(\mu_w-2h_w)_+\le O(\xi Dq).                              \tag{6}
$$
最后一式由 (5) 的对角线和所删边的总度得到。$X$ 跨最终分块的权也是 $O(\xi Dq)$。

**挑选可用端点。** 标出 $h_w$ 明显小于 $\mu_w$ 的点。具体用 $M$ 的原始度 $m_w$，令 $F=\{w:h_w<m_w/2\text{ 或 }h_w<4\nu\}$。由删边预算及 (5)，$\sum_{w\in F}\mu_w\le O(\xi Dq)$，在 $W=A_i\setminus F$ 上 $\mu_w\le 5h_w$。所以
$$
 \sum_{v\in B}\sum_w k_{vw}
   \mathbf1\{v\notin W\text{ 或 }w\notin W\text{ 或 }C(v)\ne C(w)\}
 \le O(\xi Dq).
$$
取 $c$ 足够小，至少四分之三的行损失不超过 $\theta d_v/4$。下面只交付行损失至多 $\theta d_v$ 的一半以上点。对其余点重新建 $X$ 的代理。不会递归处理所有跨块边的交集。

## 4　无需分别读取每个块的稠密子矩阵

给每个块一串独立随机符号 $\sigma_j(C)$，取 $O(p/\gamma^2)$ 个位置，使
$$
 m_{vw}=\operatorname{avg}_j\sigma_j(C(v))\sigma_j(C(w))
$$
同块恒为一，跨块同时有 $|m_{vw}|\le\gamma$。这是对点对的标量尾界和并合。$\gamma$ 在第 5 节选择。只需一套预先固定的符号。

令 $g_j(w)=\mathbf1_W(w)\sigma_j(C(w))$。对 $v\in B\cap W$，平均 $g_j(v)(S_i g_j)_v$ 就得到损失的加性 $\gamma d_v$ 估计。选 $\gamma\le\theta/100$，求解精度再留 $\theta d_v/100$，用常数精度的 $d_v$ 判定即可。例如相对误差 $1/10$ 的度估计乘 $\theta/2$ 作门槛，必收损失至多 $\theta d_v/4$ 的行，必拒超过 $\theta d_v$ 的行。记交付集合为 $B'$。

给这一批的系数 $x$，写 $a_v=s_vx_v$ 于 $B'$，其余为零。定义
$$
 u=\sum_{v\in B',\,w\in W}a_vk_{vw}m_{vw}(e_v-e_w)
 =\operatorname{avg}_j\big[
 g_j\odot S_i(a\odot g_j)-(a\odot g_j)\odot S_i g_j\big].           \tag{7}
$$
$\odot$ 是逐项乘。由 $S_i=\operatorname{diag}(d)-k$ 展开，对角项完全消掉。每个位置两次全局 Schur 乘法足够。

在每个有边的块中，记 $\pi_C$ 为按 $h$ 归一化的概率向量，$Q_C z=z-\pi_C\mathbf1^\top z$，单点设 $Q_C=0$。令 $Q$ 为其直和，定义 $Y'x=Qu$。这是固定线性映射。同块项已经平衡，不受 $Q$ 影响。跨块项的两个端点各自减去所在块的一份分布。

## 5　误差和实际送流

将 (7) 分为同块部分 $u_0$ 和跨块部分 $u_1$。先计漏掉整条边的代价。用 $L_X\preceq2L$，对任意势 $\psi$ 有
$$
 |\psi^\top(Yx-u_0)|
 \le \left(\sum_{v\in B'}a_v^2\,\theta d_v\right)^{1/2}
     \sqrt{\psi^\top L_X\psi}
 \le 2\sqrt{\theta}\|x\|_2\sqrt{\psi^\top L\psi}.
$$
对一列的运输费用 Cauchy 至多
$s_v\sqrt{\theta d_v\lambda_v}\le2\sqrt{\theta P_0}$。这两项不乘块直径，也不乘扩展率倒数。

再计符号产生的小量。用 $\|z\|_{h^{-1}}^2=\sum_{h_w>0}z_w^2/h_w$。逐点对所有入射条目作带权 Cauchy，使用 $\mu_w\le5h_w$ 于 $W$，每条边计两次，可得
$$
 \|u_1\|_{h^{-1}}^2\le 10\gamma^2\sum_{v\in B'}d_v a_v^2
 \le 11\gamma^2\|x\|_2^2 .
$$
同理整份 $u$ 满足把 $\gamma$ 换成一的界。$Q$ 是这个内积下的正交投影，在一范数下至多放大两倍。每列 $u_1$ 的一范数至多 $2\gamma s_vd_v$，每列 $u$ 至多 $2s_vd_v$。按 (6) 在块内直送，$T(Qu_1)$ 对单列至多 $O(\gamma K)$。

**块内线性送流。** 写 $D_h=\operatorname{diag}(h)$，只在有边的块上计算。对块内平衡的 $z$，用 $z_0=z$，$z_{j+1}=(I-L_{H_B}D_h^{-1}/2)z_j$。在定向边 $vw$ 上第 $j$ 步送出
$$
       \frac{c_{vw}}2\left(\frac{z_{j,v}}{h_v}-\frac{z_{j,w}}{h_w}\right).
$$
散度是 $z_j-z_{j+1}$。单步物理流的一范数至多 $\|z_j\|_1/2$，能量平方根至多 $\|z_j\|_{h^{-1}}$。转移列随机，在平衡空间的 $h^{-1}$ 范数下收缩率至多 $1-1/P$，由电导率平方给谱隙（可用[水平集证明](../paper_maxflow_single_chain/butterfly.md)将点计数替为度体积）。因此无穷和 $Rz$ 精确送完，且
$$
       \|Rz\|_{c^{-1}}\le P\|z\|_{h^{-1}},\qquad
       \|Rz\|_1\le P\|z\|_1 .
$$
第二式前多对数步用列随机，之后用 $\|z_j\|_1\le\sqrt{\sum h_w}\|z_j\|_{h^{-1}}$ 及 $\|z\|_{h^{-1}}\le\|z\|_1/\sqrt{\min_{h_w>0} h_w}$，度比至多 $2^{O(p)}$。也可截断到 $O(p)$ 乘逆谱隙的步数，把剩余需求沿块内生成树送完。每条树边最多承受剩余一范数，最小正电导至少 $2^{-O(p)}$，足以保留上面两个界。

取 $Vx=RQu$。由 $L_{H_B}\preceq 5L$，有 $\|Qu_1\|_E\le\sqrt5\|RQu_1\|_{c^{-1}}\le P_1\gamma\|x\|_2$。取 $\gamma$ 为逆多对数，使这项与 $O(\gamma K)$ 分别小于 (3) 的一半预算。注意 $K$ 和 $P_1$ 只依赖先选的 $\theta$ 以及更早参数，选符号精度时图已经确定。两种误差相加即得 (3)。同一论证对整份 $u$ 给 $\|Vx\|_{c^{-1}}\le P\|x\|_2$，每列运输费由块内直径乘物理流一范数至多 $P$。

## 6　把算子落到有限步

批数、每批符号数、每次送流的步数均是多对数。建图只用度估计、入口偏置消元、电阻坐标、扩展分解和 Schur 乘法。随机选择先于输入，成功事件对后续所有输入同时有效。建表不展开全部 $k_{vw}$。验证加权扩展块时，可用实际内部度加权，懒惰归一化邻接矩阵在常数对应向量的正交补上取幂。若谱隙至少 $\alpha$，$O(p/\alpha)$ 次后算子范数至多 $2^{-C p}$；若谱隙小于 $\alpha/10$，同样次数后至少有一个方向大于 $2^{-C p/3}$（取 $\alpha\le1/4$，适当调常数）。随机符号与该单位方向的内积以常数概率绝对值大于 $1/2$，由四阶矩得到。取多对数次，给舍入和初始范数预留裕量即可验收。不同小格可分别重试，按各自边数计费。

$Y^{-1}$ 通过 $G^{-1}W^\top$ 作用，其中 $Y=LW$，$G=W^\top LW$，与[上一稿](curve_transport_sample.md)相同。只要全图多对数次求解即可。用第 2 节的 $N$ 作 $O(p)$ 项 Neumann 和，剩余需求的两种范数均小于 $2^{-C p}$ 乘相应初始范数。取原图一棵生成树添入固定表，以原电导作独立编号，沿树精确补齐最后的残差。对任意平衡残差 $r$，树修复的能量平方根及运输费至多 $2^{O(p)}\|r\|_E$，因为 $\|r\|_1\le\sqrt{n\|L\|}\|r\|_E$ 且边权及电阻有位宽界。$\|b\|_E\le T(b)$，故取足常数不影响 (1)。理想实数运算中这个有限步加补树的版本仍是固定线性映射。

若实际计算舍入，所有中间向量可先留多项式位。展开成多对数深度的求解器调用与基本线性算子，每个精确算子范数至多 $2^{O(p)}$，绝对误差经全链放大至多 $2^{\operatorname{poly}(p)}$。因此可将最后一次树修复前的流误差压到 $2^{-C p}$，用实际存储的二进流精确计算最终树修复。对给定位宽的非零输入，两种预算均至少 $2^{-O(p)}$。这保证实际流的散度和费用，逐次舍入的计算本身不主张严格线性。

## 7　边界与核查

本结果把[按需求配平](curve_transport_sample.md)的辅助图和送流映射都固定下来，不再付[稀疏消元基](../paper_resistance_basis/curve_star_tail.md)在运输费方向的次多项式损失。代价是允许一般稀疏图上的流，未保证恰好 $n-1$ 列的显式稀疏基。式 (7) 的一次作用仍可访问全图。没有证明支撑为 $t$ 时只需 $tP$ 工作，或可在此时间内按流量抽边。尤其不能在抽样时先把 $S_i$ 的求解电路内部取绝对值。一般改权和有向最大流的时间界仍缺。

## 8　一张图同时控制所有受谱上界约束的图的超阈值势差

这是固定线性映射的另一个用途。对原点集上任意加权图 $K$，记
$$
 D_K(\phi,t)=\sum_{e=vw\in K}c^K_e
       (|\phi_v-\phi_w|-t r_{vw})_+^2 .
$$
距离始终取自 $G$。同一张 $H$ 同时满足
$$
   D_K(\phi,P t)\le P\kappa D_H(\phi,t)
   \quad\text{对所有 }\phi,\ t\ge0,\ L_K\preceq\kappa L.             \tag{8}
$$
右边只看固定的 $nP$ 条边。允许左边事后选择任意稠密图。注意左边门槛有多对数损失。

写 $B_H$ 为物理散度，$U$ 在常数方向补零。令 $a=B_H^\top\phi$，对每项裁到 $[-t r_e,t r_e]$ 得 $\bar a$。取 $\psi=U^\top\bar a$，则
$$
 |\psi_i-\psi_j|\le t\sum_e r_e |(U(e_i-e_j))_e|\le Pt r_{ij},
 \qquad
 (\phi-\psi)^\top L(\phi-\psi)\le P D_H(\phi,t).                   \tag{9}
$$
第二式因为 $U^\top a$ 与 $\phi$ 只差常数，用 (1) 的能量界对任意 $b$ 估计
$|b^\top U^\top(a-\bar a)|\le\sqrt{P}\|b\|_E\sqrt{D_H(\phi,t)}$ 再取上确界。将 (9) 代入左边，每条边的超额至多 $|(\phi-\psi)_v-(\phi-\psi)_w|$，求和即得 (8)。反过来，对任意满足全部点对斜率至多 $t$ 的 $\chi$，有
$D_H(\phi,t)\le P(\phi-\chi)^\top L(\phi-\chi)$。因而只在稀疏图上计价就给出了把势修到全局 Lipschitz 所需能量的双侧控制，允许放宽斜率。用多对数近似的电阻距离上界也可逐项裁剪，右边费用只减，输出斜率另乘近似因子。

对任何实数 $q>2$，以 $t^{q-3}$ 为权把 (8) 从零积到无穷，利用
$\int_0^\infty t^{q-3}(u-tr)_+^2\,dt=u^q r^{2-q}\int_0^1 s^{q-3}(1-s)^2\,ds$，得到
$$
 \left(\sum_{e\in K} c_e^K r_e^2\left|\frac{\Delta_e\phi}{r_e}\right|^q\right)^{1/q}
 \le P'\kappa^{1/q}
 \left(\sum_{e\in H} c_e r_e^2\left|\frac{\Delta_e\phi}{r_e}\right|^q\right)^{1/q}.
$$
$P'$ 可独立于 $q$，$q=2$ 直接由谱界给出。以上是同一稀疏图对整族图的上界，不给出每张 $K$ 单独的双侧近似。

## 9　小图核验

[程序](checks/curve_fixed_transport.py)直接形成 $X$ 作代理，按坐标强制切开三维盒或路径。若可交付点不足一半就撤掉这次切分，取连通分量。程序实际筛点并重开未交付的批，使用固定随机符号，比较 (7) 与逐项公式，核对 $Q$、前六步懒惰游走加电流余项、完整 $N$ 的两个范数、全方向能量、全部点对运输费及 (9)。数值上以稠密逆代替收敛级数。没有实现快速有向消元、随机方格与加权扩展分解。此处的人工分块不保证渐近参数下的谱隙和直径。

[记录](evidence/curve_fixed_transport.txt)的 cutoff 为实测筛选门槛。故意在弱连接网格上保留两次试验。门槛 $0.012$ 时 $\|N\|_2=0.13515$，虽小于一，超过第 2 节预留的 $1/8$。对同一网格和初始随机状态，门槛 $0.003$ 时两个范数分别为 $0.052499$ 和 $0.035667$，批数从 17 变为 19。这些常数用于触发漏边和重试，证明中应按第 3、5 节的逆多对数预算取值。
