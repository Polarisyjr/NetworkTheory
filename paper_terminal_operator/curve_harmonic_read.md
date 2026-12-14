# 一般图上事后指定终端，按终端规模求近似电势

[反向访问分解](../paper_resistance_basis/curve_reverse_landmarks.md) · [任意新增边](curve_harmonic_rewire.md) · [稀疏电势](../paper_inverse_frame/curve_resolvent_frame.md) · [列抽样](../research_polylog_maxflow/curve_packets.md) · [核查](../paper_resistance_basis/checks/curve_reverse_landmarks.py) · [记录](../paper_resistance_basis/evidence/curve_reverse_landmarks.txt)

**条件候选定理，依赖前稿，待独立复核与查重。** 用两套势。第一套每个点只参与少量列，能快速编码输入。第二套是调和延拓，系数的一范数受输入支撑控制。用两套梯度的内积解一个条件数良好的系统。再解一次，把读数送回点上。两次都只要求残差的最大坐标小。

## 1　结论

给任意正电导无向图，记 $L=\nabla^\top\nabla$，$p$ 覆盖规模对数、位宽、精度位数及失败率倒数的对数。令 $P=\operatorname{poly}(p)$，$P_\epsilon=\operatorname{poly}(p,1/\epsilon)$，$0<\epsilon\le1/2$。用 $(m+n)P_\epsilon$ 工作预处理。之后给出 $t$ 个终端 $T$ 和支撑在其上的分量内平衡点需求 $b$，在 $(1+t)P_\epsilon$ 工作内以高概率返回终端势 $\phi$，满足
$$
   |b'^\top\phi-b'^\top L^\dagger b|
       \le\epsilon\sqrt{E(b')E(b)}\qquad
   \text{对全部支撑在 }T\text{ 的分量内平衡 }b',                     \tag{1}
$$
其中 $E(b)=b^\top L^\dagger b$。等价地，在终端 Schur 补的能量范数下有相对误差 $\epsilon$。允许根据之前的结果选择后续输入，查询用新随机数。和[终端分流](curve_terminal_particles.md)相比不含电阻直径限制。这里先输出给定需求的解。[共同选行的后续推论](curve_terminal_circuit.md)再为整组终端构造可复用的固定算子。

## 2　稀疏正定系统的最大残差求解

先证明一个算法引理。给对称正定 $D$，$\mu I\preceq D\preceq L_0 I$，$0<\mu\le1\le L_0$。$D$ 可由深度多对数、内部先取绝对值的范数至多 $K$ 的电路计算。右端 $f$ 可以是另一张同类电路对稀疏输入 $z$ 的输出。令 $B_0\ge\max(\|f\|,\|z\|)$。完成[列抽样](../research_polylog_maxflow/curve_packets.md)预处理后，对 $0<\tau\le B_0$，可以在
$$
  \big(1+|\operatorname{supp}z|+B_0^2/\tau^2\big)
                 \operatorname{poly}(p,1/\mu,L_0,K)                 \tag{2}
$$
工作内求稀疏 $u$，使 $\|Du-f\|_\infty\le\tau$ 且 $\|u\|\le 2B_0/\mu$。$p$ 也覆盖 $\log(B_0/\tau)$。以下条件于每次抽样合格。

从 $u_0=0$ 开始，维护 $r_j=f-Du_j$ 的逐项 $\tau/8$ 近似 $\hat r_j$，缺项补零。令 $g_j$ 只保留估计绝对值大于 $\tau/2$ 的坐标。若空则结束，否则 $s_j=g_j/L_0,\ u_{j+1}=u_j+s_j$。在 $F(u)=u^\top Du/2-f^\top u$ 下，
$$
  F(u_j)-F(u_{j+1})\ge\|g_j\|^2/(4L_0).
$$
这是因为保留项上误差至多其估计幅度的四分之一。总下降至多 $B_0^2/(2\mu)$，故
$$
 \sum_j\big(|\operatorname{supp}s_j|\tau^2+
          L_0\tau\|s_j\|_1+L_0^2\|s_j\|^2\big)
                      \le O(L_0B_0^2/\mu).
$$
由 $F\le0$ 得范数界。给总步数设对应上限以处理失败事件。

**重建区间的成本。** 任取区间 $[a,b)$，$v=u_b-u_a$。由精确二次式
$$
 \mu\|v\|^2/2 \le F(u_b)-F(u_a)+r_b^\top v
              \le \|g_b\|\,\|v\|+\tau\|v\|_1 .
$$
第二步用 $\|r_b-g_b\|_\infty\le\tau$，末尾取 $g_b=0$。因而同一长度的对齐不交区间有
$\sum\|v\|^2\le\operatorname{poly}(1/\mu,L_0) B_0^2$，先吸收 $\mu\|v\|^2/4$，再把 $\|v\|_1$ 按所有小步收费。这个界避免了用区间长度乘步长平方和。

将前缀分成二进对齐区间，按二进进位合并。每个区间保留精确稀疏 $v$，对 $Dv$ 取逐项误差 $\tau/(16b_0)$ 的稀疏读数，$b_0$ 为步数上限的二进位数加一。另对 $f$ 作一次 $\tau/16$ 读数。用字典维护相加后的估计和超过门槛的编号，进位时撤掉两个孩子的实际读数，加入父亲的读数。每次按写入、撤销条目和本步选中条目付费，不扫描旧字典。每个区间第一次抽样时输入已确定，即使区间选择依赖历史也可条件并合。按列抽样的支出按支撑数与 $K^2 b_0^2\|v\|^2/\tau^2$ 之和计，各层求和得 (2)。区间上界在合格的完整执行上使用，遇到运行上限可直接报失败。

## 3　调和梯度的稀疏近似

沿用[分解](../paper_resistance_basis/curve_reverse_landmarks.md)的 $W,R=\nabla W,G=R^\top R$。所需接口是在 $(m+n)P_\rho$ 工作内得到显式稀疏 $\hat R$，满足
$$
             \|\hat R-R\|\le\rho,\qquad \|\,|\hat R|\,\|\le P_\rho .
                                                                    \tag{3}
$$
下面把它归约到[带符号拟合第 2 节](curve_signed_fit.md)与[有向消元](../research_polylog_maxflow/curve_feedback.md)。每层先保留全部边界列。写 $A$ 为该层边界，$H=H_A$，$d_v=(S_A)_{vv}$。给定 $M=\nabla H\operatorname{diag}(1/\sqrt d)$，有行随机核
$$
    P_{ev}=(H_{uv}+H_{wv}+2/|A|)/4,\qquad e=uw .
$$
由[对数测试](../paper_inverse_frame/curve_harmonic_records.md)逐边求和，$\sum_e M_{ev}^2/P_{ev}\le4\log(1+|A|)$。$M,M^\top$ 只需调和延拓及其转置，可用接地求解。$d$ 用[分解第 3 节](../paper_resistance_basis/curve_reverse_landmarks.md)的符号测试估至所需相对精度，$\|M\|\le\sqrt 2$，故把列缩放误差留在 (3) 的预算内即可。拟合过程中把已取的缩放作为固定值，不需指数精度的随机对角估计。

**带行权的正核。** 对拟合请求的正行权 $a$，令 $E_0$ 为每边各给两端一半的矩阵，$B_0=\operatorname{diag}(a)E_0$，$b=B_0^\top\mathbf1$。写 $I=V\setminus A$，$C$ 为原图加权邻接，$d^G$ 为度，$w=L_{II}^{-1}b_I$。给有向消元的入口至出口、入口至内部、内部至出口、内部至内部四块依次为
$$
  (B_0)_{:A},\quad (B_0)_{:I},\quad
   \operatorname{diag}(w) C_{IA},\quad \operatorname{diag}(w) C_{II}.
$$
内部进出质量均为 $w_i d^G_i$，消去后是 $B_0 H$。$I$ 为空时直接取第一块。$b$ 各项为正，$w_i\ge b_i/d_i^G$，可按有向消元第 5 节的舍入办法先舍 $w$ 再调入口每列的最大项，使边际精确平衡且入口逐项相对误差任意小。均匀部分为乘积耦合。两份归一化后按总出口度加权组合，即给出拟合所需的偏置核。出口度也可直接由转置延拓取得。故每层用精度 $\rho/(4h)$ 拟合，限制到实际去掉的列再拼接，得 (3)。此处不需要绝对值范数独立于误差倒数。

## 4　两次求解

由[稀疏电势表](../paper_inverse_frame/curve_resolvent_frame.md)取每行至多 $P$ 项的 $B$，令 $A=\nabla B$，有 $J/P\preceq AA^\top\preceq P J$ 且 $\|\,|A|\,\|\le P$。定义
$$
 M=R^\top A,\quad D=M M^\top,\quad z=B^\top b,\quad
 x=G^{-1} W^\top b .
$$
则 $M^\top x=z$，因为 $R x$ 是散度为 $b$ 的归一化电流。$D$ 谱在 $[1/P,P]$ 内。全篇用可事先放大的 $P\ge2$，使 $\|M\|,\|D\|,\|D^{-1}\|,\|G\|,\|x\|/\sqrt{E(b)},\|z\|/\sqrt{E(b)},\sqrt{E(b)}/\|z\|$ 都至多 $P$，并有
$$
                     \|x\|_1\le P\sqrt{t E(b)} .                    \tag{4}
$$
最后一式来自分解。零输入直接返回零。

用 (3) 替代 $R$ 得 $\hat M,\hat D,\hat G$。给定 $\lambda=\epsilon^2/(10^6 P^{20})$，选 $\rho$ 为 $\lambda$ 除以足够大的 $P$ 的幂，使三个矩阵算子误差和至多 $\lambda$。$\hat D$ 仍在 $[1/(2P),2P]$ 内。所有矩阵只作电路乘积，绝对值范数至多 $P_\epsilon$。置 $\tau=\lambda\|z\|/\sqrt t$。

**第一次。** 从 $v=0$ 开始，记 $a=v+(\hat M z-\hat D v)/(2P)$。这个仿射映射的收缩率至多 $1-1/(4P^2)$。每步用列抽样取得 $a$ 的逐项近似后作软阈值，
$$
 v_i^+=\operatorname{sign}(\tilde a_i)(|\tilde a_i|-2\tau)_+,\qquad
                         \|\tilde a-a\|_\infty\le\tau .
$$
则 $v_i^+$ 在 $0$ 和 $a_i$ 之间，且 $|a_i-v_i^+|\le3\tau$。逐项展开平方可得
$$
             \|v^+-x\|^2\le\|a-x\|^2+6\tau\|x\|_1 .
$$
用 $Dx=Mz$ 和谱扰动，记 $e=\|v-x\|$，有
$$
        \|v^+-x\|\le (1-1/(4P^2)) e+
                       2\lambda P\sqrt{E(b)}+\sqrt{6\tau\|x\|_1}.
$$
做 $O(P^2\log(P/\lambda))$ 步后，误差至多 $20 P^3\sqrt{\lambda E(b)}$。所有迭代范数至多 $4P\sqrt{E(b)}$，每步活跃坐标数至多 $\|a\|^2/\tau^2\le tP_\epsilon$，直接用列抽样即可。

**第二次。** 用第 2 节求 $\|\hat D u-\hat G v\|_\infty\le\tau$，有 $\|u\|\le 32 P^3\sqrt{E(b)}$。对 $\hat M^\top u$ 作逐项 $\tau$ 抽样得 $w$，输出 $\phi=B_{T:}w$。对另一个测试需求 $b'$，加撇号表示对应变量。用 $b'^\top\phi=z'^\top w$，$z'=M^\top x'$ 和 $b'^\top L^\dagger b=x'^\top G x$，得到
$$
\begin{aligned}
 |b'^\top\phi-b'^\top L^\dagger b|
 &\le \tau(\|z'\|_1+\|x'\|_1)+\lambda\|z'\|\|u\|\\
 &\quad+\|x'\|\big(\lambda\|u\|+\lambda\|v\|+2\|v-x\|\big).
\end{aligned}
$$
$\|z'\|_1\le P^2\sqrt{tE(b')}$，因为 $B$ 行稀疏，$P$ 事先覆盖行支撑。代入即得 (1)。此处无需第二次解本身的一范数小。

**支出与精度。** 两次的右端都由稀疏输入和常数层电路给出。第 2 节可用 $B_0=100P^4\|z\|$，故 (2) 的比值至多 $tP_\epsilon$。矩阵电路系数先舍入为多项式位的二进数，支撑和算子误差预算预留常数余量。阈值尺度可向下取邻近二次幂。第 2 节取 $L_0$ 为向上舍入的二次幂，估计及更新对齐在比 $\tau/L_0$ 再细足够多对数位的公共格点上，先把抽样误差减半。这样每步的下降及区间恒等式仍针对实际步长成立，无需逐步增长有理分母。第一阶段同样把舍入放在软阈值之前。预处理和调用内求解器沿用各前稿模型。本页未给出高精度时只按精度位数收费的算法。

## 5　核查范围

[程序](../paper_resistance_basis/checks/curve_reverse_landmarks.py)以稠密逆平方根乘有界对角扰动作第一套势，直接生成调和梯度并加小算子扰动代替拟合。第一次逐步检查软阈值不等式，第二次实际执行二进区间进位和残差更新，在允许的幅度内加入随机误差。最后对照完整终端 Schur 补测量 (1) 的最坏测试方向。未运行快速拟合、实际的一项抽样和有限位求解器。
