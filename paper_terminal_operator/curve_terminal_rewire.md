# 固定终端，任意重接，读取指定内部边

[两图转换](curve_cross_transfer.md) · [终端图](../paper_graph_recovery/curve_terminal_graph.md) · [原改权查询](../research_polylog_maxflow/curve_signed_block.md) · [程序](checks/curve_cross_transfer.py) · [记录](evidence/curve_cross_transfer.txt)

**候选推论，待独立复核。** 把所有可能重接的边先拿出底图。用一个终端图编码进入底图的净需求，再用两图之间的电流表读回任意内部边。直接在流量坐标上做约束迭代，可以避免按新增边的电导与底图的比值收费。

## 1　结论

给静态正电导图 $G$ 和预先指定的 $t$ 个终端 $T$。给 $0<\epsilon\le 1/2$，$P_\epsilon=\operatorname{poly}(p,1/\epsilon)$，$p$ 覆盖规模对数、位宽、精度位数及失败率倒数的对数。以 $(m+n)P_\epsilon$ 工作预处理。查询时指定终端间任意正电导多重图 $E$，允许空图、连接底图不同分量、重新断开。每次把当前的 $E$ 全部计费。另指定底图边集 $I,S$，分别是允许输入的位置和要求读出的位置。用
$$
         (1+t+|E|+|I|+|S|)P_\epsilon                              \tag{1}
$$
工作处理下列查询。

* 对支撑在 $I\cup E$ 的向量，在 $S\cup E$ 读出新图归一化梯度投影或环投影，二范数误差至多 $\epsilon$ 乘输入范数。
* 给支撑在终端上的平衡点需求，在 $S\cup E$ 读出新图电流，二范数误差至多 $\epsilon$ 乘**新图完整电流**的范数。平衡指在每个新分量求和为零。

预处理事件对所有选择同时有效，求解器按实际调用给失败预算。固定逆多对数精度时两项费用均为所列规模乘多对数。与[原改权查询](../research_polylog_maxflow/curve_signed_block.md)相比，这里需事先圈定全部可能变化的端点，允许边的增幅任意大，且无需保留相对于某次连接状态的谱下界。例如，三维盒上可把穿过一个指定截面的全部边拿出，两个半盒各自可以任意缺边。每次重接可从一条窄桥切换到整面连接，费用含两侧截面点数和当次全部接线。

## 2　把任意强的新边放进等式约束

记 $F_A$ 为图 $A$ 的归一化散度，$L_A=F_A F_A^\top$。取[终端图](../paper_graph_recovery/curve_terminal_graph.md) $H$，使 $L_H$ 与 $G$ 在 $T$ 上的 Schur 补相差 $\kappa=\operatorname{poly}(p)$ 倍。按底图各分量独立构造，补零到全点集。固定终端势后最小化其余势的能量，得 $L_H\preceq\kappa L_G$。故可以预处理
$$
    X=F_G^\top L_G^\dagger F_H,\qquad K=X^\top X .
$$
设 $J_H$ 为 $H$ 的梯度投影。任何终端需求在 $G$ 中的最小能量等于它在 Schur 补中的最小能量。对需求 $F_H y$ 应用逆二次型比较得到
$$
             \kappa^{-1}J_H\preceq K\preceq\kappa J_H .             \tag{2}
$$
特别地 $H$ 的每个非空终端分量与对应底图分量中的终端集相同。

投影查询令 $a$ 是底图边输入，$d$ 是新边输入，$b=F_E d$。点需求查询令 $a=0$，$b$ 为所给需求。取 $u=J_G a$。要读的完整电流为
$$
      (u+Xy_*, z_*),\qquad
      (y_*,z_*)=\arg\min_{F_H y+F_E z=b}
         \tfrac12\|u+Xy\|^2+\tfrac12\|(I-J_H)y\|^2+\tfrac12\|z\|^2 . \tag{3}
$$
事实上，给定 $z$ 后底图所需散度为 $F_G a+b-F_E z$，可行当且仅当 $b-F_E z$ 能在 $H$ 内路由。取任一可行 $y$，最小范数底图流就是 $u+Xy$。附加项只把 $y$ 的无用环流置零。投影查询时总散度为输入散度，因此 (3) 给出梯度投影，减回输入即得环投影。

## 3　误差只看终端近似倍数

令 $w=(y,z)$，$M=\operatorname{diag}(K+I-J_H,I)$，$g=(X^\top a,0)$，其中 $X^\top u=X^\top a$。由 (2) 有 $I/\kappa\preceq M\preceq\kappa I$。设尺度 $B$ 是第 1 节中的输入范数或完整电流范数。两种情况均有
$$
     \|u+Xy_*\|^2+\|z_*\|^2\le B^2,\quad
     \|y_*\|\le2\sqrt\kappa B,\qquad \|w_*\|\le3\sqrt\kappa B .
$$
投影情形第一式来自正交投影压缩，第二式用 $y_*=J_H y_*$。点需求情形第一式直接取等。

用[两图表](curve_cross_transfer.md)和[底图投影表](curve_signed_mass.md)取误差 $\delta=\epsilon/(100\kappa^3)$ 的 $K_0,X_0,J_0$。只需读取 $K_0$ 全表、$X_0$ 在 $I\cup S$ 上的行和 $(J_0)_{SI}$。按端点存储给出 (1)。替换 $K,X$ 得 $M_0,g_0$，先把 $J_H$ 保留为精确投影。$M_0$ 的谱在 $[1/(2\kappa),2\kappa]$ 内。设替换后的解为 $w_0$。因约束相同，$w_0-w_*$ 属于齐次可行空间，在该方向上两份一阶条件均为零。相减得
$$
   \|w_0-w_*\|\le 2\kappa\delta(\|w_*\|+\|a\|)
                     \le 8\kappa^{3/2}\delta B .
$$
用 $(J_0)_{SI}a_I+(X_0)_{S:}y_0$ 和 $z_0$ 输出，误差至多
$\delta(\|a\|+\|y_*\|)+(\sqrt\kappa+\delta+1)\|w_0-w_*\|\le\epsilon B/2$。约束中的 $F_E$ 没有出现在扰动倍数里。

## 4　执行

记 $A=[F_H\ F_E]$，$w_f=A^\top(AA^\top)^\dagger b$，$Q=I-A^\top(AA^\top)^\dagger A$。分量平衡可在 $H+E$ 上先检查。$w_f$ 是最短可行解，$\|w_f\|\le\|w_*\|$。从 $w_f$ 开始，反复做
$$
         w\gets w_f+Q\big(w-w_f-(M_0w+g_0)/(2\kappa)\big).
$$
$w_0$ 是不动点，在全空间收缩率至多 $1-1/(4\kappa^2)$。取 $O(\kappa^2\log(2\kappa/\epsilon))$ 步即可使解误差至多 $\epsilon B/(16\sqrt\kappa)$。每次 $Q,J_H$ 乘法及初值只用终端图上的拉普拉斯求解。沿用前稿的高精度求解器模型，若初值误差至多 $\rho B$、两种投影乘法误差各至多 $\rho$ 乘其输入范数，则单步新增误差至多 $O(\rho\sqrt\kappa B)$，因为精确迭代范数至多 $10\sqrt\kappa B$，近似迭代可归纳放宽到 $12\sqrt\kappa B$。几何和至多 $4\kappa^2$，取 $\rho=c\epsilon/\kappa^3$ 且绝对常数 $c$ 足够小即可。初值用能量相对误差即满足要求。定点算术可用物理散度坐标输入点需求，零输入单独处理，非零点需求有 $\|b\|/\|A\|\le\|w_*\|\le3\sqrt\kappa B$ 的尺度保证。投影输入计算 $F_Ed$ 时按 $B$ 给绝对误差，非零谱及倒数由路径和位宽界住，留 $O(p)$ 保护位。无需相对逼近相消后可能极小的 $F_E d$。

**同一组终端、底图不动的另一种查询。** 若只给终端需求且 $E$ 为空，可以直接在 $H$ 上求最短流 $y$，则 $Xy$ 就是底图电流，$\|y\|^2\le\kappa B^2$。取[两图转换](curve_cross_transfer.md)的高精度电路版本，预处理 $(m+n)A_2$ 后，以 $tP+(1+B^2/\eta^2)A_2$ 工作报告全图逐项 $\eta$ 近似。此时无需预先指定读数边。对比[一般点需求](../research_polylog_maxflow/curve_demand_sample.md)，这里分开了终端数和样本数，代价是预先给定终端集合。

**限制。** 式 (1) 的固定精度不提供高精度的逐项相对保证。没有省去终端数或当前接线总数，也没有给出在线移动终端的更新界。[小图程序](checks/curve_cross_transfer.py)用稠密矩阵和显式扰动检验 (3) 及其稳定性。
