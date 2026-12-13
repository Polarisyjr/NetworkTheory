# 同向改一对流量，只让净流走树路

[直接抽样](curve_draw.md) · [双轨道下界](curve_draw_rails.md) · [有理检查](checks/test_curve_split.py) · [网格试验](checks/curve_split_grid.py)

**条件归约，待独立复核。** 在原弧和反向辅助弧组成的二维空间内换基。两弧可在局部同时增加或同时减少。走树路时每处的分流比例不同，但可以用一次路径加执行。旧[蛇形网格](curve_draw_barrier.md)的坏状态在这套基下只需局部动作。一般图还缺动态总伸展保证。

## 1　每对两个方向

沿用[直接抽样第 1 节](curve_draw.md)的参数和记号。含回弧共 $q=N/2$ 对。下标 $+,-$ 依次为一对中的正向弧与反向辅助弧。只在正向弧构成的多重图上取树 $T$，按[基本环与割](curve_skew.md)定义有符号路径 $P_{fe}$。以下向量仅在所属弧对有两个非零坐标。逐对置
$$
 H=\max(s_+,s_-),\quad \tau=\min(s_+,s_-),\quad
 u=(s_+,s_-)/H,\quad v=(\tau/s_+,-\tau/s_-),\quad
 d=1+(\tau/H)^2,\quad l=v/d .
$$
有 $u\perp v,\ \|u\|^2=\|v\|^2=d$。令 $S=\operatorname{diag}(s)$。给出 $N$ 个归一化列 $V_i$ 和抽样系数 $w_i$，下表中 $e$ 表示非树边，$f$ 表示树边。

| 动作 | 列 | 系数 |
|---|---|---|
| 任意对 $j$ 的局部环 | $u_j$ | $z^\top u_j/d_j$ |
| $e$ 的净流环 | $l_e-\sum_f P_{fe}(\tau_f/\tau_e)l_f$ | $z^\top v_e$ |
| $f$ 的割 | $v_f+\sum_e P_{fe}(\tau_f/\tau_e)v_e$ | $z^\top l_f$ |

环改 $y$，物理方向 $S^{-1}V_i$。割改 $g$，物理方向 $-SV_i$。局部环在两弧上各加 $1/H$。令 $r=s_-^2/(s_+^2+s_-^2)$，则
$$
 S^{-1}l=(r,-(1-r))/\tau,\qquad Sv=\tau(1,-1).
$$
因此净流环的正向流减反向流正好走一个基本环，每条经过的边净改变量绝对值都是 $1/\tau_e$。割只需将树边一侧的点势平移 $\pm\tau_f$。两类线性不变量均保持。

对每个 $f,e$，交叉项为一正一负的 $P_{fe}(\tau_f/\tau_e)(z^\top l_f)(z^\top v_e)$。故
$$
             \sum_i w_i z^\top V_i
             =\sum_j ((z^\top u_j)^2+(z^\top v_j)^2)/d_j=Z .       \tag{1}
$$
即使两弧的读数相差很大，这个等式仍然精确。抽样权重只读一对的缓存和它的树内外标记。

## 2　条件期望和选树

取 $m_i=\sum_j a_j|V_{ji}|$（这里 $j$ 枚举单弧），$U_i\ge\max_j|V_{ji}|$。要求
$$
 \Lambda=\sum_i|w_i|m_i\le KZ,\qquad C=\sum_i|w_i|U_i\le KZ/F .
$$
按 $|w_i|U_i/C$ 抽一列，按上述物理方向乘以 $\delta\alpha_i\operatorname{sign}(w_i)$，$\alpha_i=\gamma/U_i$。[逐弧导数估计](curve_skew.md)只用纯环或纯割和 $\alpha_i|V_{ji}|\le\gamma$。于是由 (1)
$$
 \mathbb E[W-W']\ge p\gamma (Z-\Lambda/(32K))/C,\qquad
 \mathbb E A\le\delta\gamma\Lambda/(CF).
$$
这里 $A$ 是[直接抽样第 2 节](curve_draw.md)的归一化绝对变化量。因此原停止、失败概率和每轮 $O(NK^2(p+\log N))$ 期望费用的论证逐式成立。

静态选树仍可用 [M113](../paper_maxflow_single_chain/cones.md)。写 $a_j^*=a_{j+}+a_{j-}$，则 $\sum (a_j^*)^2\le56Z$。每个系数的绝对值至多 $3a_j^*$，每个本对向量的无穷范数至多一。分别计算局部和本对项，再加两个方向的路径项，得到
$$
 \Lambda\le 6\left[\sum_j(a_j^*)^2+
    \sum_{e\notin T}\frac{a_e^*}{\tau_e}
           \sum_{f\in\operatorname{path}_T(e)}a_f^*\tau_f\right].
$$
在[静态构造](curve_skew.md)中用 $a^*,\tau$ 替换 $a,s$，中括号至多 $(1+4P_0)\sum(a_j^*)^2$。可用逐列最大值作标签，因 $F\max_j |V_{ji}|\le m_i$，即使步幅向下舍入一倍也只需加倍 $K$。这只解决一个给定状态。

若按 $[\tau_j/\kappa,\tau_j]$ 内的权重取最小生成树，则可对所有列统一用上界 $\kappa$。允许步幅舍入使 $U_i\le2\kappa$。由 $\sum |w_i|\le2\sum |z_j|$ 和 $F\sum |z_j|\le48 Z$，$K\ge192\kappa$ 足以支付 $C$。单边改档和换树同[直接抽样第 5 节](curve_draw.md)。还须单独证明 $\Lambda$。

特别地，若对每对都有 $z_+/s_+=z_-/s_-$，则所有净流环和割的抽样权重均为零。若同对的 $s,z$ 分别相等，则 $\Lambda=\sum_j|z_j|a_j\le\sqrt{28} Z$。在[蛇形网格的指定状态](curve_draw_barrier.md)，活动部分满足后一条件，其他坐标 $z=0$。树路再长也不影响这一步。这没有给出整个时钟上的保证。

## 3　异比分流的延迟执行

沿用[直接抽样第 4 节](curve_draw.md)的路径操作和 M117 势差检查。每次刷新同时结算一整对。两次刷新间固定 $r,s$。

* 记录上次刷新的 $y_+^0,y_-^0$。动态树只存净流的有符号增量 $b$，局部另存同增量 $c$。点查时用 $y_+=y_+^0+c+rb,\ y_-=y_-^0+c-(1-r)b$。非树边用同样的记录单点改。换树时携带数值与剩余额度。刷新时先按旧比例结算再清零这两个增量，按新读数确定新比例。
* 置 $\theta=\delta\epsilon/64$。对净流累计绝对改变量设额度 $\theta/(8\tau)$，整条树路统一扣物理量并查询最小剩余额度。对局部同增量单点累计，额度 $\theta/(8H)$。因 $\max(s_+r,s_-(1-r))\le\tau$ 且 $s_+r+s_-(1-r)\ge\tau$，任一到期至少花费 $\theta/8$ 的归一化变化。均未到期时，任一弧的归一化流量误差至多 $\theta/4$。
* 固定时钟内两弧的梯度增量互为相反数。M117 每对保留一条真实边，以 $1/\tau$ 向上取二次幂分档，无通知净变化门槛 $\theta/8$，通知后相对刷新时的物理梯度净差达到 $\theta\tau/4$ 才刷新。任一原因刷新都在该步通知结束后重插真实边。两弧梯度误差分别至多 $3\theta s_\pm/8$。加权绝对变化至多 $2\sum A$。故原缓存证明适用，轮初全读也计费。
* 三种动作依次将 $\delta\gamma/(B_i H_j),\delta\gamma/(B_i\tau_e),\delta\gamma\tau_f/B_i$ 向下取到二次幂，其中 $B_i$ 是选定的正步幅上界标签，取 $\kappa$ 或逐列最大值。按实取步长反算 $U_i\in[B_i,2B_i)$ 并补偿概率。按[短尾数方案](curve_skew.md)，$s$ 只有 $\mathrm{poly}(P)$ 种值，故 $(s_+,s_-)$ 也只有多对数种。把这些取值导致的 $r,d^{-1},u,v,l$ 各项分母相乘，仍只有多对数位。物理净增量和同增量都是二进数，乘一次 $r$ 后只累加到旧流量，绝不对旧流量再乘 $r$。缓存 $x$ 的统一二进分母取 $p-1$ 次幂也只需多对数位。由此可对全部抽样质量使用公分母。

## 4　核对范围

[有理测试](checks/test_curve_split.py)用不等尺度、正反方向及改档序列，核对守恒、割空间、(1)、舍入补偿、静态代价和对称消项。[连续试验](checks/curve_split_grid.py)沿用直接抽样的三组单位容量三维网格、端面识别与放大的数值步长，全读并显式列树。每轮验算线性约束，最终验收整数流割。[记录](evidence/curve_split_grid.txt)的 `common` 是局部环次数，`sampled_K` 每 128 步抽查一次 $\Lambda/Z$。试验未实现动态树与延迟读数，也不能证明理论步长下的运行时间。
