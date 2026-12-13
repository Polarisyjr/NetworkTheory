# 两个局部判据与合并后的选集大小

[跨块投影](barrier_patches.md) · [中心化估计](barrier_centered.md) · [静态消元](../icml_A_box_sdd_qp/barrier_reduce.md)

**条件选集定理。** 沿用[分块与分层估计](barrier_patches.md)的记号。每块可任选以下一种判据，甚至同时使用。它们都只决定哪些弧可安全延伸。最终在原图上做一次试算，不对各块分别求解再拼接流量。

## 1　块内的弧坐标判据

只需监测非线性弧，$m_p$ 取这些弧的数量。以 $P_p$ 表示块 $p$ 内所有边的梯度投影，$Q_p$ 为其非线性弧主子矩阵，$T_p=2Q_p-I$。令 $\Lambda_p\ge\max(1,\|T_p\|_\infty)$，矩阵无穷范数取行绝对值和的最大值。

在该块用 $u,v,e,d$ 的非线性部分，$w=u+v$。由[分块等式 (1)](barrier_patches.md)及 $j=P_0z$，有
$$
             w=2j_{\rm nl}+(I-T_p)e+T_p\rho(w).                \tag{1}
$$
事实上 $C_p^\top q$ 是局部梯度，把等式投影到局部环流空间得到 $z_p-j_p=(I-P_p)(\bar e-\bar d)_p$。再取非线性部分，用 $w=2u+d$。这里的 $q$ 限制到副本上的势，未假定局部守恒。

取 $r=1/64$，$R_p=\min(r/2,1/\Lambda_p)$。若
$$
                 2H_p+(1+\Lambda_p)b\le R_p/2,               \tag{2}
$$
就可以不选本块任何一条弧。理由是 $|\rho_i(w_i)|\le w_i^2/4$，右侧映射把半径 $R_p$ 的闭盒映到自身。对实际 $j_{\rm nl}$ 固定后，不动点存在且唯一。存在性用闭盒不动点定理，唯一性由 $\|T_p\|_2\le1$ 与每个有限区间上 $|\rho'_i|<1$ 得到。故真实 $|u_i|\le|w_i|\le r/2$，物理位移严格在保留区间内。即使 $L$ 在本块内不连通，也不影响结论。

若 (2) 失败，可以暂取本块全部非线性弧，或另用其他判据。选入数至多
$$
          O\big(r^{-2}\Lambda_p^4\,m_p
                     [b^2+\min(1,H_p^2)]\big).
$$
这是因为失败时 $H_p\ge1$ 或 $b+H_p$ 至少为 $r/(8\Lambda_p^2)$。$\Lambda_p$ 可按[区间证书](barrier_reflect.md)用 Cauchy 估计求上界。直接使用 $\Lambda_p=\sqrt{m_p}$ 也总有效。

## 2　块内的中心化判据

对本块监测全部边，$m_p$ 取含线性边的边数。纯线性块不需选边，费用权重仍取零。令 $y=x(L^\dagger Aa)$ 为[线性预测](barrier_centered.md)，是对全图作一次的共同预测。下文只在块内求和。令 $\ell_i=u_i^{\rm cap}/\sqrt{\phi''(y_i)}$，其中 $u_i^{\rm cap}$ 是容量，$\ell_0^2=\sum_i\ell_i^2/m_p$，$t_i=\ell_i/\ell_0$，三者只在非线性弧上使用。取顶点质量
$$
       M_v=\sum_{i\sim v,\ {\rm nl}}(1+t_i)+\deg_{\rm lin}(v).
$$
线性边的度数按条数计。质量总和至多 $4m_p$。令 $L_p$ 是块内线性边拉普拉斯矩阵。取 $0<\mu_p\le1$ 满足
$$
 \frac{\psi^\top L_p\psi}{\ell_0^2}
       +\sum_{i\ {\rm nl}}\frac{t_i^2}{1+t_i}(b_i^\top\psi)^2
 \ge\mu_p\min_{\alpha\in\mathbb R}\sum_v M_v(\psi_v-\alpha)^2
                                                               \tag{3}
$$
对任意顶点向量 $\psi$ 成立。$b_i$ 为单位关联列。只要块的合并支撑连通，就存在正的 $\mu_p$。可用[谱估计](barrier_centered.md)独立下界各个局部谱隙。

令 $B_p=b+H_p$，$s=16B_p/(\ell_0\sqrt{\mu_p})$。若 $s\ell_0>1$ 则先全选。否则只选
$$
           s\ell_i\ge r/(64\log(256(2+m_p)/r))
$$
的弧。该规则的输入无需包含真实 $j$ 的方向或数值。

为证覆盖，用 $q$ 表示该块上真实的势误差，由 $C_pz_p=C_pj_p$ 得
$$
 L_p q+A_p(y_p-x_p)=A_p(y_p-a_p)-C_pj_p .                   \tag{4}
$$
左侧就是[被动响应](barrier_voltage.md)。右侧按边的路由可取
$$
 g_i=
 \begin{cases}
 u_i^{\rm cap}(y_i-a_i)-u_i^{\rm cap}j_i/\sqrt{\phi''(a_i)}
       &\text{非线性弧},\\
 -\sqrt{c_i}\,j_i &\text{电导为 }c_i\text{ 的线性边}.
 \end{cases}
$$
预测的曲率平方根与锚点的比值在 $[1/2,2]$ 内，所以两类 $|g_i|$ 分别至多 $2B_p\ell_i$ 与 $B_p\sqrt{c_i}$。在 $K=sL_p+\sum_i s\ell_i^2 b_ib_i^\top/(1+s\ell_i)$ 上，路由的顶点功率 $\sum_{i\sim v}g_i^2/w_i\le4B_p^2 M_v/s$。由 (3)，[中心化证明第 2–4 节](barrier_centered.md)的 $\zeta$ 至多 $4B_p^2/(s^2\ell_0^2\mu_p)=1/64$。逐边估计沿用该证明的 (4)，用 $m_p,B_p$ 替换 $k,b$。这里 $s\ell_0\le1$ 已保证 $B_p\le1/16$，从预测换回锚点时用的真实导数误差仍至多 $b$。于是未选弧严格在保留区间内，选入数至多
$$
     O\left(\frac{\log^2(2+m_p)}{\mu_p}\,
                       m_p[b^2+\min(1,H_p^2)]\right).
$$
$H_p\ge1$ 或 $s\ell_0>1$ 时也包含全选的费用。此处只对已知存在的真实 $q$ 作估计，无需单独求解可能缺乏线性接地的块。

## 3　一次预选的合并界

先选好每块采用的监测集和费用权重。记 $F$ 为各块所用上界因子的最大值，即第 1 节用 $r^{-2}\Lambda_p^4$，第 2 节用 $\log^2(2+m_p)/\mu_p$。按[分层估计 (4)](barrier_patches.md)直接求和，
$$
       |S|=O\big(F[M b^2+E\Gamma(1+\log(1/b))]\big).          \tag{5}
$$
若总边数 $M$ 至多为 $k$ 乘多对数，$F,\Gamma$ 均为多对数，且分块本身能在近线性时间内找到，这一步满足[静态消元的条件](../icml_A_box_sdd_qp/barrier_reduce.md)。全部相关调用仍须有统一保证。这条结论给的是跨块影响的计费，不能把任意图的 $\Gamma$ 视作常数。

## 4　长环和带很多平行弧的连接

在[两路长环](barrier_centered.md)中，把每段上的线性边与非线性弧合为一块。每块仅一条非线性弧，$\Lambda_p=1$。合并图有 $2n$ 个点、$2n$ 块，$r_0=1$，所以任意一轮 $\Gamma\le1$。取第 1 节判据，式 (5) 给出 $O(k\delta^2(1+\log(1/\delta)))$ 的上界，避免了单个全图中心化测试的全选。可以进一步在固定阈值 $r/16$ 就停止分层，因为 $b\le r/32$ 时 (2) 对 $H_p\le r/16$ 成立。因此本例选入上界改为 $O(k\delta^2)$。这里未断言通过该判据就必然没有误选。

更一般地，任意两端点之间的平行边可以合成一块。若块内 $C_p$ 各列系数绝对值之比至多常数 $D_0$，则局部梯度是一维的，投影的每行绝对值和至多 $D_0$。因此 $\Lambda_p\le1+2D_0$，且每个局部梯度向量均满足[分散条件](barrier_patches.md) $\chi\le D_0^2$。即使每块有很多弧，(5) 中 $\Gamma$ 仍至多 $D_0^2 r_0$。此时 $r_0$ 是合并平行端点后的独立环数。不同块的系数可以相差任意倍。

若把一般稀疏扩张图拆成单边块，$r_0$ 以及首轮 $\Gamma$ 都可能是线性级别。可以用全图谱判据处理部分此类输入。两种方法的适用条件没有合成对一般图的统一保证。
