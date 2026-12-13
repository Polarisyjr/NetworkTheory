# 以可路由的边界注入控制重试次数

[真实终点的重试界](../icml_A_box_sdd_qp/barrier_true_tail.md) · [三维网格应用](barrier_patch_grid.md)

**条件子定理。** 把顶点分区，允许跨区弧在终点发生任意大变化。若区内无外部扰动时变化小，且每区能以足够余量和多对数能量路由跨区弧的净注入，那么把跨区弧预选后，所有区同时只需多对数轮重试。此处的能量用各区的最大值，不乘区数或跨区独立环数。

## 1　参考点和额外负载

用[顶点势表示](barrier_voltage.md)，在一个采样步固定锚点 $a$。线性网络由各区内部线性边、每个点向同一地的电导组成，区内电导矩阵记为
$$
            L_p=\operatorname{diag}(\eta)+ZZ^\top,\quad
            \eta\ge0,\quad L_p\succ0 .
$$
$Z$ 是区内线性边的加权关联矩阵，允许没有这些边。区内的非线性列记为 $A$，不含跨区弧。若另有跨区线性边，可把它们的增量计入外部注入，但必须另证其界。

令 $q$ 为相对预测势 $L^\dagger A_{\rm all}a$ 的真实势增量在本区的限制。对本区内部弧 $x$，设固定驱动 $l$ 为全图预测势下的原始导数右端。真实和无外部增量的参考方程分别为
$$
 \begin{aligned}
 L_p q&=A(x-a)+h, & \nabla\Phi(x)&=l-A^\top q,\\
 L_p q_0&=A(x_0-a), & \nabla\Phi(x_0)&=l-A^\top q_0.
 \end{aligned}
$$
其中 $h$ 为跨区弧从锚点到真实终点的物理流量增量对本区的净注入。参考方程是保持同一驱动，只把外部流量固定在锚点。它有唯一解，因为 $L_p$ 正定。假设已知
$$
          |x_{0i}-a_i|\le\min(a_i,1-a_i)/64 .
$$
该假设可用局部[行和界](barrier_patch_rules.md)中无跨块修正的情形验证。这里仅要求证明或认证，不要求精确求出参考点。

## 2　一个静态路由条件

记 $\sigma_i=\min(x_{0i},1-x_{0i})$。对每区的实际 $h$，假设存在某个标量 $\lambda$ 和向量 $f,g$，使
$$
 h-\lambda\eta=Af+Zg,\qquad
 |f_i|\le(1-\theta)\sigma_i,\qquad
 \sum_i(f_i/\sigma_i)^2+\|g\|^2\le W,\qquad 0<\theta\le1.     \tag{1}
$$
$f$ 的单位是归一化弧变量，容量已经含在 $A$ 内。标量 $\lambda$ 吸收可由统一平移产生的净负载。若取区内 $h$ 允许的一个集合并统一验证 (1)，就不需知道真实外部流量。可用 $\sigma_i\ge(63/64)\min(a_i,1-a_i)$ 验证更保守的条件。

令 $t=q-q_0-\lambda\mathbf1$，$z=x-x_0$，$v=\nabla\Phi(x)-\nabla\Phi(x_0)$。由 $Z^\top\mathbf1=A^\top\mathbf1=0$，
$$
 L_p t=Az+Af+Zg,\qquad v=-A^\top t .
$$
配对可得
$$
   E_p:=t^\top L_p t+\sum_i z_i v_i
                    =-f^\top v+g^\top Z^\top t .             \tag{2}
$$
若 $|z_i|\ge(1-\theta/2)\sigma_i$，则 $|f_i v_i|\le(1-\theta/2)z_i v_i$。其余坐标的整段到盒壁距离至少 $\theta\sigma_i/2$，故 $|v_i|^2\le8 z_i v_i/(\theta^2\sigma_i^2)$。用 Cauchy–Schwarz 合并它们与线性项，
$$
                 (\theta/2)E_p\le (3/\theta)\sqrt{W E_p},
             \qquad E_p\le36 W/\theta^4.                    \tag{3}
$$
这一界不要求未知真实流在每条边上都有容量余量，余量要求只加在比较路由上。

## 3　无需逐区相加

以 $x_0$ 为锚点把 $z_i,v_i$ 归一化为 $U_i,V_i$。两者同号，乘积 $z_i v_i$，且 $|U_i-V_i|\le z_i v_i$，所以 $|U_i|+|V_i|\le2\sqrt{E_p}+E_p$。从 $x_0$ 换回 $a$ 时曲率平方根的比值及倒数都不超过二，参考点自身的归一化位移和导数变化之和小于一。故对区内每一条弧都有
$$
            |Y_i|\le 1+4\sqrt{E_p}+2E_p .
$$
把全部跨区弧纳入 $S_0$，令 $M$ 取此上界对各区的最大值，则[重试定理](../icml_A_box_sdd_qp/barrier_true_tail.md)中 $B_M=0$，所需轮数
$$
      O\big((1+\max_p W_p/\theta_p^4)\log(2+k)\big).
$$
若只有少数区无法证明，可以将这些区的内部弧数加到 $B_M$ 上。仍须单独支付初始预选的规模。特别地，若跨区弧至多 $k\delta^2$ 乘多对数、每区代价多对数，且分区与界的获得也是近线性成本，就满足[一步递归要求](../icml_A_box_sdd_qp/barrier_reduce.md)。

这里用的是区内响应与外部可路由性两个假设。任意划分可能让外部负载集中在一个没有足够通道的点，或使区内本身存在大幅移动。尚无一般图上保证这两项同时成立的构造。
