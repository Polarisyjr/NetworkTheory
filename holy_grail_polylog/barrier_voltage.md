# 用带符号的顶点残差约束所有势差

[批量采样](../icml_A_box_sdd_qp/barrier_batch.md) · [判据能分开的情形](barrier_voltage_cases.md) · [有理数检查](checks/test_barrier_voltage.py)

**子定理草稿。** 给定任意预测势，只用其残差和一个加权图就能给出真实势差的逐边上界。大残差在多个点同时出现时，证书对总能量只取对数。它要求带符号的对角扰动相对于一张接地图足够小。尚未证明总能在多对数次试探内找到通过判据且选集足够小的预测势。

## 1　从顶点残差出发

吸收本步参数后，目标为 $\Phi(x)+x^\top A^\top L^\dagger Ax/2+c^\top x$。记 $A_i=u_i b_i$，$b_i$ 为单位关联列，$u_i>0$ 为容量。固定一个接地点，约去该行列，以下 $L$ 正定。令
$$
 x_i(p)=(\phi')^{-1}(-c_i-A_i^\top p),\quad
 F(p)=Lp-Ax(p),\quad F(p_*)=0 .
$$
给定任何预测 $p$，写 $d=-F(p)$，$q=p_*-p$，$y=x(p)$，$\ell_i=u_i/\sqrt{\phi''(y_i)}$。真实误差满足一张被动网络的平衡方程
$$
 d=Lq+\sum_i b_i f_i(b_i^\top q),\qquad
 f_i(t)=u_i\left[y_i-(\phi')^{-1}(\phi'(y_i)-u_i t)\right].
$$
$f_i$ 与 $t$ 同号。由[对数障碍的标量不等式](barrier_reflect.md)，归一化位移 $U$、导数变化 $V$ 满足 $|U-V|\le UV$，故 $|U|\ge |V|/(1+|V|)$。从而
$$
 |f_i(t)|\ \ge\ \frac{\ell_i^2 |t|}{1+\ell_i |t|}. \tag{1}
$$
对于 $q$ 的任意上水平集，跨割的各项方向一致，故它们绝对值之和等于该集合上的 $d$ 之和，接地点补齐零和。下面用指数函数同时处理这些切口。

## 2　一个可检查的充分条件

任选电势尺度 $s>0$，构造
$$
 K=sL+\sum_i\frac{s\ell_i^2}{1+s\ell_i}\, b_i b_i^\top,\quad
 D_d=\operatorname{diag}(d),\quad
 \rho=\|K^{-1/2}D_dK^{-1/2}\|_2.
$$
假设已证 $\rho\le\gamma<1$。对任意两点 $a,b$，包括接地点，记 $b_{ab}$ 为对应的关联列，$\mathcal R_{ab}=b_{ab}^\top K^{-1} b_{ab}$。则
$$
 \boxed{\quad
 |q_a-q_b|\le s\,\operatorname{arsinh}
 \left(\frac{\sqrt{\mathcal R_{ab}}\ \|d\|_{K^{-1}}}{1-\gamma}\right).
 \quad}                                                       \tag{2}
$$
其中 $\operatorname{arsinh}(t)=\log(t+\sqrt{1+t^2})$。判据使用带符号的 $d$。把 $D_d$ 换为 $\operatorname{diag}|d|$ 给出较强的假设，可能损失多项式因子。

**证明。** 分别取 $\sigma=\pm1$，令 $z_v=\exp(2\sigma q_v/s)$，接地点 $z=1$。对一条势差为 $t$ 的边，
$$
 \frac{|z_a-z_b|}{z_a+z_b}=\tanh(|t|/s)\le\min(|t|/s,1).
$$
由 (1)，该边响应的绝对值至少为它在 $K$ 中的电导乘上右侧的最小值，线性边也满足。把平衡方程与 $\sigma(z^2-\mathbf1)$ 配对，平方为逐坐标平方。每条边的贡献都至少为其电导乘 $(z_a-z_b)^2$，所以对 $v=z-\mathbf1$ 有
$$
 \|v\|_K^2\le\sigma v^\top D_d v+2\sigma d^\top v
          \le\gamma\|v\|_K^2+2\|d\|_{K^{-1}}\|v\|_K .
$$
于是 $|z_a-z_b|\le2\sqrt{\mathcal R_{ab}}\|d\|_{K^{-1}}/(1-\gamma)$。两种符号的左侧相乘正好得到 $4\sinh^2((q_a-q_b)/s)$，得 (2)。这里没有把顶点到零的两个距离直接相加，二者共同的大幅平移会消掉。证书本身不用计算真实解上的指数。

## 3　怎样选边

以 (2) 的右侧作 $B_i$，求多个通过的尺度时取逐边最小值。若 $p$ 来自同一预测，其他合法上界也可一起取最小值。令 $a$ 为本步锚点，$w_i=\min(a_i,1-a_i)/64$。若
$$
 [\phi'(y_i)-u_iB_i,\ \phi'(y_i)+u_iB_i]\ \subset\
 (\phi'(a_i-w_i),\ \phi'(a_i+w_i)),
$$
则该边可以使用二阶延伸，其他边全部加入 $S$。对于不同预测可分别生成安全名单后取并集。该规则直接覆盖真实解，因而一次[静态消元试算](../icml_A_box_sdd_qp/barrier_reduce.md)就够，前提是 $|S|$ 也在预算内。

特别地，当 $L$ 每点有到地电导 $\eta_v>0$，还可使用
$$
 \|q\|_\infty\le \max_v |d_v|/\eta_v . \tag{3}
$$
在正最大值处，其他被动边只会流出，负最小值处同理。更一般地，若能找到 $p^-,p^+$ 满足 $F(p^-)\le0\le F(p^+)$，就有 $p^-\le p_*\le p^+$。将方程差与正部配对，严格性来自接地 $L$，不需要每点有接地边。两个端点的单边界都可以直接用原函数检查。

## 4　如何估计谱量

以下在精确算术的图求解模型下给出常数余量的判别，允许拒绝接近临界的实例。设 $K=CC^\top$ 是带权接地关联分解，顶点数为 $n$，$M=K^{-1}D_d$。$M$ 在 $K$ 内积下自伴，谱半径为 $\rho$。取随机独立正负号向量 $\omega$，置 $x=K^{-1}C\omega$。对任一 $K$ 单位特征向量 $v$，$\langle v,x\rangle_K$ 的二阶矩为一，四阶矩至多三。因此其绝对值至少 $1/2$ 的概率至少 $3/16$，用二阶矩法作用在平方上。取 $O(\log(1/\nu))$ 个独立样本，记 $B$ 为 $\|M^j x\|_K$ 的最大值。以至少 $1-\nu$ 的概率
$$
           \rho\le(2B)^{1/j}\le (2\sqrt{m_K})^{1/j}\rho ,
$$
$m_K$ 是 $K$ 中边数。下界取绝对值最大的特征值所对应的特征向量，上界用 $C^\top K^{-1} C$ 是投影。取 $j=\lceil\log_2(2\sqrt{m_K})\rceil$ 即得二倍估计。若 $\rho\le1/4$，上界至多 $1/2$。同样的 $x$ 给出 $(b_i^\top x)^2$ 的期望为 $\mathcal R_i$，四阶矩界和分组中位数可同时得到常数因子的电阻上界，见[删除和收缩](barrier_ports.md)。$\|d\|_{K^{-1}}$ 只需一次求解。

每个新预测和尺度使用独立样本，按试探次数分配失败概率。$K$ 对 $s$ 单调增加，$\rho$ 由 Rayleigh 商知单调不增，精确谱判定可二分。每个固定预测和尺度的算术工作量为输入规模乘多对数，不含产生预测本身的工作。若算子和系数大小均在 $2^{\mathrm{polylog}}$ 内，多对数次连乘仍在此量级，带误差的判别应先扩大 $B$ 和电阻上界，再检查严格余量。这里只给出精确算术推导，未验证外部例程的完整有限精度实现。

## 5　与单个牛顿误差界的关系

令 $J=L+\sum_i\ell_i^2 b_i b_i^\top$，$\lambda=\|d\|_{J^{-1}}$。由 (1) 和 $|\ell_i b_i^\top q|\le\|q\|_J$，
$$
 \|q\|_J^2/(1+\|q\|_J)\le d^\top q\le\lambda\|q\|_J.
$$
当 $\lambda<1$ 时可直接用 $|b_i^\top q|\le\sqrt{b_i^\top J^{-1}b_i}\lambda/(1-\lambda)$。这个界便宜，往往更好。$\lambda$ 会在许多相似子图上按平方和增长，(2) 用一个相对谱条件取代 $\lambda<1$。[分离和测试](barrier_voltage_cases.md)同时记录它占优与不占优的情形。
