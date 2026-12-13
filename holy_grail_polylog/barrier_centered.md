# 不依赖接地点的残差筛选与加权谱隙

[顶点残差判据](barrier_voltage.md) · [静态消元](../icml_A_box_sdd_qp/barrier_reduce.md) · [有理数复核](checks/test_barrier_centered.py)

**子定理草稿。** 对任意连通线性图，若下文的加权谱隙至少为逆多对数，则一次线性预测后就能得到大小 $O(k\delta^2\,\mathrm{polylog})$ 的安全选集。允许少数弧的归一化系数远大于均方根。还可直接检查更弱的残差条件。该谱隙未证明在全部递归输入中成立。

## 1　两份指数的平均值互相约束

恢复[谱判据](barrier_voltage.md)中接地点的行列，$K$ 为连通拉普拉斯矩阵，$d$ 总和为零，$q$ 为真实势与预测势之差。可以任意选一个顶点概率向量 $\pi$，允许零项。定义
$$
 C_\pi=\operatorname{diag}(\pi)-\pi\pi^\top,\quad
 P_\pi=I-\mathbf1\pi^\top,\quad E^2=d^\top K^\dagger d,
$$
$$
 \gamma=\sup_{v\notin\operatorname{span}\{\mathbf1\}}
     \frac{|(P_\pi v)^\top D_d(P_\pi v)|}{v^\top K v},
 \qquad \nu=\sup_{v\notin\operatorname{span}\{\mathbf1\}}
     \frac{v^\top C_\pi v}{v^\top K v}.
$$
若 $1-\gamma>2E\sqrt\nu$，任意顶点对都满足
$$
 |q_a-q_b|\le s\,\operatorname{arsinh}
 \frac{E\sqrt{\mathcal R_{ab}}}
      {\sqrt{(1-\gamma)^2-4\nu E^2}} .                    \tag{1}
$$
若 $\pi$ 集中在一个点，$\nu=0$，这就是原接地判据。两个商都对平移不变。实施时任选一个点接地，对分子也删掉对应行列，用原来的随机幂估计即可，$P_\pi,C_\pi$ 只需对角乘法与内积。

证明取 $z_\pm=\exp(\pm2q/s)$，$m_\pm=\pi^\top z_\pm$。由原来的逐边配对，
$$
 \|z_\pm\|_K^2\le\pm z_\pm^\top D_d z_\pm
 \le\gamma\|z_\pm\|_K^2+2m_\pm E\|z_\pm\|_K .
$$
这里对 $z_\pm-m_\pm\mathbf1$ 展开，常数平方项因 $d$ 零和消掉。两个平均值不必分别控制。逐点 $z_+z_-=1$，故
$$
 m_+m_- -1=-z_+^\top C_\pi z_-
 \le \nu\|z_+\|_K\|z_-\|_K
 \le\frac{4\nu E^2}{(1-\gamma)^2}m_+m_- .
$$
解出平均值乘积的上界，再像原证明一样将两份边差相乘得 (1)。无需知道真实势的中位数或均值。

## 2　用任意残差路由检查一个正半定条件

给 $K$ 的各条边任定方向，关联列 $b_i$，电导 $w_i$，这里也包括线性图。取任意 $d=\sum b_i g_i$。令
$$
             h_v=\sum_{i\sim v}g_i^2/w_i,\qquad H=\sum_v h_v .
$$
若 $H=0$ 已经精确。否则取 $\pi=h/H$，定义
$$
 \zeta=\sup_v\frac{\sum_j h_j(v_j-\pi^\top v)^2}{v^\top Kv}
       = H\nu
$$
上确界只对非常向量取。由 $d^\top v=\sum_i g_i b_i^\top v$ 得 $E^2\le H/2$。同样令 $x=P_\pi v$，有
$$
 |x^\top D_d x|
 \le\sqrt{\sum_i w_i(b_i^\top x)^2}
       \sqrt{\sum_{i=ab}(g_i^2/w_i)(x_a+x_b)^2}
 \le\sqrt{2\zeta}\ v^\top K v .
$$
故 $\gamma\le\sqrt{2\zeta}$ 且 $2E\sqrt\nu\le\sqrt{2\zeta}$。特别地，若 $\zeta\le1/32$，则 (1) 分母至少 $1/\sqrt2$。只需检查中心化后的一个半正定矩阵与 $K$ 之比。可以用一次线性求解得到电流路由，也可用问题自带的路由。最小化 $H$ 未必最小化 $\zeta$。

## 3　从锚点直接产生路由

沿用[采样](../icml_A_box_sdd_qp/barrier_batch.md)的锚点 $a$，已吸收参数。取 $p=L^\dagger A a$，$y=x(p)$。设 $b=2\delta$，则
$$
 |\phi'(y_i)-\phi'(a_i)|\le b\sqrt{\phi''(a_i)} .
$$
写 $\ell_i=u_i/\sqrt{\phi''(y_i)}$，$\ell_0=(\sum_i\ell_i^2/k)^{1/2}$，$t_i=\ell_i/\ell_0$。残差 $d=A(y-a)$，直接用 $g_i=u_i(y_i-a_i)$，线性边上取零。由[标量不等式](barrier_reflect.md)，$\sqrt{\phi''(a_i)}|y_i-a_i|\le b/(1-b)$。锚点到盒壁两侧的距离相对变化各至多 $b/(1-b)$，故
$$
                |g_i|\le2 b\ell_i .                           \tag{2}
$$
这一预测只需一次线性求解和逐边反查。

定义质量 $m_v=\sum_{i\sim v}(1+t_i)$，只计非线性弧。定义 $\mu$ 为不超过一且满足下式的最大非负数，对每个顶点向量 $v$ 要求
$$
 \frac{v^\top L v}{\ell_0^2}
       +\sum_i\frac{t_i^2}{1+t_i}(b_i^\top v)^2
 \ \ge\ \mu\min_{\alpha\in\mathbb R}\sum_j m_j(v_j-\alpha)^2 .
                                                              \tag{3}
$$
右边允许辅助顶点质量为零。$L$ 连通保证 $\mu>0$。这里 $b_i$ 是关联列，$b$ 是标量步长上界。若所有 $t_i$ 在两个正常数之间，且非线性图在其端点上有归一化谱隙，则 $\mu$ 至少为该隙乘常数。线性图的附加能量可以进一步提高下界。

## 4　选集定理

设有一个下界 $0<\mu_0\le\mu$。取 $s=16 b/(\ell_0\sqrt{\mu_0})$。先假定 $s\ell_0\le1$。由 $w_i=s\ell_i^2/(1+s\ell_i)$ 和 (2)，有
$$
 h_j\le 4b^2 m_j/s,\qquad H\le16kb^2/s .
$$
后一式用 $\sum_i t_i\le k$。由 (3)，$v^\top K v\ge s\ell_0^2\mu_0\min_\alpha\sum m_j(v_j-\alpha)^2$。两式都对任意平移成立，故
$$
     \zeta\le\frac{4b^2}{s^2\ell_0^2\mu_0}=\frac1{64}.
$$
每条弧的 $\mathcal R_i\le1/w_i$。由 (1)，
$$
 \ell_i|b_i^\top q|
   \le s\ell_i\,\operatorname{arsinh}
      \left(\frac{4\sqrt k\,b\sqrt{1+s\ell_i}}{s\ell_i}\right).   \tag{4}
$$
对 $0<x=s\ell_i\le1$，右侧至多 $x\log(1+12\sqrt k/x)$。记 $r=1/64$，$P_k=\log(256(2+k)/r)$，将所有 $s\ell_i\ge r/(64P_k)$ 的弧预选。该函数递增，把阈值代入得未选弧右侧小于 $r/8$，因为 $\log(1+768\sqrt k P_k/r)\le 4P_k$。换回锚点梯度单位，$\sqrt{\phi''(y_i)/\phi''(a_i)}\le2$，故真实终点相对锚点的归一化导数变化至多 $b+r/4<r/2$。再用标量界，物理位移严格小于 $r\min(a_i,1-a_i)$。这是一次静态预选，甚至不用估计逐边电阻。

由于 $\sum_i\ell_i^2=k\ell_0^2$，所选总数满足
$$
          |S| \le (64P_k/r)^2 s^2 k\ell_0^2
              = O(k\delta^2 P_k^2/\mu_0).                   \tag{5}
$$
若 $s\ell_0>1$，全选仍满足 (5)，但不能据此启动递归。下界 $\mu_0$ 可用 (3) 左边作图，右边的质量方差作分子，按第 1 节估计最大商再取倒数且截为至多一。使用上界估计得到安全的下界，概率及算术模型限制同[原判据](barrier_voltage.md)。若预测并不精确，须以实际残差和实际梯度误差检查假设，不能把未计算的误差当零。

若整棵[静态消元递归](../icml_A_box_sdd_qp/barrier_reduce.md)的 $1/\mu_0$ 均由根对数的某个固定多项式控制，(5) 给出一次选集的条件算术时间界。这里没有证明谱隙在消元后保持，也没有证明有向网格或一般根图符合这一假设。若 $\mu$ 太小，可直接检查第 2 节的 $\zeta$，不必先用最坏情况的 (2) 估计所有输入。

## 5　固定接地点会损失什么

取左右各 $n$ 点的完全二分图。每条跨边有一条线性单位电导和一条从左向右的非线性弧。选择预测使所有 $\ell_i=1$，残差路由在每条非线性弧上都是同一 $g>0$。例如取 $y=1/2$，容量 $\sqrt8$，锚点 $a=y-g/\sqrt8$，$p=L^\dagger Aa$，费用 $c=-A^\top p$，便有该预测和残差。这里只是判据代数例子，未要求 $a$ 为上一采样点。$K$ 中每对总电导 $w=s+s/(1+s)$，$d$ 在两侧分别为 $\pm ng$。

均匀 $\pi$ 下，$K$ 在常数正交补上的最小特征值为 $nw$，因为每侧零和向量的特征值为 $nw$，两侧反号常向量为 $2nw$。故 $\gamma\le g/w$，$\nu=1/(2n^2w)$，$E^2=n^2g^2/w$。取 $g=s/128$ 即可通过 (1) 的前提。若任意固定一点作为唯一接地点，由左右对称可令它在左侧。用该点为零，左侧其他点为 $1+1/\sqrt n$，右侧为 $1-1/\sqrt n$ 的试探向量，带符号二次型为 $\Theta(n^{3/2}g)$，图能量为 $\Theta(nw)$。同一尺度的单点判据在充分大时全部失败。这里只比较判据能否通过，并未由此声称某个特定物理阈值一定安全。

## 6　任意中心仍可能在长距离上损失

取两条内部不相交的 $n$ 边路连接同一对端点，$n$ 是四的倍数。所有弧沿路从左到右，每条边同时放一条线性单位电导。取统一锚点 $a=3/4$、单位容量、$c=-Qa-(1+\delta)\nabla\Phi(a)$。仍用第 3 节预测，则 $y$ 统一，$g=y-a=\Theta(\delta)$，$d$ 仅在两端为 $\pm2g$。$K$ 每段电导 $w=s+s\ell^2/(1+s\ell)$，有 $s\le w\le2s$。两路合成一个环，没有割点。

对任意 $\pi$，把两路上第 $j$ 个位置都映到 $x=j/n$，用 $\pi$ 诱导此区间上的概率。考虑 $v_L=(1-4x)_+$ 与 $v_R=(4x-3)_+$。

* 若某个均值至多 $1/4$，该向量的中心化带符号二次型绝对值至少为 $g$，图能量为 $8w/n$，故 $\gamma\ge ng/(8w)$。
* 否则首尾四分之一区间各有至少 $1/4$ 的质量，由独立两次抽样的平方距离公式，$x$ 的方差至少 $1/64$。它的图能量为 $2w/n$，故 $\nu\ge n/(128w)$。又 $E^2=2ng^2/w$，所以 $2E\sqrt\nu\ge ng/(4w)$。

于是任何通过的尺度都有 $w>ng/8$。对每条边 $\mathcal R_i=(2n-1)/(2nw)$。式 (1) 的右侧至少为 $s\operatorname{arsinh}(\sqrt n g/w)$，充分大时至少为 $\sqrt n g/4$，因为 $\sqrt n g/w<8/\sqrt n$ 且 $s/w\ge1/2$。逆多对数步长下，即使对任意多个中心和尺度取最小值，这个预测的判据最终也会把全部边选入。

事实上两条路的全一弧向量是势梯度，$L=AA^\top$，所以 $Q$ 是投影且 $Q\mathbf1=\mathbf1$。真实新解也统一，各坐标满足 $\phi'(x)-\phi'(a)+(x-a)=\delta\phi'(a)$。由曲率下界，位移至多 $\delta/3$，没有一条边需要入选。损失来自用全图的电势跨度约束局部势差，不能据此否定其他预测或[弧坐标判据](barrier_reflect.md)。

[有理数程序](checks/test_barrier_centered.py)核对 100 个带非均匀系数的图上质量方差、谱隙、中心化符号矩阵、路由能量和 1,200 条边的电阻上下界，另检查四个二分图规模及 24 组路径中心的试探向量。两路上的对称向量按位置合并计算。这些检查不含概率估计或完整递归。
