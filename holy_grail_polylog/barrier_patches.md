# 按边分块，把跨块电流单独计费

[单次采样](../icml_A_box_sdd_qp/barrier_batch.md) · [局部选边](barrier_patch_rules.md) · [测试](checks/test_barrier_patches.py)

**子定理草稿。** 给定任意边分块，允许不同块共享任意多个顶点。仅对块与块之间的环路方向做分层估计。若块内能用[局部判据](barrier_patch_rules.md)，选边代价中原来的全图逆谱隙可换成块内参数和一个跨块参数。这个方法不要求全图扩展，也未证明所有图都能找到合适的分块。

## 1　把线性边一起放到边空间里

沿用[归一化记号](barrier_reflect.md)。$a$ 为锚点，$D=\operatorname{diag}\phi''(a)$，$x$ 为未知真实终点，$L=ZZ^\top$，每个 $Z$ 列是单位关联列乘线性电导的平方根。令
$$
 C=[A D^{-1/2}, Z],\quad q=L^\dagger A(x-a),\qquad
 z=(u,-Z^\top q),\quad u=D^{1/2}(x-a).
$$
令 $v=D^{-1/2}(\nabla\Phi(x)-\nabla\Phi(a))$，$e=-D^{-1/2}\nabla f(a)$，$d=v-u$。带横线表示在线性边补零。驻点给出
$$
                  Cz=0,\qquad z+C^\top q=\bar e-\bar d .       \tag{1}
$$
设 $b=2\delta\ge\|e\|_\infty$，$\delta\le2^{-12}$，$E=\|e\|_2^2/(1-b)^2$。有一个分解
$$
                    z=z_2+z_1,\qquad
 \|z_2\|_2^2\le 2E,\quad \|z_1\|_1\le E,\quad
 z_1\text{ 只在非线性弧上有支撑}.                         \tag{2}
$$
事实上 $\sum u_i v_i\le E$ 且 $\sum|u_i-v_i|\le E$。每个非线性坐标把带原符号的 $\min(|u_i|,|v_i|)$ 分给 $z_2$。线性部分全部给 $z_2$，因为
$\|Z^\top q\|^2=e^\top u-u^\top v\le\|e\|\sqrt{u^\top v}-(1-b)u^\top v\le E$。
只需在分析中使用这个未知分解。

## 2　共享顶点的精确修正

把 $C$ 的所有列按块分组。在每个块内保留自己的端点副本，即使原图中两个块共用顶点，余下的块对角关联矩阵记为 $C_0$。不连通的块可以再拆开。令
$$
 P_0=C_0^\top(C_0 C_0^\top)^\dagger C_0,\qquad
 P=C^\top(CC^\top)^\dagger C,\qquad J=P_0-P .
$$
由于全图势可复制到各块，$\operatorname{im}P\subseteq\operatorname{im}P_0$。因此 $J$ 是正交投影，像空间为 $\operatorname{im}P_0\cap\ker C$。设 $r_0=\operatorname{rank}J$。连通全图且块各连通时
$$
 r_0=\sum_p (|V_p|-1)-(|V|-1).
$$
这正是“原顶点与块”二分关联图的独立环数，一个块与它用到的每个顶点各连一次，重边端点不重复计数。

定义真实的跨块修正 $j=P_0z=Jz$。每块有 $C_p z_p=C_p j_p$，因此内部顶点上的修正净注入为零，只有共享点可能非零。$j_p$ 是实现这组边界净注入的最小二范数向量。各块无需猜测真实终点的绝对势。

## 3　移走整块后仍能计算的投影

令 $G$ 为暂时留下的若干整块，$S$ 为其他块。全图上收缩 $S$ 内每条边的两端，保留 $G$ 列，包括变为零列的自环。得到矩阵 $C^{/S}$。局部图只保留 $G$ 各块，**局部副本不作这次全图收缩**。记
$$
       J_G=P_{0,G}-(C^{/S})^\top
                  [C^{/S}(C^{/S})^\top]^\dagger C^{/S}.
$$
同样是正交投影，且
$$
 j_G=J_G z_G,\qquad
 \operatorname{im}J_G=\{y_G:y\in\operatorname{im}J\},
 \qquad \operatorname{tr}J_G\le r_0 .                        \tag{3}
$$
第一式因为 $C^{/S}z_G=0$，并且局部投影按整块限制。像空间的正向包含只需把原来的全图守恒式按收缩分量求和。反向，若 $y_G$ 是局部梯度且收缩后守恒，则 $C_G y_G$ 在每个 $S$ 分量内总和为零。可以用 $S$ 上的流补齐守恒，再将该补流投到 $S$ 的局部梯度空间，保持各块的全部净注入。拼起来就得到所需延伸。故即使连续收缩，秩也不会增加。$J_G$ 一般不等于原投影的主子矩阵。

## 4　从平方与一次预算得到分层估计

每个有非线性弧的块 $p$ 预先指定监测集 $I_p$，至少包括本块全部非线性弧，可额外包括线性边。纯线性块可以一直保留且不监测。记
$$
      h_p=\max_{i\in I_p}|j_i|,\qquad
      \tau_p(G)=\max_{i\in I_p}(J_G)_{ii}.
$$
如果所有留下的 $h_p\le H$，则由 (2)–(3)
$$
 \|j_G\|^2=\langle j_G,z_G\rangle
       \le \sqrt{2E}\|j_G\|+HE,\qquad
 \|j_G\|^2\le 2(1+H)E .
$$
因此 $h_p^2\le 2(1+H)E\tau_p(G)$。这个计算避免了直接用 $\|z\|^2=O(E+E^2)$ 造成的额外因子。

下面取 $0<\delta$，令 $H$ 从至少 $1+\sqrt{2E}+E$ 的相邻二次幂开始，$G$ 初始包含所有块。每轮估计
$\tau_p(G)\le\widehat\tau_p(G)\le3\tau_p(G)$。若
$$
                2(1+H)E\widehat\tau_p(G)\ge H^2/4,
$$
就给这块标记上界 $H_p=H$ 并从 $G$ 移走。此处的移走只结束本块的估计，**并不要求把本块所有弧加入真实障碍选集**。随后 $H$ 减半。到 $H\le b$ 时给尚未标记的块 $H_p=b$。以上不变量保证每个 $h_p\le H_p$。若 $E=0$ 可直接返回锚点。

记每块费用权重为 $m_p$，取非线性弧数或含线性边的总边数，纯线性块权重为零。令 $M=\sum_p m_p$，在实际各轮中取
$$
             \Gamma=\max_G\sum_{p\in G}m_p\tau_p(G).
$$
则
$$
 \boxed{\quad \sum_p m_p\min(1,H_p^2)
  \le M b^2+O\big(E\Gamma(1+\log(1/b))\big).\quad}             \tag{4}
$$
在尺度 $H$ 被移走的每块满足 $H^2\le24(1+H)E\tau_p(G)$。$H>1$ 时付出的权重至多 $48 E m_p\tau_p(G)/H$，几何级数可求和。$b<H\le1$ 时每一轮按 $48E\Gamma$ 计。剩余块直接按 $b^2 M$ 计。

总有 $\Gamma\le(\max m_p)r_0$。更细地，若每个 $y\in\operatorname{im}J$ 都满足
$$
             m_p\max_{i\in I_p}|y_i|^2\le \chi\|y_p\|^2 ,
$$
则 $\Gamma\le\chi r_0$。因为 (3) 把同一不等式传给每个剩余子空间，取其标准正交基并按行求平方和即可。也可以用实际各轮的对角元上界直接核算 $\Gamma$。

## 5　实现

每轮用并查集作全图收缩。对随机正负号向量 $\omega$ 分别作一次局部和一次收缩图的电流投影，**同一个输入**下相减得到 $J_G\omega$。因为 $J_G^2=J_G$，每坐标的二阶矩恰为对应对角元。分组平均再取中位数可同时得到三倍上界，做法同[删除与收缩](barrier_ports.md)。一轮对全部局部块的输入总规模至多为原图规模的常数倍。轮数 $O(\log(2+k)+\log(1/b))$，对自适应试探逐轮分配失败概率。这里给出精确算术的图求解归约。带求解误差时可对尺度 $H$ 直接检查带加性余量的移走阈值，不能把两个独立对角估计相减当成相对精度估计。

分块本身是输入参数。式 (4) 约束的是修正的逐块上界，转成正确选集需要[局部判据](barrier_patch_rules.md)。
