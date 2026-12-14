# 只给逆矩阵的乘法，也可以恢复近似图

[隐式点对打包](curve_hidden_graph.md) · [终端图](curve_terminal_graph.md) · [标量与矩阵检查](checks/curve_hidden_matvec.py) · [记录](evidence/curve_hidden_matvec.txt)

**候选推论，依赖隐式点对打包，待独立复核。** 设 $L$ 是未知连通图拉普拉斯，$\Pi=I-\mathbf1\mathbf1^\top/n$。给出对称矩阵乘法 $x\mapsto Gx$，已知
$$
           L^\dagger/K\preceq\Pi G\Pi\preceq K L^\dagger .
$$
给定 $K\ge1$ 和位宽界 $p$，$L$ 的非零谱在 $[2^{-p},2^p]$ 内，$p$ 也覆盖 $\log n$、$\log K$ 和失败概率倒数的对数。算法只用 $\operatorname{poly}(p,K)$ 次乘法和 $n\operatorname{poly}(p,K)$ 额外工作，以高概率输出 $L$ 的 $\operatorname{poly}(p,K)$ 倍显式稀疏近似。先假定精确算术。第 3 节给出对高精度乘法的要求。

可以对照已有的矩阵字典恢复与拉普拉斯伪逆求解 <https://arxiv.org/abs/2310.18265>。本页强调用乘法次数和额外工作计费，采用[仅点对的隐式打包](curve_hidden_graph.md)避免显式枚举全部候选边。

## 1　保持隐藏图结构的连续移位

令 $M_t=\Pi+t\Pi G\Pi$。在 $\mathbf1^\perp$ 上有
$$
          M_t\approx_K \Pi+tL^\dagger,\qquad
          L_t=(\Pi+tL^\dagger)^\dagger=L(L+tI)^{-1},\qquad t>0.
$$
$L_t=I-t(L+tI)^{-1}$ 有零行和、非正非对角项，且核恰为常数，故仍为连通图拉普拉斯。非负性来自对 $L+tI$ 的最大最小值原理。

由 $t=2^{-p}$ 开始，每次翻倍，至 $2^p$ 结束。初始 $L_t$ 在常数正交补上介于 $I/2$ 和 $I$ 间，用 $\Pi$ 作第一份代理。它是完全图的均匀权拉普拉斯，可以直接用 $\Pi$ 作自己的矩形因子，乘法线性。后续相邻的 $L_t$ 双向至多差两倍。最后 $2^p L_{2^p}$ 在 $L/2$ 和 $L$ 之间。

## 2　从旧图制造下一份矩形因子

假设新一档的代理 $H$ 使 $H\approx_A L_t$。取 $F^\top F=H$，通常用归一化边差，行数至多 $n\operatorname{poly}(p,K)$。记 $D=F M_t^{1/2}$（仅供分析），则 $DD^\top$ 非零特征值都在 $[1/(AK),AK]$。

选 $U$ 为不小于 $AK$ 的最小四次幂尺度 $4^j$。取
$$
 f(x)=U^{-1/2}\sum_{i=0}^{s}{\binom{2i}i\over4^i}(1-x/U)^i,
 \qquad s=\lceil 10 U^2\rceil .
$$
在 $[1/U,U]$ 上有 $1-e^{-10}\le\sqrt x f(x)\le1$。实际上二项式级数系数单调不增，去掉前 $s+1$ 项后的尾和至多为原和乘 $(1-x/U)^{s+1}$。在零处不要求逼近。

只通过乘法实现
$$
             B=M_t F^\top f(F M_t F^\top).
$$
因
$$
 BB^\top=M_t^{1/2} D^\top f(DD^\top)^2 D M_t^{1/2},
$$
得到 $M_t/2\preceq BB^\top\preceq M_t$。由此调用[点对恢复](curve_hidden_graph.md)，可以统一用 $\kappa=4K^2$。得到新图 $H_{\rm new}\approx_{A_0} L_t$，其中 $A_0$ 为只依赖本题 $p,K$ 的已知多项式。每次都只用 $A=\max(2,2A_0)$，没有上一档的乘积。旧代理的误差只进入本次多项式的次数。新图只存显式加权边，不保留前一档的乘法电路。

这里需确认恢复子程序的输入范围也不会逐档增加。由 $M_t$ 的非零谱在 $[1,1+K2^{2p}]$ 内，$B$ 的任意两行之差平方介于 $1$ 和 $2(1+K2^{2p})$。可统一把打包的位宽参数取为 $p'=O(p+1)$ 乘足够大的常数。列数是上一份输出图的边数，它的对数为 $\log n+O(\log p'+\log K)$，取大常数后同样被 $p'$ 覆盖。并合只需 $2p+1$ 次。

## 3　算术和用途

若只给黑箱，假设请求 $2^{-h}$ 的绝对欧氏误差可在 $\operatorname{poly}(h,p,K)$ 的乘法费用倍率内实现，输入幅度及位宽也允许相应多项式。可放宽第 2 节常数，例如容许 $BB^\top$ 在 $[M_t/3,2M_t]$，统一增大 $\kappa$。$F$ 的平方根可预先二进舍入为相对误差 $1/10$ 以内，保留边差结构，扩大 $A$ 两倍即可。内层每次嵌入的矩阵乘法链长为 $\operatorname{poly}(p,K)$，单个线性运算的范数至多 $2^{\operatorname{poly}(p,K)}$。将链上各次舍入误差经后续算子范数相乘再求和，仍可用 $\operatorname{poly}(p,K)$ 位满足[恢复第 6 节](curve_hidden_graph.md)的坐标误差。格点分桶之后只把有理权重和离散结构传入下一次，不要求分桶结果与无限精度完全相同。固定精度带噪乘法不在本推论内。

若目标为解 $\Pi G\Pi x=b,\ b\perp\mathbf1$，可用恢复的稀疏图直接作近似逆。因为 $H^{1/2}\Pi G\Pi H^{1/2}$ 在 $\mathbf1^\perp$ 上的谱界均为多对数，在 $H^\dagger$ 范数下做预条件 Richardson 迭代，取步长为已知谱上界的倒数，$\operatorname{poly}(p,K)\log(1/\epsilon)$ 次原矩阵和稀疏图乘法可得相对误差 $\epsilon$。不需要在每次迭代里解另一个图方程。

[检查](checks/curve_hidden_matvec.py)以小图稠密运算隔离验证这一推论所用的矩形变换。各档故意重新给一份带扰动的代理，检查零特征值、截断级数和全谱裕量。未在每一档串行运行点对打包，未验证高精度黑箱的运行时间。
