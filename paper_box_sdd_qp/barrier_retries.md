# 更换障碍后，越界平方和怎样变化

[原试算](barrier_batch.md) · [标量界](../research_polylog_maxflow/barrier_reflect.md) · [阻尼路径](../research_polylog_maxflow/barrier_damping.md) · [串联下界](barrier_chain.md)

**子定理草稿。** 在同一采样点，只要本轮换回真实障碍的每个坐标满足 $|w_i|\le 1/2$，下一轮未选坐标的越界平方和至多是本轮的 $1/3$。允许已经入选的坐标任意移动。大幅越界不满足这个条件。

## 1　延伸和误差

沿用[标量表示](../research_polylog_maxflow/barrier_reflect.md)的 $w=u+v,d=v-u$。固定 $r=1/64$，$s_i=\min(a_i,1-a_i)$，物理坐标 $a_i\pm rs_i$ 在 $w_i$ 轴上给出闭区间 $I_i$。区间含 $[-r,r]$ 且包含于 $[-1/16,1/16]$，因为两端有 $r\le |u_i|\le\sqrt2r$，$v_i$ 同号且 $|v_i|\le(17/16)|u_i|$。

二阶 Taylor 延伸对应 $d=\widetilde\rho_i(w)$，在 $I_i$ 内等于真实的 $\rho_i$，两侧是端点切线，因为外侧 $v$ 对 $u$ 仿射且接口导数连续。由[标量导数界](../research_polylog_maxflow/barrier_reflect.md)和 $F(t)=\sqrt{4+t^2}-2$ 的凸性，
$$
 |\widetilde\rho_i'|\le\kappa=1/32,\qquad
 |\widetilde\rho_i(w)|\le \min(\kappa |w|,F(|w|)).
$$
第二项来自端点的函数值和斜率绝对值分别至多 $F$ 和 $F'$。记 $d^S$ 在 $S$ 用真实函数，在 $G=\bar S$ 用延伸。允许固定阻尼 $0\le\beta\le1$，每轮精确试算为
$$
 w=h+\beta T d^S(w),\quad h=2(I+R)^{-1}e,\quad T=I-2(I+R)^{-1}.
$$
$\beta=1$ 就是原试算。$\beta<1$ 时右端严格收缩，存在唯一解。定义 $\theta_i(x)=\operatorname{dist}(x,I_i)$ 和 $Z(S)=\sum_{i\in G}\theta_i(w_i)^2$。

## 2　标量更换不等式

旧试算的某个延伸坐标为 $x$，改成真实障碍后取任意值 $y$。若 $|x|\le 1/2$，则
$$
 A_i=(\rho_i(y)-\widetilde\rho_i(x))^2-(y-x)^2
 \le \tfrac54 x^2\theta_i(x)^2 \le \tfrac5{16}\theta_i(x)^2. \tag{1}
$$
若 $|y|\ge1$，由 $|y|-F(|y|)\ge3-\sqrt5>|x|+|\widetilde\rho_i(x)|$ 得 $A_i\le0$。否则 $\rho_i$ 在 $[-1,1]$ 内 Lipschitz 常数至多 $1/\sqrt5$。从 $I_i$ 最近点走到 $x$，两个函数导数绝对值各至多 $|x|/2$，故函数差至多 $|x|\theta_i(x)$。令 $q=|y-x|$，对 $(q/\sqrt5+|x|\theta_i(x))^2-q^2$ 配方得 (1)。

设本轮加入 $J\subseteq G$，含所有真正越界坐标，允许额外加入靠近边界的坐标。新试算为 $w'$，$G'=G\setminus J$。按各自使用的函数计算每个坐标的平方差之差 $A_i=(\Delta d_i)^2-(\Delta w_i)^2$。因 $\|\Delta w\|\le\|\Delta d\|$，总和非负。旧 $S$ 上 $A_i\le0$，$G'$ 上 $A_i\le-(1-\kappa^2)(\Delta w_i)^2$。若 $J$ 全部满足 (1) 的前提，称本轮为温和更换。于是
$$
 Z(S\cup J)\le\|\Delta w_{G'}\|^2
             \le\frac{5}{16(1-\kappa^2)} Z(S)< Z(S)/3
$$
最后一个严格不等式用于 $Z(S)>0$，零时新解不变。第一步用到了 $w_i\in I_i$ 对所有 $i\in G'$ 成立。

## 3　何时可以停止

用[原选择阈值](barrier_batch.md)的 $3rs_i/4$，检测误差至多 $rs_i/8$。每个新加入的坐标满足 $|w_i|\ge5r/8$，留下的坐标物理位移至多 $7rs_i/8$。可用带误差界的 $|w_i|$ 上界判定温和性，例如绝对误差 $1/128$、估计值不超过 $31/64$。

若 $Z(S)\le(r/8)^2$，所有未选坐标都温和。更换后剩余坐标的 $w$ 各移动至多 $r/(8\sqrt3)$。因 $u(w)$ 为 1-Lipschitz 且 $\sqrt{D_{ii}}s_i\ge1$，其物理位移至多 $(7/8+1/(8\sqrt3))rs_i$。这时新试算已经解出全真实方程。算法可在每次试算后先用误差至多 $rs_i/64$ 的估计，检查剩余位移是否全小于 $31rs_i/32$。此检查足以认证，也必能识别上述情形。无新增同样可停。这里判定的是精确试算解的性质，返回值另满足所需的求解精度。

由[阻尼能量界](../research_polylog_maxflow/barrier_damping.md)，任意一轮 $Z(S)\le4E/(1-\kappa^2)$，$E=O(k\delta^2)$。故连续温和更换最多 $O(\log(2+k))$ 轮。若期间出现大幅越界，不能跨过该轮套用收缩。

## 4　复核范围

[有理数程序](checks/test_barrier_retries.py)用单点网络、三个负载和 $2^{28}$ 条聚合源边构造连续三次更换，每次只加入一条。用有理区间夹住每轮势，检查下一轮平方和。该例直接按物理边界 $rs_i$ 判定，未用提前加入的缓冲带。另有 4,000 组标量对检查 (1)，其中 520 组 $A_i>0$。

[浮点重放](checks/barrier_retries.py)在[记录](evidence/barrier_retries.txt)的 12 组网格上都只遇到温和更换。网格对提前加入者以边界的 $|w_i|$ 作保守上界。串联例长度 32、128、512 分别出现 2、5、15 轮大幅越界。网格步长高于理论设定，记录中的零比值只表示在输出精度和筛选阈值下为零。
