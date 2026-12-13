# 在近线性时间内近似每个开放区间的路径矩阵

[单比特定位](curve_one_bit.md) · [偏移展开](curve_edge_load.md) · [分批预测](curve_bit_batches.md) · [实现](checks/curve_open_spectrum.py) · [核对](checks/test_curve_open_spectrum.py)

**方向 A 的谱估计草稿，待独立复核。** 二进位筛选使每张开放表分成等大的方块。每块用一个秩一矩阵近似，两个因子直接从两端各 $w$ 层求出。所有块合起来一次线性扫描级别的计算就够，谱误差只比平均行和的平方根大多对数倍。即使允许保留块大小除以多对数个方向，平方根量级的误差仍在。第 6 节解释为什么这还不能预测闭合。

## 1　矩阵和结论

用[单比特问题](curve_one_bit.md)第 1 节的 $N=2^b,a,h,w,e,k,U,W$ 和独立端点样本。每个对齐的第 $j$ 级区间长 $J=w2^j$，本篇只用 $0\le j<h$。记
$$
      d=c_j,\quad c_j=jw\ (j<h-1),\quad c_{h-1}=(h-1)w+e,
      \qquad M=N/2^d,\quad B=\begin{cases}W&j<h-1,\\ U&j=h-1.\end{cases}
$$
对每个低 $d$ 位类 $C$，定义 $M$ 阶矩阵 $H$。$H_{xy}$ 数从 $x\in C$ 到 $y\in C$ 的区间路径，编号元组逐条计重，要求所有对齐子区间通过低位比较。每行期望总数为 $B$。令
$$
 u_x=\frac{\#\{\text{从 }x\text{ 走完最初 } w\text{ 层的路径}\}}W,\qquad
 v_y=\frac{\#\{\text{从 }y\text{ 反走最后 } w\text{ 层的路径}\}}W .
$$
两个计数无筛选，**不要求这两段的另一端在 $C$ 中**。当 $J=w$ 时两段使用同一批边。

任给常数 $D>0$，以至少 $1-O(N^{-D})$ 的概率，以下对所有区间和所有块同时成立。$P$ 表示可随式子增大的 $a$ 的固定次幂，次数允许依赖 $D$。
$$
 \boxed{\quad \left\|H-\frac{B}{M}uv^\top\right\|_{2\to2}
             \le P\sqrt B.\quad}                                  \tag{1}
$$
$u,v$ 非负，最大坐标至多 $P$，平均值为 $1\pm P/\sqrt M$。特别地，每个非负向量 $x$ 同时有
$$
          \|x^\top H\|_2^2
                \le P\left(B\|x\|_2^2+\frac{B^2}{M}\|x\|_1^2\right).       \tag{2}
$$
对转置也成立。即使事后选取秩至多 $M/P'$ 的任意矩阵，谱误差也至少为 $\sqrt B/3$，$P'$ 为充分大的固定多对数。

每段 $w$ 层的两端计数都用从全一向量开始的逐层加法求。所有基础段只需 $O(Nk)$ 次整数加法，第 $j$ 级直接引用首末基础段的向量。各类的向量求内积、按组广播即可应用 (1) 中的近似。全区间计算用 $\widetilde O(N)$ 个字操作。极端图的中间整数至多 $(2N)^w$，用多对数位足够。

## 2　逐列的平方和界

以下给出证明需要的矩阵尾界。令 $Z_i=z_i z_i^\top$ 为同分布独立半正定矩阵，共 $m$ 个，维数 $M\le N$，$\|z_i\|^2\le L$。写 $A=m\,\mathbb E Z_i$。对 $0<\varepsilon\le1$，除概率 $O(N^{-D})$ 外，
$$
              \sum Z_i\preceq(1+\varepsilon)A+
                        O_D(L\log N/\varepsilon^2)I .               \tag{3}
$$
这里 $X\preceq Y$ 指 $Y-X$ 半正定。为完整起见给出直接推导。取 $\lambda=C_D L\log N/\varepsilon^2$，以 $(A+\lambda I)^{-1/2}$ 作两侧变换，得到 $Y_i$，满足 $\mathbb E Y_i\preceq I/m$ 和 $\|Y_i\|\le L/\lambda$。零矩阵情形直接成立。

对实对称 $S$ 和半正定 $Z$，令 $f(t)=\operatorname{tr}\exp(S+tZ)$。在 $S+tZ$ 的正交特征基中记特征值为 $\alpha_i$，$Z$ 的坐标为 $z_{ij}$。由指数级数逐项求导，
$$
 f'(t)=\operatorname{tr}(Z\exp(S+tZ)),\qquad
 f''(t)=\sum_{i,j} z_{ij}^2\int_0^1 e^{s\alpha_i+(1-s)\alpha_j}\,ds
             \le\operatorname{tr}(Z^2\exp(S+tZ))\le\|Z\| f'(t).
$$
积分式可先对各幂的所有插入位置求和，利用 $\int_0^1 s^i(1-s)^j ds=i!j!/(i+j+1)!$。第一步不等式用凸性。故 $\|Z\|\le r$ 时 $f(1)\le f(0)+(e^r-1)f'(0)/r$。取 $\theta=\varepsilon\lambda/(4L)$，$Z=\theta Y_i$，$r=\varepsilon/4$。给定此前部分和乘 $\theta$ 为 $S$，条件期望使迹至多乘 $1+\theta(1+\varepsilon/4)/m$。迭代后
$$
 \Pr\{\lambda_{\max}(\textstyle\sum_iY_i)>1+\varepsilon\}
             \le M\exp(-3\theta\varepsilon/4).
$$
放大常数再反变换即得 (3)。同分布在这里保证每一步可用同一个 $I/m$。

## 3　受筛选前缀

位置 $r$ 从零数到 $J$，套用[半程前缀](curve_frontier.md)第 2 节。$t_r$ 为 $w2^i\mid r,\ i\le j$ 时最大的 $c_i$，空集用零。$n_r=N/2^{t_r}$，$T_0=1,\ T_r=2^{1-t_r}T_{r-1}$。走到正位置 $r$ 时必须在与 $C$ 相符的 $n_r$ 个标签中。定义 $M\times n_r$ 矩阵 $P_r$ 为从类中各点到这些标签的路径数，$P_0=I,\ P_J=H$。记
$$
         p_r=P_r\mathbf1/T_r,\quad G_r=P_rP_r^\top/T_r .
$$
有 $p_w=u$，$T_J=B$。对 $r<J$，
$$
           \log_2 T_r=w\operatorname{popcount}(\lfloor r/w\rfloor)
                              +(r\bmod w).
$$
由[单点高阶矩](curve_frontier.md)和[反走计数](curve_edge_load.md)第 2–3 节，同时有
$$
       \|p_r\|_\infty\le P,\quad
       \max_{x,y}P_r(x,y)\le P,\quad
       \max_y\sum_x P_r(x,y)\le P\max(1,T_r2^{t_r-d})\quad(1\le r\le J).
$$
反走时最后一个点须在 $C$ 中，故非空后缀指数至多 $\log_2 T_{r-1}+1-d$。相邻两处 $t_{r-1}+t_r\le d$ 对 $r>1$ 成立。由于所有 $T_r\ge1$，以上特别给出
$$
                  \max_y\|P_{r-1}(:,y)\|_2^2\le P T_r
                              \quad(1\le r\le J).                 \tag{4}
$$
第一个位置用 $P_0=I$。

现在只固定到 $r-1$ 的历史。在新层暂将每个有序点对的边数独立取均值 $2/N$ 的 Poisson 变量。条件于全层总数恰为 $2N$ 就回到原计数分布，该条件的概率为 $\Omega(N^{-1/2})$，由阶乘公式即得。将上一矩阵右乘新层限制到两侧合格标签的邻接矩阵，得到的各列独立同分布。令 $\alpha=2n_r/N$，在 Poisson 模型下
$$
        \mathbb E[G_r\mid P_{r-1}]
                =G_{r-1}+(T_r/n_r)\,p_{r-1}p_{r-1}^\top .        \tag{5}
$$
确实，方差项的系数为 $\alpha/T_r=1/T_{r-1}$，均值外积项的系数为 $n_r(2/N)^2 T_{r-1}^2/T_r=T_r/n_r$。

单列所用边数均值至多二。将超过 $a^2$ 条的列置零，仍独立同分布，其外积期望只会按半正定序减小。由 (4)，截断后的列除以 $\sqrt{T_r}$ 后平方范数为多对数。用 (3) 取 $\varepsilon=1/k$，加上截断发生的超多项式小概率，再除以条件概率，得到原图上
$$
      G_r\preceq(1+1/k)\left(G_{r-1}+
                    (T_r/n_r)p_{r-1}p_{r-1}^\top\right)+P I.     \tag{6}
$$
这里只在历史满足 (4) 时用条件界。把各处失败指数预先取充分大，另计 (4) 越界，随后对所有区间、类和位置并合。

## 4　只保留两端的短路径数

对每个给定起点，$p_r$ 的相应坐标在原始定长样本下为鞅。新一层每个独立贡献非负，至多为 $P/T_r$，总条件均值至多 $P$。因此除所需小概率外
$$
                     \|p_r-p_{r-1}\|_\infty\le P/\sqrt{T_r}.      \tag{7}
$$
此处和下文使用的标量界是，独立的 $[0,L]$ 值之和若均值为 $\mu$，以 $1-O(N^{-D})$ 的概率偏差至多 $O_D(\sqrt{\mu L\log N}+L\log N)$。直接对上下尾用指数矩，$|\theta|L\le1$ 时中心化指数矩至多 $\exp(\theta^2 L\mu)$，取 $|\theta|=\min(1/L,\sqrt{(D+1)\log N/(L\mu)})$ 即可。

合计类中全部起点时，在第 $r$ 步除以 $T_r$ 后，单个编号的贡献由第 3 节的列和界至多为 $P$，总均值至多 $PM$。同理得到 $\mathbf1^\top u=M\pm P\sqrt M$。对反方向用同一证明得到 $\mathbf1^\top v=M\pm P\sqrt M$。因为 $T_r\ge B$ 对 $w\le r\le J$ 成立，由 (7) 和反向版本有
$$
                \|p_J-u\|_\infty,\quad
                \|\mathbf1^\top H/B-v^\top\|_\infty
                                \le P/\sqrt B .                  \tag{8}
$$

令 $\Pi$ 是到 $u$ 的正交补的投影。在 (6) 迭代完成后才作投影，不要求它在较早层已经确定。因为 $(1+1/k)^J\le\mathrm e$，
$$
          \|\Pi G_J\Pi\|\le P+\mathrm e\sum_{r=1}^J
                                (T_r/n_r)\|\Pi p_{r-1}\|^2.
$$
分别估算右边。

* 若 $j=0$，则 $M=N,\ T_r=2^r$。由 (7) 从 $r$ 累加到 $w$，$\|p_{r-1}-u\|_\infty\le P/\sqrt{T_r}$。每项至多为 $P$。
* 若 $j\ge1$，当 $r<J$ 时 $\lfloor(r-1)/w\rfloor\le 2^j-2$，所以 $2T_{r-1}\le 2^{jw}\le 2^d$。于是 $T_r/n_r=2T_{r-1}/N\le1/M$，每项至多为 $P$。最后一项系数为 $B/M$，由 (7) 得 $\|p_{J-1}-u\|_\infty\le P/\sqrt B$，此项也至多为 $P$。

故 $\|\Pi H\|\le P\sqrt B$。写 $Q=I-u\mathbf1^\top/(\mathbf1^\top u)$，则 $Q=Q\Pi$ 且 $\|Q\|\le P$。所以
$$
       H=QH+u\frac{\mathbf1^\top H}{\mathbf1^\top u}.
$$
用 (8) 代入，第一项及替代列和引起的谱误差各至多 $P\sqrt B$。把分母换为 $M$ 的误差至多 $PB/\sqrt M\le P\sqrt B$。这就证明了 (1)，平方并用向量最大坐标上界得到 (2)。

## 5　平方根误差和连续区间

由于路径数为非负整数，(8) 给出
$$
       \|H\|_F^2\ge \mathbf1^\top H\mathbf1\ge(1-o(1))MB .
$$
第一奇异值平方至多 $P B^2=o(MB)$，这里 $M/B$ 比多对数大。由 (1) 其余每个奇异值平方至多 $P B$。若某个秩 $r\le M/(8P)$ 的矩阵把谱误差降到 $\sqrt B/3$ 以下，则第 $r+1$ 个及后面各奇异值平方都小于 $B/9$，由奇异值的极小极大刻画即得。三部分合计与 Frobenius 下界矛盾。

最后给出分批计算要用的跨区间估计。令 $L$ 是 $w$ 的奇数倍，$w\le L\le k-w$。从整圈位置零开始正向或反向走 $L$ 层，仍在每处检查与起点规定低位相同。设全体 $N$ 点到 $N$ 点的前缀矩阵为 $A_L$，令 $T(L)$ 为行和均值。则同时有
$$
 \max_x(A_L\mathbf1)_x\le P T(L),\qquad
 \frac{\|x^\top A_L\|^2}{T(L)^2}\le
          P\left(\frac{\|x\|^2}{W}+\frac{\|x\|_1^2}{N}\right)
                      \quad(x\ge0).                              \tag{9}
$$

**行和。** 对整个 $0\le r\le k-w$，前缀指数为
$$
 D_r=w\operatorname{popcount}(\lfloor r/w\rfloor)+(r\bmod w)
                    -e\mathbf1_{r\ge k/2}.
$$
只经过一次 $k/2$ 倍数筛选。$0\le D_r\le b-w$，后半段中 $r<k-w$ 时商至多 $2^h-2$，末位置直接算。任一连续段指数和也至多 $b-w\le hw$。用[偏移展开](curve_edge_load.md)式 (2) 得到行和界，$T(L)=2^{D_L}$。下文会用到同一证明对偶数段前缀的行和界。

**平方和。** 将 $L/w$ 二进分解，从长到短分成至多 $h$ 个对齐区间，最后一个长度 $w$。这些区间的路径矩阵之积就是前缀矩阵。每块起点已继承该块所需低位，内部偏移处的位数要求与从零起步的同长度块一致，终点的位数要求恰为该块级别。各块的 $B$ 之积等于 $T(L)$。把每块除以自己的 $B$。每个归一化因子谱范数至多 $P$，由 (1) 和块对角性得到。若只有一块，直接用 (2)。

对于最后一块之前的每个因子，设其低位类大小为 $M'$，输入向量为 $y$，输出为 $z$。此前所有因子只在更细的类内移动，所以对当前每个类 $C$，由整个此前前缀的行和界，
$\|y_C\|_1\le P\|x_C\|_1$。结合 (2)，
$$
 \|z\|^2\le (P/U)\|y\|^2+
          P\sum_C \|x_C\|_1^2/M'
             \le (P/U)\|y\|^2+P\|x\|^2.
$$
由于 $P/U\le1/2$，迭代得最后一个基础段前 $\|y\|^2\le P'\|x\|^2$。此时还有 $\|y\|_1\le P\|x\|_1$。最后的基础段只有一类，大小为 $N$，应用 (2) 即得 (9)。因此对任意多项式大小的行子集，即使看完图再选，也无须在主项中连乘多对数。

## 6　与单比特预测的关系

对所有长度 $w$ 的基础段以上的区间，只保存两个因子不需要列出宽 $W$ 的表。用整个块近似可以估计成批起点和终点之间的路径数，绝对误差至多 $P\sqrt{B|S||T|}$，其中 $S,T$ 为两个端点集。但对单一接点，矩阵的整数条目一般为零，平方根误差界无法分清零与一。

更具体地，把左右两个完整半程都换成 (1) 的两个因子，对输入再任意非线性处理，只能看到各半程两端各 $w$ 层。其余层至少一层完全没读，由[单比特的低阶限制](curve_one_bit.md)第 7 节，所得预测达不到逆多对数相关性。若还保留并读取所有基础段的因子，则信息条件不同，[分界点的置换证明](curve_bit_batches.md)第 7 节仍能排除弱预测。[分批预测](curve_bit_batches.md)用 (9) 控制任意看过公开层才挑选的起点组，允许每批计算读取全部公开边。

## 7　有限核对

[实现](checks/curve_open_spectrum.py)对每个基础段做两遍逐层传播，按组隐式应用各级近似矩阵，不生成开放表。[检查](checks/test_curve_open_spectrum.py)另行枚举真实路径，对 16、128、512 点样本合计 480 个方块核对因子、正反乘积和非零块位置。在部分不超过 64 阶的方块上直接用整数算残差矩阵 $E$ 的 $\operatorname{tr}((EE^\top)^2)/(MB^2)$，列于[复核记录](../tools/tests.txt)。在两点新层上枚举一、二、四个编号的全部端点取值，核对固定总数下的 Gram 矩，再按 Poisson 的阶乘二阶矩核对 (5)。这些小例不在渐近参数区间，未验证尾概率或多对数常数。
