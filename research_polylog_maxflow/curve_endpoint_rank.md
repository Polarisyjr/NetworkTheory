# 看完全图后给首尾端点配短向量的限制

[全图标量恢复](curve_hessian.md) · [局部探针](curve_probes.md) · [小例核对](checks/test_curve_endpoint_rank.py)

**受限下界草稿，待独立复核。** 在每层每点两条独立出边、$k=2\lfloor(\log_2 n)/2\rfloor$、$P=2^k$ 的模型下，令 $M=A_0(\mathbf1)\cdots A_{k-1}(\mathbf1)$ 为路径条数矩阵。允许看完所有边再选任意实矩阵 $U$，给从 $i$ 到 $j$ 的每条完整路径同一个系数 $U_{ij}$。即使计算 $U$ 免费，若要满足[信号规格 (1)](curve_hessian.md)，以 $1-o(1)$ 的概率，下述限制同时适用于所有 $U$，其中 $a=\lceil\log_2(n+2)\rceil$，$K=\mathrm{poly}(a)$ 预先给定。

* 若所有 $|U_{ij}|\le 2^B$，$B=\mathrm{poly}(a)$，则 $\operatorname{rank}U\ge n^{1/4}/\mathrm{poly}(a)$。
* 即使没有任何数值范围限制，也有 $\operatorname{rank}U\ge n^{1/6}/\mathrm{poly}(a)$。

每条路径单项式由逐层编号唯一决定，所以要求正是
$$
   \sum_{ij}M_{ij} U_{ij}^2\le KP,\qquad
   \sum_i M_{ii}|U_{ii}|\ge P/K .                               \tag{1}
$$
$M_{ij}=0$ 时该项免费，不能直接把第一式换成无权平方和。秩 $r$ 对应 $U_{ij}=x_i^\top y_j$，给每个首尾端点分配 $r$ 个实数即可用 $r$ 遍传播实现。结论排除了用多对数维端点向量直接取得 (1)。它不给任意电路的时间下界，也不排除改变层序、路径长度、在中间按路径选择系数或使用其他成功标准。

## 1　以实际列均值为中心

记 $J=\mathbf1\mathbf1^\top/n$，$\pi^\top=\mathbf1^\top M/(nP)$。先证
$$
        \sigma:=\|M-P\mathbf1\pi^\top\|_{\rm op}
                    \le a(nP^2)^{1/4}                            \tag{2}
$$
的概率为 $1-o(1)$。末端入度会影响 $\pi$，没有把它替换为均匀分布。

从 $X=I-J$ 开始，每步右乘独立的下一层矩阵。始终有 $X\mathbf1=0$，最后是 $(I-J)M$。令 $S=XX^\top$，$F=\operatorname{tr} S$，$G=\operatorname{tr}(S^2)$。把 $X$ 每列复制 $p=2$ 份得 $v_i$，各自独立投到均匀桶 $h_i$，每桶向量和就是下一步的相应列。因此
$$
 S'=pS+\sum_{i<j} [h_i=h_j] (v_i v_j^\top+v_j v_i^\top),
 \qquad \mathbb E[S'\mid X]=p(1-1/n)S .
$$
不同无序对的碰撞指示两两独立，包括共一个编号时。令 $H_{ij}=v_iv_j^\top+v_jv_i^\top$，有
$\|H_{ij}\|_F^2,(\operatorname{tr} H_{ij})^2\le4\|v_i\|^2\|v_j\|^2$。按方差相加得到
$$
 \mathbb E[G'\mid X]\le p^2 G+2p^2 F^2/n,\qquad
 \mathbb E[(F')^2\mid X]\le p^2(1+2/n) F^2.
$$
初始 $F=G=n-1$，故第 $s\le k$ 步 $\mathbb E F_s^2=O(n^2p^{2s})$。代回第一式，$\mathbb E G_k=O((1+k)nP^2)$。由 $\sigma^4\le G_k$ 和 Markov 界得到 (2)。

## 2　固定一批必须识别的对角位置

由[闭迹二阶矩](curve_hessian.md)，除去概率 $o(1)$，有
$$
    Z=\sum_i M_{ii}\le2P,\qquad
    \sum_i M_{ii}^2\le 2\sum_{e\text{ 在零层}} L_e^2\le2a^6P .
$$
因为每个 $M_{ii}$ 是该点两条零层出边所经的闭迹数之和。令 $\gamma=1/(64a^2 K^3)$。整个矩阵的分布对行置换不变，$\pi$ 不随行置换变化。先取矩阵再随机排列行，
$$
      \mathbb E\sum_{i:\pi_i<\gamma/n}M_{ii}
         =P\,\mathbb E\sum_{i:\pi_i<\gamma/n}\pi_i\le P\gamma .
$$
以 $1-o(1)$ 的概率这批位置的对角质量至多 $P/(8K^3)$。后面只用这几个统一的图事件。

取 $\tau=1/(4K)$。由 (1)，小于 $\tau$ 的对角绝对值贡献至多 $P/(2K)$，其余位置由 Cauchy 不等式至少有 $P/(4K^3)$ 的对角质量。故集合
$$
        I=\{i:\pi_i\ge\gamma/n,\ |U_{ii}|\ge\tau\}
$$
满足 $\sum_{i\in I} M_{ii}\ge P/(8K^3)$，再用上面的平方和界得到 $t=|I|\ge P/(128 a^6 K^6)$。以下记 $\rho=P\gamma/n$。

## 3　公共的谱误差界

取任意列集 $D\subseteq I$，赋予每列向量 $v_j$，满足 $\sum_{j\in D}\|v_j\|^2\le r$，$\max_{j\in D}\|v_j\|^2\le\alpha$。定义
$$
    E_i=\sum_{j\in D}(M_{ij}-P\pi_j)v_jv_j^\top .
$$
对外积的每个坐标使用 (2) 再求和，
$$
      \sum_i\|E_i\|_F^2\le\sigma^2\sum_{j\in D}\|v_j\|^4
                                      \le \sigma^2 r\alpha .
$$
故 $\|E_i\|_{\rm op}>\rho/4$ 的坏行数不超过 $16\sigma^2 r\alpha/\rho^2$。每个好行及每个向量 $w$ 满足
$$
 \sum_{j\in D}M_{ij}(w^\top v_j)^2
   \ge \rho\left(\sum_{j\in D}(w^\top v_j)^2-\|w\|^2/4\right).     \tag{3}
$$
这一步逐矩阵成立，所以列集、向量、秩分解均可依赖全图。

## 4　有数值范围时的修剪

令 $r=\operatorname{rank}U>0$。取绝对行列式最大的 $r$ 阶子式，选中行是行空间的基。用它们线性表示每行，系数依次构成 $x_i$。由替换一行的行列式比值，每个系数绝对值至多一。把选中行的第 $j$ 列记为 $y_j$，则 $U_{ij}=x_i^\top y_j$，$\|x_i\|^2\le r$，$\|y_j\|^2\le r2^{2B}$。

取 $\lambda=\tau^2/(4r)$，
$$
       \alpha=\frac{4r}{t}\ln(1+nr2^{2B}/\lambda).
$$
若 $\alpha\ge1$ 已有 $r\ge n/\mathrm{poly}(a)$。否则从 $D=I$ 开始，令 $T=\lambda I_r+\sum_{j\in D}y_jy_j^\top$。每发现 $y_j^\top T^{-1}y_j>\alpha$ 就删该列并更新 $T$。行列式乘上 $1-y_j^\top T^{-1}y_j<e^{-\alpha}$，而初末行列式比至多 $(1+nr2^{2B}/\lambda)^r$，故最多删 $t/4$ 列。

在剩余列取 $v_j=T^{-1/2}y_j$，满足第 3 节两条件，因为 $\sum v_jv_j^\top=I_r-\lambda T^{-1}$。坏行数至多
$$
    16\sigma^2 r\alpha/\rho^2=O(n^{1/2} r^2\,\mathrm{poly}(a)).
$$
若达到 $t/4$，即得第一条下界。否则 $D$ 中至少 $t/2$ 个好行。每个这样的 $i$ 取 $w=T^{1/2}x_i$，有 $|w^\top v_i|=|U_{ii}|\ge\tau$，所以 $\|w\|^2\ge\tau^2/\alpha$。由 (3)，
$$
     \sum_{j\in D} M_{ij}U_{ij}^2
         \ge\rho(3\|w\|^2/4-\lambda r)
         \ge\rho\tau^2/(2\alpha).
$$
求和并用 (1) 得 $KP\ge t\rho\tau^2/(4\alpha)$，这时甚至 $r\ge n/\mathrm{poly}(a)$。


## 5　去掉数值范围限制

仍取任意实秩分解 $U_{ij}=x_i^\top y_j$。只用 $I$ 中的列向量，均非零。对非空子集 $S\subseteq I$ 最大化 $|S|/\dim\operatorname{span}\{y_j:j\in S\}$，并取最小的最大化集合。记 $s=|S|$，$d$ 为其维数。于是 $s/d\ge t/r$，每个非空真子集 $A$ 的秩严格大于 $d|A|/s$。限制到该张成空间的正交坐标中，行向量也投影到这里。若 $s/d<8$，已有 $r>t/8$。

**等杠杆值的缩放。** 存在正数 $b_j$，使
$$
      T=\sum_{j\in S}b_j^2 y_jy_j^\top,\qquad
      v_j=b_j T^{-1/2}y_j,\qquad
      \|v_j\|^2=d/s,\qquad \sum_{j\in S}v_jv_j^\top=I_d .
$$
为说明存在性，令 $b_j^2=e^{u_j}$，在 $\sum u_j=0$ 上极小化 $\ln\det T$。展开行列式得 $\det T=\sum_{L}\det(Y_L)^2\exp(\sum_{j\in L}u_j)$，其中 $L$ 遍历所有列基。按 $u_1\ge\cdots\ge u_s$ 重排，贪心选取线性独立列为基，每个前缀 $[q]$ 选了恰好它的秩那么多列。这个基的指数为
$$
 \sum_{q=1}^{s-1}(u_q-u_{q+1})
     \left(\operatorname{rank}Y_{[q]}-dq/s\right)
           \ge (u_1-u_s)/s.
$$
这里减去的均值部分为零，括号内为正的 $1/s$ 的整数倍。有限个基的非零行列式平方有正下界，故在零和超平面上目标随范数趋于无穷，存在有限极小点。此处各偏导相等，偏导恰为 $b_j^2y_j^\top T^{-1}y_j$，它们之和为 $d$，即得所需缩放。

**只比较缩放有利的一侧。** 选 $b_j$ 最大的 $\lfloor s/(2d)\rfloor$ 个编号作行集 $R$，其余作列集 $D$。于是 $|R|\ge t/(4r)$。去掉的外积之和的迹至多 $1/2$，因此 $\sum_{j\in D}v_jv_j^\top\succeq I_d/2$。第 3 节可用 $\alpha=d/s\le r/t$。若 $R$ 中至少一半为坏行，则
$$
      t/(8r)\le16\sigma^2 r^2/(t\rho^2),
$$
即 $r\ge n^{1/6}/\mathrm{poly}(a)$。

否则对每个好行 $i\in R$ 取 $w=T^{1/2}x_i/b_i$。在对角处 $w^\top v_i=U_{ii}$，所以 $\|w\|^2\ge\tau^2/\alpha$。在 $j\in D$ 处 $|w^\top v_j|=(b_j/b_i)|U_{ij}|\le |U_{ij}|$。由 (3) 和保留列的矩阵下界，
$$
       KP\ge (t/(8r))\rho\tau^2/(4\alpha)
          \ge t^2\rho\tau^2/(32r^2).
$$
此时得到 $r\ge n^{1/2}/\mathrm{poly}(a)$。两种情形合起来证明第二条下界。极小点和子集都只用于证明，无需计算它们。

这也解释了只分析固定随机符号的不足。即使低秩矩阵可在零路径位置写入任意巨大的数，仍有一批实际对角位置迫使其在有路径的位置消耗过多平方和。
