# 同一张图上，稀疏需求有精确散度的稀疏低能量流

[全谱捷径](../paper_inverse_frame/curve_single_paths.md) · [固定图送流](curve_fixed_transport.md) · [允许散度误差的算法](../paper_terminal_operator/curve_sparse_lift.md)

**条件候选定理，待独立复核与查重。** 图可以预先建好。对事后指定的每份需求，流的支撑与需求的支撑只差多对数倍。以下给出支撑界的存在性证明，未给出按支撑付费的查询算法。流允许依需求非线性选择。

## 1　定理与两项输入

记 $d_e=\sqrt{R_{uv}}$，$E(b)=b^\top L^\dagger b$，$T(b)$ 为以 $d$ 计费的最小运输费，$P$ 为可放大的多对数。连通图上，每条辅助边长 $\ell_e$、电导 $\ell_e^{-2}$。物理流 $f_e$ 的归一化坐标为 $z_e=\ell_e f_e$，归一化散度矩阵 $F$ 的列为 $(e_u-e_v)/\ell_e$。在以下两个输入成立时，用 $(m+n)P$ 工作以高概率建一张 $nP$ 条边的固定图，$\ell_e\ge d_e$，$FF^\top\preceq P L$。同时对每个非零平衡需求 $b$，令 $k=|\operatorname{supp}b|$，存在
$$
      Fz=b,\qquad
      \|z\|_2^2\le P E(b),\qquad \|z\|_1\le P T(b),\qquad
      |\operatorname{supp}z|\le P k .                              \tag{1}
$$
零需求用零流。因所有需求能量受控也有 $FF^\top\succeq L/P$。两个输入如下。

* [捷径图](../paper_inverse_frame/curve_single_paths.md) $S$ 满足谱上界，全点对有至多 $P$ 跳、长至多 $P d$ 的固定简单路。
* [固定运输图](curve_fixed_transport.md) $X$ 满足 $L_X\preceq P L$，有 $nP$ 条边。每份 $b$ 存在物理流 $f$ 满足 $\operatorname{div} f=b$、$\sum_e f_e^2/c_e\le P E(b)$ 以及 $\sum_e |f_e|d_e\le P T(b)$。这里 $c_e$ 是 $X$ 的电导。

第二项的线性选择和算法本身不用于查询。仅作存在性推导时，可用[全部精确分层 Schur 图](../research_polylog_maxflow/curve_resistance_paths.md)第 2 节替代 $X$，不需要快速建 $X$。该图可有多项式条边，仍满足 $\sum c_e d_e^2\le nP$。快速预处理版本依赖上述两项前稿。以下给出两个可单独使用的步骤。

## 2　把运输费换成归一化流的一范数

对 $X$ 中的每条边取可计算长度 $a_e\in[d_e,Pd_e]$，例如[捷径稿](../paper_inverse_frame/curve_single_paths.md)的 $a_*$。写 $\lambda_e=c_e a_e^2$，有 $\lambda_e\le P$ 和 $\sum_e\lambda_e\le nP$，用单边谱界和白化迹即可。独立以 $\min(1,\lambda_e)$ 的概率保留各边，保留时赋长 $a_e$，得到 $Y$。可把小于一的概率向上舍到相邻二次幂。输出 $S$ 和 $Y$ 的不交编号并图。以下证明高概率同时对所有势 $\phi$ 和 $s\ge0$，
$$
 \sum_{e\in X}\lambda_e (|\Delta_e\phi|/a_e-C s)_+^2
 \ \le\ P\sum_{h\in S\cup Y} (|\Delta_h\phi|/\ell_h-s)_+^2,        \tag{2}
$$
其中 $C\le P$。取 $s=0$ 控制的是一个方向。反方向的 $L_Y\preceq P L$ 可用[原捷径稿第 4 节](../research_polylog_maxflow/curve_resistance_paths.md)的矩阵抽样上界。这里也能直接用下述计数的另一侧。边数以高概率至多 $nP$，由独立和均值界得出。

**把势差放进短路坐标。** 记 $x_h=\Delta_h\phi/\ell_h$ 于 $S$。每条 $X$ 边有固定的向量 $w_e$，支撑在其捷径路上，值为带方向的 $\ell_h/a_e$。于是 $w_e^\top x=\Delta_e\phi/a_e$，$\|w_e\|_1\le B$，取 $B\ge1$ 为统一的多对数上界。

**一次抽样同时控制所有稀疏测试。** 对整数向量 $u$，设 $I(u)=\{e:|w_e^\top u|\ge 4B\}$。对所有至多 $j$ 项、坐标绝对值至多 $16B(2+|S|+|X|)^2$ 的这类向量，同时有
$$
 \sum_{e\in I(u)}\lambda_e\le P(|Y\cap I(u)|+j),\qquad
 |Y\cap I(u)|\le P\left(\sum_{e\in I(u)}\lambda_e+j\right).          \tag{3}
$$
事实上该计数均值 $\mu$ 介于左侧质量的 $1/P$ 倍及两倍之间。对固定集合，漏到 $\mu/2$ 以下的概率至多 $\exp(-\mu/8)$，超过 $4\mu+v$ 的概率至多 $\exp(-v)$，后一式对计数取指数矩即得。按 $j\ge1$，候选数至多 $\exp(O(j\log(2+B+|S|+|X|)))$，取足隐含常数即可并合，零向量直接成立。这里 $|S|,|X|$ 按边数计。也可以把 $X$ 换成隐式多项式大小的表，但仍需实际生成所抽的边。

**同一事件覆盖连续输入。** 设 $N=2+|S|+|X|$。对 $r\ge s$ 且 $r>0$ 取
$$
        u_h=\operatorname{round}(x_h/r)\ \text{若 }|x_h|>2r,\qquad
        u_h=0\ \text{否则}.
$$
有 $\|x-r u\|_\infty\le2r$。记 $Z=\sum_h(|x_h|-s)_+^2$，则支撑数至多 $Z/r^2$。若 $r\ge\|x\|_\infty/N^2$，上述向量落在 (3) 的范围内，且
$$
 \{e:|w_e^\top x|\ge 6Br\}\subseteq I(u)
       \subseteq\{e:|w_e^\top x|\ge 2Br\}.
$$
因此对 $r\ge\max(s,\|x\|_\infty/N^2)$ 的二进档，把 (3) 乘 $r^2$ 后求和。只取 $r\le\|x\|_\infty$，从该下端点起每次翻倍。每条边在右侧的贡献按几何级数求和至多常数倍 $(|w_e^\top x|-s)_+^2$，每档支撑项至多 $Z$。左侧每条 $|w_e^\top x|\ge12B\max(s,\|x\|_\infty/N^2)$ 的边至少贡献其平方的 $1/(144B^2)$ 倍，再乘相应权重。若下端点由 $\|x\|_\infty/N^2$ 决定，未计边的总平方至多
$$
        (1+\max_e\lambda_e)N(12B\|x\|_\infty/N^2)^2\le P Z .
$$
此时 $Z\ge(1-1/N^2)^2\|x\|_\infty^2$。零向量及 $s>\|x\|_\infty$ 直接成立。故以 $C=12B$ 得到 (2)，同理在交换 $Y$ 计数和 $X$ 质量后也成立，$Z$ 总在右边。后一式在 $s=0$ 给出 $L_Y\preceq P(L_X+L_S)$。整个事件无须按查询次数并合。

**对偶。** 对 $X$ 中服务 $b$ 的流，逐边把归一化势差分到 $Cs$ 以内和超额部分，用 Cauchy 及 (2) 得
$$
 b^\top\phi\le P\left(T(b)s+
          \sqrt{E(b)}\,\|(|F^\top\phi|-s)_+\|_2\right).
$$
右边对 $s\ge0$ 取下确界，正好是集合
$\{Fz:\|z\|_1\le PT(b),\ \|z\|_2\le P\sqrt{E(b)}\}$
的支撑函数。可对一范数约束引入非负乘子，固定乘子后在二范数球上取最大，零点严格可行故强对偶。由紧凸集分离，存在满足 (1) 前三项的流。这一步允许流仍很稠密。

## 3　在已有捷径的图中稀疏化一份流

以下仅用图含上述 $S$、每条边长至少是 $d$，以及 $d$ 的三角不等式。对任一非零流先消去同向有向环，逐项绝对流量不增。把余下流分成从供点到需点的简单路径，记路径流量为 $m_p>0$。记消环后的归一化流为 $z$，$U=\|z\|_1$，则
$$
               \sum_p m_p\,\operatorname{len}(p)=U .
$$
给任意 $\delta>0$，下面产生一份同散度随机流 $\widehat z$，满足
$$
 \mathbb E\widehat z=z,\quad
 \mathbb E\|\widehat z-z\|_2^2\le P\delta U,\quad
 \mathbb E\|\widehat z\|_1\le P U,\quad
 \mathbb E|\operatorname{supp}\widehat z|\le P(k+U/\delta).        \tag{4}
$$

**把长路的内部改动变成短环流。** 每条路径按边数对半分到单边为止。对每个子段 $I$，用 $s_I$ 表示其端点间在 $S$ 中的单位路，以归一化坐标记录。则 $\|s_I\|_1\le P\operatorname{len}(I)$。路径的单位流等于根的 $s_p$ 加上以下各项。

* 每个内节点加 $s_{\rm left}+s_{\rm right}-s_I$。
* 每个叶子加实际单边的归一化单位流减去 $s_I$。

除根的第一项外均为零散度。乘入 $m_p$ 后把这些零散度向量逐个记作 $v_i$。每个至多 $P$ 项，逐深度相加有 $\sum_i\|v_i\|_1\le P U$。对非零项独立以 $q_i=\min(1,\|v_i\|_1/\delta)$ 保留，保留时除以 $q_i$。期望支撑总数至多 $P U/\delta$，一范数期望至多 $P U$，误差二阶矩至多 $\sum_i(1/q_i-1)\|v_i\|^2\le P\delta U$。每次结果保持零散度。

**端点之间的流必须另作舍入。** 根的 $s_p$ 按有序供需对合并，得到至多 $k^2$ 条终端边的物理流 $a_e$，满足 $\sum_e d_e a_e\le U$。把每条终端边的物理流限制在其初值上下两个相邻的 $\delta/d_e$ 的整数倍之间，已整的边固定。每次在未到界的边中找一个长至多 $2\lceil\log_2(2k)\rceil+2$ 的无向简单环。若剩余边超过 $3k$ 条则必能找到，反复删度至多二的点后有最小度至少三的非空子图，广搜树在该深度的一半内必有碰撞。沿环按实际定向给正负号，向两边各推到第一条边到界，随机选两端之一使增量条件均值为零。每步至少固定一条边，不能再找短环时停止。每次终端散度都精确保持，流量始终非负。

记最终值为 $a'_e$。未到界者至多 $3k$ 个。其余非零者满足 $d_e a'_e\ge\delta$，所以期望非零数至多 $3k+U/\delta$。每条终端边仍用固定的 $s_e$ 送出，故期望一范数至多 $P U$。一次环改动 $\Delta$ 在捷径图上的平方误差至多
$$
              \left\|\sum_e s_e\Delta_e\right\|^2
                     \le P\sum_e d_e^2\Delta_e^2
$$
因为每次只动多对数条终端边。各步增量是鞅差，向量和每个标量的交叉项期望都为零。因此最终平方误差期望至多
$$
        P\sum_e d_e^2\operatorname{Var}(a'_e)
                  \le P\sum_e d_e^2(\delta/d_e)a_e
                  \le P\delta U .
$$
中间一步因随机变量位于 $[l,h]$、均值为 $a$ 时方差至多 $(h-a)(a-l)$，这里 $l\ge0$。与内部零散度项独立合并，得到 (4)。

## 4　取参数与边界

取 $\delta=E(b)/U$。由第 2 节，$U\le P T(b)$。在需求支撑上取精确 Schur 补，让电流直接在该图上送出。由 Cauchy 和该图的白化迹，
$$
    T(b)^2\le E(b)\sum_e c_e^{\rm Schur}d_e^2=(k-1)E(b).
$$
故 $U/\delta\le Pk$。用 Markov 同时控制 (4) 的三个非负量至各自上界的四倍，正概率得到 (1)。同一张成功的图对所有 $b$ 都有这样的流，因为舍入只用于固定图上的存在性，不要求一串随机位对所有需求同时有效。

**限制。** (1) 允许不同需求选择不同支撑，尚未给出一组终端共用的 $kP$ 条边。第 2 节的分离论证没有直接给出按支撑求流的算法。第 3 节也可能访问整张图，甚至展开许多长路。没有从 $kP$ 的输出规模推出 $kP$ 的查询时间。若原图电导发生大幅变化，上述预处理也可能失效。

## 5　核查

[小图程序](checks/curve_exact_support.py)取点对电阻均为一的 32 点完全图，以二叉树作捷径、链作起始流。所有 256 对供需路径都按边数对分，逐个核对零散度和相消。做 300 次终端短环舍入和内部环流抽样，逐次核对散度，比较均方误差和方差上界。另取 500 组向量核对 (3) 后面的两个集合包含关系和支撑收费。[记录](evidence/curve_exact_support.txt)中的计数比值只针对一次抽图和这些测试向量。没有验证所有方向的抽样事件，也未实现第 2 节的凸集分离或快速查询。
