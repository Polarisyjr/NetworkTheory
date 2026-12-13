# 不用 CS21 的 `Sparsify`：CKLPGS22 §5.2 的一个自包含替换

状态：**完整证明稿（2026-12-11）。** 依据 CKLPGS22（arXiv 2203.00671v2）§5.1–5.2 原文与 Ghaffari–Li（arXiv 1805.04764v1）定理 1 的证明。第 4 节的随机图分层路由是对 Ghaffari–Li 证明的改写：增加了"每层用一份独立副本"这一步，使独立性论证严格，代价是拥塞多出 $(\log n)^{O(\sqrt{\log n})}$ 因子，仍是 $m^{o(1)}$。引用而未在此证明的只有标准事实（Chernoff 界、Cheeger 不等式与惰性随机游走的谱界，以及第 2.2 节可选部分要用的常度数 expander 族）。未做数值核对。

**复核（2026-12-11）：** 第 2–6 节逐条核对通过，Ghaffari–Li 的缺口经对照原文确认属实，CKLPGS22 下游的参数与时间用法也已核对，见第 9 节。复核时补充了第 4.5 节：负载界可加强到 $\widetilde O(W)$，于是 $\gamma_c$ 去掉 $\log\log n$，变为 $\mathrm{poly}(1/\psi)\cdot2^{O(\sqrt{\log n})}$。

---

## 0. 结论

**定理（主结论）.** 在 CKLPGS22 的 Algorithm 2 `Sparsify` 中，把 CS21 的 `DS_ExpPath`（连同外层 while 循环和被禁顶点集 $\hat V$）换成第 5 节的静态随机化路由 `ExpanderRoute` 后，定理 5.5 的全部结论仍然成立，参数为

$$
\gamma_l = \mathrm{poly}(1/\psi)\cdot 2^{O(\sqrt{\log n})},\qquad
\gamma_c = \mathrm{poly}(1/\psi)\cdot 2^{O(\sqrt{\log n})}\ \text{（第 4.5 节；只用引理 4.4 时为 }2^{O(\sqrt{\log n}\log\log n)}\text{）},
$$

运行时间为 $\widetilde O(|E(J)|)\cdot\mathrm{poly}(1/\psi)\cdot 2^{O(\sqrt{\log n})}$，成功概率至少 $1-n^{-C}$。由于 $\psi=\Omega(1/\log^3 m)$，两者都是 $2^{O(\sqrt{\log m}\log\log m)}$，与原文 $\gamma_{\mathrm{ExpPath}}=(\log m/\phi)^{O(\sqrt{\log m})}$ 同一量级，所以 CKLPGS22 中依赖 $\gamma_c,\gamma_l$ 的后续参数选择不受影响。

需要改动的证明只有断言 5.15（拥塞）、5.17（长度）与运行时间；断言 5.16 的 Chernoff 论证原样成立（第 6.3 节解释为什么加入路由随机性后独立性不受影响）。

---

## 1. 设定：CKLPGS22 定理 5.5 及其证明实际用到的性质

### 1.1 记号（CKLPGS22 预备知识部分）

图嵌入 $\Pi_{G\to H}$ 把 $G$ 的每条边 $e=(u,v)$ 映到 $H$ 中一条 $u$–$v$ 路径，并定义：
- $\mathrm{econg}(\Pi,e^H)=|\{e\in E(G): e^H\in \Pi(e)\}|$；
- $\mathrm{vcong}(\Pi,v^H)=|\{e\in E(G): v^H\in\Pi(e)\}|$；
- $\mathrm{length}(\Pi)=\max_e|\Pi(e)|$。

（我们的路由先产生游走，再删去游走中的圈得到简单路径。删圈只会减少上述三个量。）

**定义 5.10（expander）.** $G$ 是 $\phi$-expander，若对所有 $\emptyset\ne S\subsetneq V$，$|E_G(S,V\setminus S)|\ge \phi\cdot\min\{\mathrm{vol}_G(S),\mathrm{vol}_G(V\setminus S)\}$。

**定理 5.11（`Decompose`）.** 把 $G$ 边不交地分成 $G_0,\dots,G_\ell$，$\ell=O(\log n)$，$|E(G_i)|\le 2^i n$；$G_i$ 的每个非平凡连通分量 $X$ 上 $G_i[X]$ 是 $\psi$-expander，$\psi=\Omega(1/\log^3 m)$，且每个 $x\in X$ 满足 $\deg_{G_i}(x)\ge\psi 2^i$。时间 $O(m\log^7 m)$，成功概率 $1-n^{-C}$。

**定理 5.5（`Sparsify`）.** 给定 $H'$、$J$（$V(J)\subseteq V(H')$）与嵌入 $\Pi_{J\to H'}$，随机化算法输出 $\tilde J\subseteq J$，$|E(\tilde J)|=\widetilde O(|V(J)|)$，以及嵌入 $\Pi_{J\to\tilde J}$，使得
1. $\mathrm{vcong}(\Pi_{J\to H'}\circ\Pi_{J\to\tilde J})\le\gamma_c\,(\mathrm{vcong}(\Pi_{J\to H'})+\Delta_{\max}(J))$；
2. $\mathrm{length}(\Pi_{J\to H'}\circ\Pi_{J\to\tilde J})\le\gamma_l\cdot\mathrm{length}(\Pi_{J\to H'})$；

成功概率 $1-n^{-C}$。（原文写的时间是 $\widetilde O(|E(\tilde J)|\gamma_l)$；按 Algorithm 2 的实际操作，对 $J$ 的每条边各调用一次 `GetPath`，时间应为 $\widetilde O(|E(J)|\gamma_l)$。§5.1 中 `Update` 的时间分析用的也是 $|V(J)|\cdot\Delta$ 量级，即 $|E(J)|$ 量级。）

### 1.2 Algorithm 2 与证明结构

对每个 $(i,X)$：令 $p=p_{X,i}=\min\{96C\log m/(\psi\Delta_{\min}(J_i[X])),1\}$，独立地以概率 $p$ 采样 $J_i[X]$ 的边，得 $\tilde J_{X,i}$。被采到的边嵌入到自身；没采到的边通过 `DS_ExpPath.GetPath` 嵌入 $\tilde J_{X,i}$，记录拥塞，超过阈值 $\tau$ 的边从结构中删除；外层 while 循环重复，直到全部嵌入。

证明的组成（§5.2）：
- **断言 5.13：** 对每个割 $S$，$\tfrac12|E_{\tilde J}(S,X\setminus S)|/p\le|E_{J_i}(S,X\setminus S)|\le 2|E_{\tilde J}(S,X\setminus S)|/p$（Chernoff 加 union bound）。推论 5.14：$\tilde J_{X,i}$ 是 $\psi/4$-expander。
- **断言 5.15：** $\mathrm{econg}(\Pi_{J\to\tilde J}|_{E(J_i[X])})\le\gamma_{X,i}=O(\gamma_{\mathrm{ExpPath}}\gamma_{\mathrm{del}}\log m/(\psi p_{X,i}))$。**这是 CS21 唯一的用处**：用阈值 $\tau$ 控制每轮的拥塞，再用 $\hat V$ 的体积界证明 while 循环只有 $O(\log m)$ 轮。
- **断言 5.16：** 对每个顶点 $v\in V(H')$，令 $E_v=\{e\in E(J): v\in\Pi_{J\to H'}(e)\}$，$Y_e=\gamma_{X,i}\cdot\mathbf 1[e\in\tilde J]$。由于边独立采样，$Y_e$ 相互独立，且 $\mathrm{econg}(\Pi_{J\to\tilde J},e)\le Y_e$，所以 $\mathrm{vcong}(v)\le\sum_{e\in E_v}Y_e$。再用 $Y_e\in[0,W]$、$W=\gamma_{\mathrm{var}}\gamma_{\mathrm{ExpPath}}\Delta_{\max}(J)$、$\mathbb E[Y_e]=p\gamma_{X,i}=\mu_{\mathrm{edge}}$ 做 Chernoff，得到第 1 条结论，$\gamma_c=(\gamma_{\mathrm{ExpPath}})^{O(1)}$。
- **断言 5.17：** 没采到的边，路径长度 $\le\gamma_{\mathrm{ExpPath}}$。

### 1.3 证明实际只依赖的三条性质

把 $\tilde J_{X,i}$ 中的路由抽象出来，定理 5.5 的证明只需要：

- **(R1) 长度：** 每条没采到的边 $e\in E(J_i[X])$ 被映到 $\tilde J_{X,i}$ 中一条长度 $\le\gamma_l$ 的路径；
- **(R2) 一致拥塞界：** 以高概率，$\tilde J_{X,i}$ 的**每一条**边上的拥塞同时 $\le\gamma'_{X,i}$，其中 $\gamma'_{X,i}=\Gamma/p_{X,i}$，$\Gamma$ 是只依赖 $n,\psi$ 的确定量；
- **(R3) 时间：** $\widetilde O(|E(J_i[X])|)\cdot m^{o(1)}$。

CS21 的递减（动态）特性只是实现 (R2) 的一种手段。下面给出一个静态的实现。

---

## 2. 端口拆分：把按度数比例的需求变成有界宽度的实例

固定 $(i,X)$，$p=p_{X,i}<1$（$p=1$ 时所有边都被采样，无需路由）。记 $J=J_i[X]$，$\tilde J=\tilde J_{X,i}$，$D$ 为没采到的边集合。

### 2.1 度数集中

**引理 2.1.** 以至少 $1-n^{-C}$ 的概率，对所有 $x\in X$，$\tfrac12 p\deg_J(x)\le\deg_{\tilde J}(x)\le 2p\deg_J(x)$；从而 $\tilde J$ 是 $\psi/4$-expander（定义 5.10 的体积意义）。

*证明.* $\deg_{\tilde J}(x)\sim\mathrm{Bin}(\deg_J(x),p)$（平行边分别采样），均值 $p\deg_J(x)\ge p\Delta_{\min}=96C\log m/\psi\ge 96C\log m$。乘性 Chernoff 加 union bound 得到第一部分。对 $S\subseteq X$，由断言 5.13 与 $J$ 是 $\psi$-expander：

$$
|E_{\tilde J}(S,X\setminus S)|\ \ge\ \tfrac p2|E_J(S,X\setminus S)|\ \ge\ \tfrac p2\,\psi\min\{\mathrm{vol}_J(S),\mathrm{vol}_J(X\setminus S)\}\ \ge\ \tfrac{\psi}{4}\min\{\mathrm{vol}_{\tilde J}(S),\mathrm{vol}_{\tilde J}(X\setminus S)\},
$$

最后一步用了 $\mathrm{vol}_{\tilde J}(\cdot)\le 2p\,\mathrm{vol}_J(\cdot)$。∎

### 2.2 端口与需求分配

**端口（虚拟节点）.** 把 $\tilde J$ 的每个顶点 $x$ 拆成 $\deg_{\tilde J}(x)$ 个端口 $\hat V_x$，每个端口对应 $x$ 的一个边槽。$\hat V=\bigsqcup_x\hat V_x$，$N:=|\hat V|=2|E(\tilde J)|$。端口之间**没有**边：同一顶点的不同端口在 $\tilde J$ 中是同一个位置，在它们之间"移动"不经过任何边。

**引理 2.2（需求分配）.** 在引理 2.1 的事件下，可以在 $O(|D|+N)$ 时间内把每条 $e=(u,v)\in D$ 的两个端点分别分配到 $\hat V_u$、$\hat V_v$ 中的端口，使每个端口作为端点出现的次数不超过 $W:=\lceil 2/p\rceil$。

*证明.* 顶点 $u$ 作为 $D$ 中边的端点出现 $\le\deg_J(u)\le 2\deg_{\tilde J}(u)/p$ 次，在其 $\deg_{\tilde J}(u)$ 个端口上轮流分配即可。∎

于是得到 $\hat V$ 上的一个路由实例 $\mathcal D=\{(s_e,t_e)\}_{e\in D}$：每个端口作为源至多 $W$ 次、作为汇至多 $W$ 次（称宽度 $W$）。端口间的路径映回 $\tilde J$ 时，路径经过的 $\tilde J$ 的边不变，长度不变，**拥塞没有任何损失**。

### 2.3（可选）带边的拆分图仍是 expander

如果更喜欢在一个真正的图上做路由（例如想直接套用 Ghaffari–Li 的一般图定理），可以给每个 $\hat V_x$ 加一个常度数 expander。下面的引理说明这样得到的图仍是 $\Omega(\psi)$-expander。主构造（第 3–5 节）用端口模型，不需要这一节。

**事实 A（引用）.** 存在常数 $d_Y,\alpha_0>0$：对每个 $s\ge1$，可在 $O(s)$ 时间内构造 $s$ 个顶点、最大度 $\le d_Y$ 的图 $Y_s$，使 $|\partial_{Y_s}(B)|\ge\alpha_0\min\{|B|,s-|B|\}$ 对所有 $B$ 成立（显式常度数 expander 族；小规模时用完全图）。

**引理 2.3.** 设 $\tilde J$ 是 $\phi$-expander。令 $S$ 的顶点集为 $\hat V$，边集为：每条 $\tilde J$ 边 $(x,y)$ 对应其两个端口之间的一条边，加上每个 $\hat V_x$ 内的一个 $Y_{|\hat V_x|}$；再用自环把每个点补到恰好 $\Delta:=d_Y+1$ 度。则对所有 $A\subseteq\hat V$、$|A|\le N/2$，$|\partial_S(A)|\ge\tfrac{\alpha_0\phi}{2}|A|$，即 $S$ 的导电率 $\Phi_S\ge\alpha_0\phi/(2\Delta)$。

*证明.* 令 $a_x=|A\cap\hat V_x|$，$b_x=\deg_{\tilde J}(x)-a_x$，$m_x=\min\{a_x,b_x\}$，$B=\{x:a_x>b_x\}$。$\partial_S(A)$ 分为两部分：
- $I$：$Y$ 内部的割边，$I\ge\alpha_0\sum_x m_x$；
- $O$：端口间（对应原边）的割边。

**(i)** $|\partial_{\tilde J}(B)|\le O+\sum_x m_x$。原边 $(x,y)$ 满足 $x\in B$、$y\notin B$ 时，它的两个端口要么一个在 $A$ 一个不在（计入 $O$），要么都在 $A$（这时 $y$ 的那个端口属于 $y$ 处的少数一侧），要么都不在 $A$（这时 $x$ 的那个端口属于 $x$ 处的少数一侧）。每个端口只对应一条原边，所以每个少数端口至多被计一次。

**(ii)** $|A|\le\mathrm{vol}(B)+\sum_x m_x$，且 $|\hat V\setminus A|\le\mathrm{vol}(X\setminus B)+\sum_x m_x$。

若 $\mathrm{vol}(B)\le\mathrm{vol}(X)/2$：

$$
\phi|A|\le\phi\,\mathrm{vol}(B)+\phi\textstyle\sum m_x\le|\partial B|+\sum m_x\le O+2\sum m_x\le O+\tfrac{2}{\alpha_0}I\le\tfrac{2}{\alpha_0}|\partial_S A|.
$$

否则 $\mathrm{vol}(X\setminus B)<\mathrm{vol}(X)/2$，而 $|A|\le N/2\le|\hat V\setminus A|\le\mathrm{vol}(X\setminus B)+\sum m_x$，同理可得。∎

---

## 3. 随机游走嵌入：在 $\tilde J$ 上实现一个均匀随机 $d$-出度图

**随机图模型 $\mathcal G(U,d)$（同 Ghaffari–Li §1.1）.** 有限集 $U$ 上，每个 $v\in U$ 独立地、有放回地均匀选 $d$ 个点作为出邻居（形成 $v$ 的出列表）。列表中的每一项称为一条**项边**（多重图，允许自环）。

**事实 B（引用：Cheeger 不等式与惰性游走）.** 设 $G$ 是 $\phi$-expander，$P$ 为惰性随机游走（以 1/2 概率停留，否则沿均匀随机的一条关联边走），平稳分布 $\pi(x)=\deg(x)/\mathrm{vol}(G)$。则 $P$ 的非平凡特征值都在 $[0,1-\phi^2/4]$ 中，且 $|P^t(a,b)-\pi(b)|\le\sqrt{\pi(b)/\pi(a)}\,(1-\phi^2/4)^t$。

**引理 3.1（游走嵌入）.** 设 $\tilde J$ 是 $\phi$-expander，$\hat V$ 为其端口集，$N=|\hat V|$。令

$$
T:=\left\lceil\frac{4(c+3)\ln N}{\phi^2}\right\rceil.
$$

从每个端口 $(x,r)\in\hat V$ 出发，独立地跑 $d$ 条长度为 $T$ 的惰性游走（从顶点 $x$ 出发）；游走在顶点 $y$ 结束时，再均匀选 $y$ 的一个端口作为终点。把终点作为 $(x,r)$ 出列表中的一项，项边的嵌入路径就是这条游走。则：
1. **（分布）** 存在一个耦合，使得以至少 $1-dN^{-c-1/2}$ 的概率，得到的出列表**恰好**服从 $\mathcal G(\hat V,d)$；
2. **（长度）** 每条项边的嵌入游走长度 $\le T$；
3. **（拥塞）** 以至少 $1-N^{-c}$ 的概率，$\tilde J$ 的每条边被所有游走经过的总次数 $\le c_W:=T\cdot\max\{6d,(c+3)\log_2 N\}$；
4. **（时间）** $O(dNT)$。

*证明.*
1. 从端口 $(x,\cdot)$ 出发，终点为端口 $(y,r')$ 的概率是 $P^T(x,y)/\deg(y)$，理想值是 $1/N=\pi(y)/\deg(y)$。由事实 B，

   $$\Big|\frac{P^T(x,y)}{\deg(y)}-\frac1N\Big|\le\frac{\sqrt{\pi(y)/\pi(x)}}{\deg(y)}(1-\phi^2/4)^T\le\sqrt N\,e^{-T\phi^2/4}\le N^{-c-5/2},$$

   所以每条游走终点与均匀分布的全变差 $\le\tfrac12 N\cdot N^{-c-5/2}\le N^{-c-3/2}$。对每条游走取最大耦合（各游走独立），终点与一个独立均匀样本不一致的概率 $\le N^{-c-3/2}$；对 $dN$ 条游走取 union bound，失败概率 $\le dN^{-c-1/2}$。
2. 显然。
3. 每个顶点 $x$ 恰好出发 $d\deg_{\tilde J}(x)$ 条游走，起点分布与 $dN\pi$ 成比例，是平稳的。所以在任一步 $i$，某条边 $e=(x,y)$ 被（任一方向）经过的期望次数为 $dN\big(\tfrac{\pi(x)}{2\deg(x)}+\tfrac{\pi(y)}{2\deg(y)}\big)=d$，$T$ 步合计期望 $dT$。每条游走对 $e$ 的经过次数在 $[0,T]$ 内，各游走独立。由 Chernoff（形式：$X=\sum X_i$，$X_i\in[0,M]$ 独立，则对 $R\ge6\,\mathbb E X/M$ 有 $\Pr[X\ge RM]\le2^{-R}$），取 $M=T$、$R=\max\{6d,(c+3)\log_2N\}$，失败概率 $\le N^{-c-3}$；对 $\le N$ 条边取 union bound。
4. 显然。∎

---

## 4. 随机图上的分层路由（Ghaffari–Li 定理 1 的改写）

### 4.1 参数

设 $N\ge N_0(c)$（$N_0$ 是只依赖 $c$ 的常数，取得足够大使 $N\ge\beta^3$ 且 $\beta^3\ge 8(c+3)\ln N$；$N<N_0$ 时直接在 $\tilde J$ 上用 BFS 最短路逐条路由，长度与拥塞都是 $O(W)$ 量级的常数倍），$\lg:=\log_2N$。取

$$
\beta:=2^{\lceil\sqrt{\lg}\rceil},\qquad K:=\max\{k\ge0:\ N/\beta^k\ge\beta^3\},\qquad
d_K:=\lceil 4(c+3)\beta^4\ln N\rceil,\qquad d_k:=4^{K-k}d_K .
$$

于是 $K\le\sqrt{\lg}$，$d_0\le 4^{\sqrt{\lg}}\cdot O(\beta^4\log N)=2^{O(\sqrt{\lg})}$。

### 4.2 划分

每个端口独立地抽一个标签序列 $(\ell_1,\dots,\ell_K)\in[\beta]^K$。**第 $k$ 层集合**是前 $k$ 个标签相同的端口组成的集合（第 0 层只有 $\hat V$ 一个集合）。

**引理 4.1.** 以至少 $1-N^{-c}$ 的概率，对所有 $k\le K$，每个第 $k$ 层集合的大小都在 $[\tfrac12,2]\cdot N/\beta^k$ 内。特别地，若 $A$ 是 $S$ 的子集合（$S$ 为第 $k-1$ 层集合，$A$ 为第 $k$ 层集合），则 $|A|/|S|\ge1/(4\beta)$；且第 $K$ 层集合大小 $\le s_{\max}:=2\beta^4$。

*证明.* 期望大小 $N/\beta^k\ge\beta^3\ge2^{3\sqrt{\lg}}$，对 $N\ge N_0$ 远大于 $(c+3)\ln N$。乘性 Chernoff 加 union bound（集合数 $\le N$ 个/层）。∎

### 4.3 一层配对：用拥塞 1、长度 2 嵌入下一层随机图

**引理 4.2（配对）.** 设 $G_k$ 在每个第 $k$ 层集合 $S$ 上服从 $\mathcal G(S,d_k)$（各集合独立），且与第 $k+1$ 层的划分标签独立。构造 $G_{k+1}$：对每个点 $u$ 及其所在 $S$ 的每个子集合 $A$，把 $u$ 出列表中落在 $A$ 的那些项随机配成有序对 $(v_1,v_2)$（个数为奇数时丢掉一项）；每个对给出一条 $G_{k+1}$ 的项边 $v_1\to v_2$，嵌入为 $G_k$ 中的路径 $v_1\!-\!u\!-\!v_2$。然后每个 $v\in A$ 在以自己为 $v_1$ 的对中均匀随机保留 $d_{k+1}=d_k/4$ 个。则以至少 $1-N^{-c-1}$ 的概率每个 $v$ 都至少有 $d_{k+1}$ 个可保留的对，并且在此事件下（以及给定所有划分标签与"出列表各项落在哪个子集合"的信息下）：
- $G_{k+1}$ 在每个第 $k+1$ 层集合 $A$ 上恰好服从 $\mathcal G(A,d_{k+1})$，各集合独立；
- 嵌入的拥塞为 1（$G_k$ 的每个项至多出现在一个对里），长度为 2。

*证明.* 给定划分与"每一项落在哪个子集合"的信息，落在 $A$ 中的项的取值是 $A$ 上的独立均匀样本（因为原项在 $S$ 上独立均匀）。配对只依赖项的位置，与取值无关，所以各有序对 $(v_1,v_2)$ 在 $A\times A$ 上独立均匀。

$u$ 在 $A$ 中的项数均值为 $d_k|A|/|S|\ge d_k/(4\beta)\ge\beta^3(c+3)\ln N$，由 Chernoff 以高概率 $\ge0.9\,d_k|A|/|S|$。所以 $A$ 中的对数 $P_A\ge\sum_{u\in S}(0.45\,d_k|A|/|S|-1)=0.45\,d_k|A|-|S|\ge0.4\,d_k|A|$，最后一步用了 $d_k\ge20|S|/|A|$（因为 $d_k\ge d_K\gg80\beta$）。以某个 $v$ 为 $v_1$ 的对数服从 $\mathrm{Bin}(P_A,1/|A|)$，均值 $\ge0.4d_k$，由 Chernoff 以高概率 $\ge0.25d_k=d_{k+1}$。

保留哪些对只依赖第一坐标，而第二坐标与第一坐标独立且在 $A$ 上均匀，所以给定所有第一坐标后，每个 $v$ 的保留列表是 $d_{k+1}$ 个独立均匀样本，不同 $v$ 之间也独立。拥塞与长度的结论显然。∎

**复合（Ghaffari–Li 引理 10 的组合部分）.** 若 $G_1$ 嵌入 $G_0$ 的拥塞为 $c_1$、长度为 $\ell_1$，$G_2$ 嵌入 $G_1$ 的拥塞为 $c_2$、长度为 $\ell_2$，则复合嵌入的拥塞 $\le c_1c_2$，长度 $\le\ell_1\ell_2$。因此 $G_k$ 经配对链嵌入 $G_0$ 的拥塞为 1，长度为 $2^k$。

### 4.4 独立副本与路由

**构造.** 建 $K+1$ 份**相互独立**的第 0 层图 $G_0^{(1)},\dots,G_0^{(K+1)}$，每份都用引理 3.1（取 $d=d_0$）以随机游走嵌入 $\tilde J$；它们共用 4.2 节的同一个划分。对第 $j$ 份副本，用引理 4.2 依次建出 $G_1^{(j)},\dots,G_{j-1}^{(j)}$。**第 $k$ 层的跳转只用第 $k$ 份副本的 $G_{k-1}^{(k)}$**；最后一步用第 $K+1$ 份副本的 $G_K^{(K+1)}$。

**路由一条消息 $(s,t)$.** 当前位置 $x:=s$。对 $k=1,\dots,K$：
- 若 $x$ 已经和 $t$ 在同一个第 $k$ 层集合中，不动；
- 否则令 $A$ 为 $t$ 所在的第 $k$ 层集合，在 $x$ 于 $G_{k-1}^{(k)}$ 的出列表中落在 $A$ 的项里均匀随机选一项（每条消息独立地选），沿该项跳到其终点。

最后，$x$ 与 $t$ 在同一个第 $K$ 层集合中，沿 $x$ 在 $G_K^{(K+1)}$ 的出列表中指向 $t$ 的一项走过去（由引理 4.3 的完全性，这样的项存在；只用 $x$ 自己的出列表，所以每一项只被它尾点上的消息使用）。消息的最终路径是所经过各项的嵌入路径的拼接：先经配对链展开到第 0 层，再经随机游走展开到 $\tilde J$。

**不变量.** 处理完第 $k$ 层后，每条消息的当前位置与其目标在同一个第 $k$ 层集合中。

**引理 4.3（跳转总能成功）.** 以至少 $1-N^{-c}$ 的概率：每个点 $x$ 在 $G_{k-1}^{(k)}$ 中在其所在第 $k-1$ 层集合的每个子集合 $A$ 里都有出邻居；并且每个第 $K$ 层集合在 $G_K^{(K+1)}$ 中是"完全的"，即任意有序对 $(x,t)$ 都有一项 $x\to t$。

*证明.* 由引理 4.2，$x$ 的出列表是其第 $k-1$ 层集合上 $d_{k-1}$ 个独立均匀样本，全都不落在 $A$ 中的概率 $\le(1-\tfrac1{4\beta})^{d_{k-1}}\le e^{-d_K/(4\beta)}\le N^{-c-3}$。完全性：第 $K$ 层集合大小 $\le s_{\max}=2\beta^4$，某个有序对缺失的概率 $\le(1-1/s_{\max})^{d_K}\le e^{-2(c+3)\ln N}$。对 $\le N^2$ 个对取 union bound。∎

**引理 4.4（负载）.** 设输入宽度为 $W$。令 $M_k(y)$ 为处理完第 $k$ 层后停在 $y$ 的消息数，$L_k:=W\cdot\big((c+10)\log_2N\big)^k$。则以至少 $1-(K+1)N^{-c}$ 的概率，对所有 $k$ 与 $y$，$M_k(y)\le L_k$。

*证明.* 对 $k$ 归纳。$M_0(y)\le W$。设第 $k-1$ 层成立，固定第 $k-1$ 层后所有消息的位置。这些位置只依赖划分、第 $1,\dots,k-1$ 份副本以及此前的跳转随机数，**与第 $k$ 份副本独立**。所以，在给定这些位置的条件下，$G_{k-1}^{(k)}$ 仍服从引理 4.2 所述的分布。

固定第 $k$ 层集合 $A$ 与 $y\in A$。停在 $y$ 的消息分两类：
- 原本就在 $y$ 且目标在 $A$ 中的，$\le M_{k-1}(y)\le L_{k-1}$；
- 跳入的：来自同一第 $k-1$ 层集合中、不在 $A$ 里的源点 $x$。$x$ 落在 $A$ 中的出邻居是 $A$ 上的独立均匀样本，所以每条从 $x$ 跳入 $A$ 的消息落到 $y$ 的概率恰为 $1/|A|$。

目标在 $A$ 中的消息总数 $\le W|A|$（每个点至多作为 $W$ 次汇），所以跳入 $y$ 的期望数 $\le W$。令 $Z_x$ 为从 $x$ 跳到 $y$ 的消息数，$Z_x\in[0,L_{k-1}]$。不同的 $x$ 用的是不同的出列表和独立的选择随机数，所以 $Z_x$ 相互独立。由第 3 节的 Chernoff 形式（$M=L_{k-1}$、$R=\max\{6W/L_{k-1},(c+3)\log_2N\}$），以至少 $1-N^{-c-3}$ 的概率跳入数 $\le\max\{6W,(c+3)\log_2N\cdot L_{k-1}\}$。合计

$$
M_k(y)\le L_{k-1}+6W+(c+3)\log_2N\cdot L_{k-1}\le(c+10)\log_2N\cdot L_{k-1}=L_k,
$$

这里用了 $W\le L_{k-1}$。对 $y$ 与 $k$ 取 union bound。∎

**注.** Ghaffari–Li 证明中负载是 $\widetilde O(1)$，原文的论证是："For each such $t_j$ with $s_j\notin A_i$, over the randomness of $G_{k-1}$, the neighbor $s'_j$ … is uniformly distributed in $A_i$. By Chernoff bound, each node in $A_i$ is chosen to relay a message $\widetilde O(1)$ times."（arXiv 1805.04764v1，定理 1 的证明）。这里有两处没有处理的依赖：

1. **跨层：** 第 $k-1$ 层的跳转用的是 $G_{k-2}$ 的项，其取值决定了消息的当前位置；而 $G_{k-1}$ 正是把这些项配对得到的。例：同一点 $x$ 上的两条消息分别沿 $x\to y_1$、$x\to y_2$ 跳走，若这两项被配成 $(y_1,y_2)$，则 $G_{k-1}$ 中有边 $y_1\to y_2$，下一层第一条消息可能恰好跳回第二条消息的位置。所以"给定当前位置，$s'_j$ 在 $A_i$ 上均匀且相互独立"并不成立。
2. **同点：** 同一点上的多条消息共用该点的出列表，它们的落点不独立，不能直接对消息逐条做 Chernoff。

这是证明中未处理的条件依赖，不是定理本身的反例：依赖很弱，定理大概率成立。本文的处理方法是：第 1 点用"每层一份独立副本"消除；第 2 点在引理 4.4 中按源点分组，令 $Z_x\in[0,L_{k-1}]$。代价是负载按 $(\log N)^k$ 增长。第 4.5 节把这个代价降回 $\widetilde O(W)$。

### 4.5 负载界的加强（复核时补充）

**引理 4.4′.** 在引理 4.1–4.3 的事件下，令 $L'_0:=W$，以及
$$
L'_k:=\big(1+10\beta^{-3}\big)L'_{k-1}+6W+(c+3)(c+5)\lg^2 .
$$
则以至少 $1-(K+1)N^{-c}$ 的概率，对所有 $k$ 与 $y$，$M_k(y)\le L'_k$。特别地，$L'_K=O\big(\sqrt{\lg}\,(W+\lg^2)\big)$。

*证明.* 与引理 4.4 一样，条件化在第 $k-1$ 层之后的全部位置上；由独立副本，第 $k$ 份副本的 $G_{k-1}^{(k)}$ 仍服从引理 4.2 的分布。对点 $x$ 与子集合 $A$，令 $n_{x,A}$ 为 $x$ 在 $G_{k-1}^{(k)}$ 中落在 $A$ 的项数。给定"每项落在哪个子集合"，这些项的取值是 $A$ 上的独立均匀样本，并且与各消息的选择硬币独立。$n_{x,A}\sim\mathrm{Bin}(d_{k-1},|A|/|S|)$，均值 $\ge d_K/(4\beta)=(c+3)\beta^3\ln N$，以高概率 $n_{x,A}\ge n_{\min}:=0.9(c+3)\beta^3\ln N$。

*第一步（选择硬币）.* $x$ 上目标在 $A$ 中的消息至多 $L'_{k-1}$ 条，各自在 $n_{x,A}$ 项中均匀独立地选一项。令 $c_{x,j}$ 为选中第 $j$ 项的消息数，则 $c_{x,j}\sim\mathrm{Bin}(\le L'_{k-1},1/n_{x,A})$。用第 3 节的 Chernoff 形式，取 $R=\max\{6L'_{k-1}/n_{\min},(c+5)\lg\}$，对所有 $(x,j)$ 取 union bound（至多 $Nd_0\le N^2$ 个），以至少 $1-N^{-c-3}$ 的概率
$$
M:=\max_{x,j}c_{x,j}\le\max\{6L'_{k-1}/n_{\min},\,(c+5)\lg\}.
$$

*第二步（项的取值）.* 给定全部选择，跳到 $y\in A$ 的消息数是 $X_y=\sum_{x,j}c_{x,j}\mathbf 1[\text{第 }(x,j)\text{ 项的取值}=y]$。各项相互独立，取值在 $[0,M]$ 内，且 $\mathbb E[X_y]=\sum c_{x,j}/|A|\le W|A|/|A|=W$。由 Chernoff（$R=\max\{6W/M,(c+3)\lg\}$），以至少 $1-N^{-c-3}$ 的概率
$$
X_y\le\max\{6W,(c+3)\lg\cdot M\}\le6W+(c+3)\lg\cdot\frac{6L'_{k-1}}{n_{\min}}+(c+3)(c+5)\lg^2 .
$$
又 $(c+3)\lg\cdot6/n_{\min}=6\lg/(0.9\beta^3\ln N)\le10\beta^{-3}$，加上原地不动的 $\le L'_{k-1}$ 条，得 $M_k(y)\le L'_k$。

*量级.* $K\le\sqrt{\lg}$，$\beta=2^{\lceil\sqrt{\lg}\rceil}$，所以 $(1+10\beta^{-3})^K\le e^{10\sqrt{\lg}/\beta^3}\le2$，展开递推即得 $L'_K\le2\big(W+K(6W+(c+3)(c+5)\lg^2)\big)$。∎

**推论.** 定理 5.1 的拥塞改为 $C_R=(K+1)\,c_W\,L'_K=W\cdot\phi^{-2}\cdot2^{O(\sqrt{\log N})}$。第 6 节相应地有 $\Gamma=\psi^{-2}\cdot2^{O(\sqrt{\log n})}$，$\gamma_c=O(\Gamma\log n)=\psi^{-2}\cdot2^{O(\sqrt{\log n})}$，与 $\gamma_l$ 同阶。在这一路由里，独立副本的代价只是拥塞上多一个 $K+1$ 因子。

---

## 5. 顺序 expander 路由定理

**定理 5.1（`ExpanderRoute`）.** 设 $\tilde J$ 是 $\phi$-expander，$\hat V$ 为其端口集，$N=|\hat V|$；$\mathcal D$ 是 $\hat V$ 上宽度为 $W$ 的路由实例。存在随机化算法，以至少 $1-N^{-c+3}$ 的概率为每个 $(s,t)\in\mathcal D$ 输出 $\tilde J$ 中一条从 $s$ 所在顶点到 $t$ 所在顶点的游走，满足：
- **长度** $\le\ \ell_R:=2^{K+1}T=\phi^{-2}\cdot2^{O(\sqrt{\log N})}$；
- **$\tilde J$ 每条边的拥塞** $\le\ C_R:=(K+1)\,c_W\,L_K=W\cdot\phi^{-2}\cdot2^{O(\sqrt{\log N}\,\log\log N)}$，其中 $c_W=T\max\{6d_0,(c+3)\log_2N\}$；
- **总时间** $O\big((K+1)Nd_0T+|\mathcal D|\,\ell_R\big)=(N+|\mathcal D|)\cdot\phi^{-2}\cdot2^{O(\sqrt{\log N})}$。

结果可以在 $O(|\mathcal D|\ell_R)$ 时间内确定性地验证（长度与拥塞都可以直接数）。验证失败就重跑，得到 Las Vegas 版本。

*证明.* 在引理 3.1（每份副本、耦合事件）、4.1、4.2（每份副本每层）、4.3、4.4 的事件同时成立时（union bound），分析如下。

- **长度.** 第 $k$ 层的跳转用 $G_{k-1}^{(k)}$ 的一项，经配对链展开为 $2^{k-1}$ 项第 0 层项边，再展开为长度 $\le 2^{k-1}T$ 的游走；最后一步长度 $\le2^KT$。合计 $\le\sum_{k=1}^{K+1}2^{k-1}T\le2^{K+1}T$。
- **拥塞.** 固定 $\tilde J$ 的一条边 $e$。只有第 $k$ 份副本的第 $k$ 层跳转会用到该副本的项边。该副本中经过 $e$ 的第 0 层游走步数 $\le c_W$（引理 3.1），每个第 0 层项至多被一个第 $k-1$ 层项使用（复合拥塞 1），每个第 $k-1$ 层项至多被其尾点上的 $\le L_{k-1}$ 条消息使用（引理 4.4）。所以第 $k$ 份副本贡献 $\le c_WL_{k-1}$，对 $k=1,\dots,K+1$ 求和 $\le(K+1)c_WL_K$。
- **时间.** 游走 $O((K+1)Nd_0T)$；配对与"按子集合分桶的出列表"每份副本 $O(Nd_0)$（各层度数几何递减）；每条消息 $K+1$ 次 $O(1)$ 的跳转；展开路径 $O(|\mathcal D|\ell_R)$。
- **量级.** $K\le\sqrt{\lg}$，$d_0=2^{O(\sqrt{\lg})}$，$T=O(\log N/\phi^2)$，$L_K=W(\log N)^{O(\sqrt{\lg})}$，代入即得。∎

---

## 6. 修改后的 `Sparsify` 及定理 5.5 的新证明

### 6.1 算法

```
Sparsify'(H', J, Π_{J→H'}):
  J_0, ..., J_ℓ ← Decompose(J)                                   // 定理 5.11，不变
  对每个 i 与 J_i 的每个非平凡连通分量 X：
     p ← min{96 C log m / (ψ Δ_min(J_i[X])), 1}
     以概率 p 独立采样 J_i[X] 的边，得 J̃_{X,i}；被采到的边嵌入到自身
     若 p < 1：
        D ← J_i[X] 中没采到的边
        按引理 2.2 把 D 的端点分配到 J̃_{X,i} 的端口，宽度 W = ⌈2/p⌉
        用 ExpanderRoute(J̃_{X,i}, D)（定理 5.1，φ = ψ/4）为每条 e ∈ D 求一条游走，删圈得路径，作为 Π_{J→J̃}(e)
  返回 J̃ = ∪ J̃_{X,i} 与 Π_{J→J̃}
```

与原 Algorithm 2 相比：没有 `DS_ExpPath`，没有拥塞阈值 $\tau$ 与删边，没有被禁顶点集 $\hat V$，没有外层 while 循环。

### 6.2 断言 5.15′（拥塞）与断言 5.17′（长度）

在引理 2.1 的事件下，$\tilde J_{X,i}$ 是 $\psi/4$-expander。由定理 5.1，以高概率：

$$
\mathrm{econg}(\Pi_{J\to\tilde J}|_{E(J_i[X])},e)\ \le\ \gamma'_{X,i}:=1+C_R\ =\ 1+\Big\lceil\frac2{p_{X,i}}\Big\rceil\cdot\Gamma,\qquad
\Gamma:=\psi^{-2}\cdot2^{O(\sqrt{\log n}\,\log\log n)}
$$

对 $\tilde J_{X,i}$ 的每条边 $e$ 同时成立；不同 $(i,X)$ 的 $\tilde J_{X,i}$ 边不交（定理 5.11），互不干扰。没采到的边的路径长度 $\le\ell_R=\psi^{-2}\cdot2^{O(\sqrt{\log n})}$，采到的边长度为 1，所以断言 5.17′ 成立，$\gamma_l:=\ell_R$。

### 6.3 断言 5.16′（顶点拥塞）：加入路由随机性后独立性论证仍然成立

令 $Y_e:=\gamma'_{X,i}\cdot\mathbf 1[e\in\tilde J]$（$e\in E(J_i[X])$）。关键点有三个：

1. $\gamma'_{X,i}$ 是确定量（只依赖 $n$、$\psi$、$p_{X,i}$），所以 $Y_e$ **只**是边 $e$ 的采样硬币的函数，不同边的 $Y_e$ 相互独立，与路由随机性无关。
2. 设 $\mathcal E_{\mathrm{route}}$ 为"所有 $(i,X)$ 的路由都满足 6.2 节的界"。在 $\mathcal E_{\mathrm{route}}$ 上，**对所有** $e$ 有 $\mathrm{econg}(\Pi_{J\to\tilde J},e)\le Y_e$：没采到的边上不承载任何路径，拥塞为 0。
3. 原文的计数不等式 $\mathrm{vcong}(\Pi_{J\to H'}\circ\Pi_{J\to\tilde J},v)\le\sum_{e\in E_v}\mathrm{econg}(\Pi_{J\to\tilde J},e)$ 是确定性的。

所以

$$
\Pr\Big[\mathrm{vcong}(v)>\textstyle\sum_{e\in E_v}Y_e\Big]\le\Pr[\neg\mathcal E_{\mathrm{route}}],
$$

而 $\sum_{e\in E_v}Y_e$ 的上尾与原文完全相同：
- $Y_e\in[0,W_Y]$，$W_Y=\max\gamma'_{X,i}\le1+(2/p_{X,i}+1)\Gamma$；$p_{X,i}<1$ 时 $1/p_{X,i}=\psi\Delta_{\min}(J_i[X])/(96C\log m)\le\Delta_{\max}(J)$，所以 $W_Y=O(\Gamma\,\Delta_{\max}(J))$；
- $\mathbb E[Y_e]=p\gamma'_{X,i}=O(\Gamma)=:\mu$。

Chernoff 给出：以 $1-2n^{-4C}$ 的概率，$\sum_{e\in E_v}Y_e\le24C\log n\cdot W_Y+2\mu\,\mathrm{vcong}(\Pi_{J\to H'})$。对 $v$ 取 union bound，得第 1 条结论，

$$
\gamma_c=O(\Gamma\log n)=\psi^{-2}\cdot2^{O(\sqrt{\log n}\,\log\log n)}.
$$

（$\mathcal E_{\mathrm{route}}$ 的概率是在给定采样结果、且引理 2.1 的事件成立的条件下，对路由随机性取的；把采样失败、路由失败、Chernoff 失败三者 union bound 即可。）

### 6.4 稀疏性、时间、成功概率

- **稀疏性：** $|E(\tilde J)|=\widetilde O(|V(J)|)$ 只依赖采样，与原文相同。路由只使用 $\tilde J$ 中的边，没有加入新边。
- **时间：** `Decompose` $O(m\log^7m)$。对每个 $(i,X)$，$N=2|E(\tilde J_{X,i})|$，$|\mathcal D|\le|E(J_i[X])|$，由定理 5.1 时间为 $|E(J_i[X])|\cdot\psi^{-2}2^{O(\sqrt{\log n})}$。合计 $\widetilde O(|E(J)|)\cdot\psi^{-2}2^{O(\sqrt{\log n})}$。
- **成功概率：** 各事件的失败概率都是 $n^{-\Omega(c)}$，事件个数是多项式级，取 $c=c(C)$ 足够大即得 $1-n^{-C}$。

### 6.5 自适应性

`Sparsify'` 的全部随机性（采样、游走、划分标签、跳转选择）都在一次调用内部新抽取。调用时输入 $(H',J,\Pi_{J\to H'})$ 已经由此前的历史确定。上述每一条保证，都是"对任意给定输入，以高概率成立"的最坏情况保证，不涉及未来更新的分布。CKLPGS22 §5.1 对定理 5.1 的成功概率分析（"每个阶段唯一的随机事件是调用 `Sparsify`，对所有阶段取 union bound"）因此原样适用。原 Algorithm 2 本来就是随机化的（第 6 行采样），所以这里没有引入新的随机性类型。

### 6.6 与 CKLPGS22 其余参数的兼容

原文取 $\gamma_l=\gamma_{\mathrm{ExpPath}}=(\log m/\phi)^{O(\sqrt{\log m})}$、$\gamma_c=(\gamma_{\mathrm{ExpPath}})^{O(1)}$，二者都是 $2^{O(\sqrt{\log m}\log\log m)}$，后文只使用这一量级（如 $\gamma_c^{O(L)}$）。本文的 $\gamma_l,\gamma_c$ 属于同一量级（$O(\cdot)$ 中的常数不同），所以凡是对 $\gamma_{\mathrm{ExpPath}}$ 成立的参数选择，在相应调整隐含常数后对本文也成立。

---

## 7. 已证、引用与未决

**完整证明（本文内）：**
- 引理 2.1（度数集中与 $\tilde J$ 的导电率）；
- 引理 2.2（端口与需求分配，宽度 $\lceil2/p\rceil$，拥塞无损）；
- 引理 2.3（可选的带边拆分图是 $\Omega(\psi)$-expander）；
- 引理 3.1（随机游走嵌入：精确分布的耦合、长度、拥塞、时间）；
- 引理 4.1–4.4（划分、配对、跳转成功、负载）；
- 定理 5.1（顺序 expander 路由的长度、拥塞、总工作量）；
- 断言 5.15′、5.16′、5.17′，时间、成功概率、自适应性论证。

**引用的标准事实：**
- 乘性 Chernoff 界，包括"$R\ge6\mu/M$ 时 $\Pr[X\ge RM]\le2^{-R}$"的形式（Mitzenmacher–Upfal 定理 4.4）；
- Cheeger 不等式与惰性可逆链的逐点收敛界（事实 B）；
- 常度数 expander 族（事实 A，只用于可选的 2.3 节）；
- CKLPGS22 的断言 5.13、定理 5.11，原样使用。

**未决或需要再核的地方：**
- 2.3 节事实 A 的具体构造没有写出（主构造不需要）；
- ~~第 4 节的负载界比 Ghaffari–Li 声称的 $\widetilde O(1)$ 差~~：已由第 4.5 节解决（$\widetilde O(W)$，严格）；
- 没有做数值核对；
- ~~没有逐行核对 CKLPGS22 §5.1 中所有用到 $\gamma_c,\gamma_l$ 的地方~~：已核对，见第 9 节。

---

## 8. 新意与价值

- **查重结果（见 03 号第 5 节）：** 没有找到明确做了这一替换的工作。但 CKLPGS22 原班作者在确定性版本（arXiv 2309.16629）第 1.3 节转述了"expander 分解 + 随机采样 + CS21 嵌入"的做法，并说随机性"由于确定性 expander 分解和路由的新进展，概念上更容易绕开"，即他们把 expander 路由当作这一步的自然工具。**这一替换很可能被专家视为常识。**
- **本文的增量：**
  1. 把替换写成了完整、可核对的证明，包括一个顺序版本的随机图分层路由，带显式的总工作量界（Ghaffari–Li 只分析通信轮数）；
  2. 指出并修补了 Ghaffari–Li 负载论证里未处理的条件依赖（跨层与同点两处；每层用独立副本、按源点分组、再分两步做 Chernoff）。修补后负载仍是 $\widetilde O(W)$，代价只是拥塞上多一个 $K+1=O(\sqrt{\log n})$ 因子（第 4.5 节）。这是证明严格性上的修补，不是对原定理的否定；
  3. 证明中删掉了断言 5.15 里关于 while 循环与 $\hat V$ 的整段论证。
- **不改变的东西：** 渐近复杂度；CKLPGS22 的其余部分（静态 expander 分解、§6 低伸展分解的动态维护、§7–8 的 rebuilding game）。
- **定位：** 一份让 CKLPGS22 §5 不依赖 CS21 的技术说明，适合作为讲义或实现参考；不构成新的 SOTA 结果。

---

## 9. 复核记录（2026-12-11）

**逐条核对通过：**
- 引理 2.1、2.2：度数集中、端口分配与宽度 $\lceil2/p\rceil$；$N<N_0$ 的退化情形也成立。
- 引理 3.1：
  - 惰性游走的谱界 $1-\phi^2/4$（Cheeger，$\phi$ 是导电率）；
  - 逐点界 $\sqrt{\pi(y)/\pi(x)}\le\sqrt N$，代入 $T$ 得 $N^{-c-5/2}$；
  - 起点分布恰为平稳分布，所以每步每条边期望被经过 $d$ 次；
  - 耦合论证：下游分析在理想图上进行，再加上耦合失败概率。
- 引理 4.1–4.3：
  - 参数链 $\beta^3\le N$、$|A|/|S|\ge1/(4\beta)$、$s_{\max}=2\beta^4$、$d_K/s_{\max}=2(c+3)\ln N$ 都成立。
  - 引理 4.2 的关键一步也成立：保留哪些对只依赖第一坐标，第二坐标与之独立，所以条件化在"足够多对"这一事件上后，分布仍然精确。
- 引理 4.4：
  - 第 $k$ 份副本只依赖前 $k-1$ 层标签与自身随机性；第 $k-1$ 层后的位置只依赖前 $k-1$ 层标签、第 $1..k-1$ 份副本和此前的跳转硬币。两者在给定标签后独立。
  - 按源点分组后，$Z_x$ 相互独立。
- 定理 5.1：长度 $2^{K+1}T$；拥塞按"项 → 配对链（拥塞 1）→ 游走"三层计数；时间 $O((K+1)Nd_0T+|\mathcal D|\ell_R)$。
- 第 6 节：
  - $Y_e$ 只依赖边 $e$ 的采样硬币。
  - 在路由成功事件上，对所有 $e$ 有 $\mathrm{econg}\le Y_e$。
  - $\mathrm{vcong}\le\sum_{e\in E_v}\mathrm{econg}$ 是确定性的。
  - $W_Y=O(\Gamma\Delta_{\max}(J))$，$\mathbb E[Y_e]=O(\Gamma)$。

**对照 Ghaffari–Li 原文（`/tmp/tcs_review/gl18/gl.txt`，定理 1 的证明）：** 缺口属实，具体见第 4.4 节末的注：跨层与同点两处依赖都未处理。它是证明的严格性缺口，不是定理的反例。

**对照 CKLPGS22 下游用法（`/tmp/tcs_review/paper/clean.txt`）：**
- 定理 5.1 只要求 $\gamma_l,\gamma_c=\exp(O(\sqrt{\log m}\log\log m))$；之后只以 $\gamma^{O(L)}$、$(\gamma_c\gamma_l)^{O(L)}$ 的形式出现。§6 统一取 $\exp(O(\log^{3/4}m\log\log m))$。
- `Update` 的时间分析把 `Sparsify` 的时间用作 $\widetilde O(|V(J)|\cdot\gamma_c^{O(L)}\Delta_{\max}(G))$，即 $\widetilde O(|E(J)|)$ 量级（$J$ 的最大度 $\le\gamma_c^{O(L)}\Delta_{\max}(G)$），与本文 $\widetilde O(|E(J)|)\cdot m^{o(1)}$ 一致。
- CS21 在全文中只出现在 Algorithm 2 与定理 5.12（以及引言 §1–2 的概述）中，没有其他用处。

**仍然未做：** 数值核对；事实 A 的具体构造（只用于可选的 2.3 节）；查重——这次复核只确认了证明，没有确认新意，第 8 节的判断不变。