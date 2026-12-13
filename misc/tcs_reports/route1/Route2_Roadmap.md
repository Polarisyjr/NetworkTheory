# Route 2 — 绕开 Minimum-Ratio Cycle 的最大流算法研究路线

更新日期：2026-12-11

## 0. 目标和状态

原始目标（任选其一）：

1. 给出一般有向图上 $O(m\operatorname{polylog}n)$ 时间的精确最大流算法；
2. 给出 $m^{1+o(1)}$ 时间的精确最大流算法，完全不依赖现有 maximum-flow IPM 中的 minimum-ratio cycle data structure。

本文建议推进第二条路线：**粗近似最大流 + 单调增权路径搜索 + 残差迭代**。本文的归约是数学推导，不代表核心算法已经解决，也尚未对本文新增证明进行 Lean 验证。

## 1. 整体证明链

```mermaid
flowchart TD
    A[Self-induced monotone threshold path oracle]
    B[Sparse unit-capacity DAG approximate flow]
    C[General-capacity DAG approximate max-flow and min-cut]
    D[General directed approximate max-flow and min-cut]
    E[Exact directed max-flow]
    A -->|MWU: concrete reduction below| B
    B -->|Capacity generalization: open| C
    C -->|DAG projection: audit published reduction| D
    D -->|Residual iteration + integral rounding| E
```

允许粗近似的原因是：在每轮残差图中取得至少 $1/\operatorname{polylog}(n)$ 比例的剩余最优流，就可以用 polylog 轮将其转化为精确最大流。

## 2. R2-3 的已有研究与适用边界

Haeupler, Jiang and Saranurak, **DAG Projections: Reducing Distance and Flow Problems to DAGs** (2026), [arXiv:2604.04752](https://arxiv.org/abs/2604.04752), Theorems 1.2–1.3, Lemma 4.18, Section 6。

论文证明了：

- 一般有向图可以投影到具有 $m^{1+o(1)}$ 条边的 DAG；
- 最大流近似损失是 $n^{o(1)}$；
- 利用 DAG 上的近似 max-flow/min-cut oracle，可以将一般有向图的精确最大流归约到 DAG；
- 通过 Section 6 的 oracle-based spiral reduction 避免直接依赖一般图最大流算法来构造 projection。

对于本项目，必须区分：

- **目标 2：**如果能够用独立于 min-ratio cycle data structure 的 $m^{1+o(1)}$ 时间算法实现论文要求的一般容量 DAG MFMC oracle，并审计所有辅助子程序，则可望完成第二个可接受目标；
- **目标 1：**现有 projection 的 $n^{o(1)}$ 开销不能被当作 polylog。需要另行证明更强的投影开销，或绕开投影直接求一般有向图的近似流。

仅调用论文的现成 sequential projection 算法不够：需要检查其是否间接调用被排除的原有最大流数据结构。

另一个相关基线是 Bernstein et al., [Combinatorial Maximum Flow via Weighted Push-Relabel on Shortcut Graphs](https://arxiv.org/abs/2510.17182) (2025)，及其 DAG 近似流子程序。它们展示了密集图上的近最优组合算法，但尚不能据此得到稀疏图上的目标复杂度。

## 3. 修订 M2-1.0：不能只覆盖平方根流量区域

现有靶点：

> 给定稀疏有向单位容量图，承诺存在 $F^*=\Theta(\sqrt n)$ 条长度为 $\Theta(\sqrt n)$ 的边不交路径，求价值至少 $F^*/\operatorname{polylog}(n)$ 的可行分数流，时间为 $O(m\operatorname{polylog}n)$。

这个靶点适合构造关键反例，但没有证明所有困难实例都能归约到它。

### 已有易解区域

- 小流量 $F^*\leq\operatorname{polylog}n$：直接以增广路径算法精确求解。
- 大流量 $F^*\geq m/\operatorname{polylog}n$：截断 Dinic 即可获得常数近似。

**大流量论证：**单位容量图中，经过 $L$ 个完整 Dinic blocking-flow 阶段后，若尚有增广路径，最短增广路径至少有 $L+1$ 条边。残差单位容量图中至多有 $m$ 条正容量弧（将原始弧及其对应反向弧分别标号）。根据整数最大流的边不交路径分解，残差最大流至多是 $m/(L+1)$。因此运行 $L=\lceil2m/F^*\rceil$ 轮足以获得至少 $F^*/2$ 的流。实现时可使用固定 polylog 轮数或对目标规模分级猜测，无需事先知道 $F^*$。

每个单位容量 blocking flow 阶段可以用分层图 DFS 在 $O(m+n)$ 时间内完成。

### 修订后的主目标 M2-1

对**任意**单位容量 DAG，在 $O(m\operatorname{polylog}n)$ 时间内构造满足

$$
|f|\geq F^*/\operatorname{polylog}n
$$

的可行流。另提供近似割证书。

必须覆盖所有中间流量规模，而非仅 $\Theta(\sqrt n)$。对于 $m=O(n)$ 的稀疏图，平方根流量规模只是其中一个重要测试点。

## 4. Track 2C：单调阈值路径 Oracle

### 4.1 核心问题（尚未解决）

**Monotone Threshold Path Oracle (MTPO).** 给定固定有向 DAG、固定端点 $s,t$、正边权 $\ell_e$ 及参数 $\alpha\geq 1$。边权只允许单调增长。oracle 每次需要：

- 返回一条满足 $\ell(P)\leq 1$ 的简单 $s$–$t$ 路径；或
- 正确认证 $\operatorname{dist}_{\ell}(s,t)>1/\alpha$（不可达视作距离无穷大）。

在两个条件同时成立的区间，允许任选一个输出。只要求 fixed-pair、单阈值路径报告，不要求维护所有距离或精确最短路径。

**关键特殊性：**更新序列不是任意外部对手决定，而是由 oracle 自己返回的路径产生，每次对所选路径上的边执行乘 2 更新。

目标为 $\alpha=\operatorname{polylog}(n)$，所有路径查询、边更新、认证的总时间为 $O(m\operatorname{polylog}n)$；输出路径和更新的总规模本身已经可以严密控制。

### 4.2 已证明的条件归约：MTPO → 近似最大流

**Theorem.** 给定单位容量有向图（不限于 DAG），若上述 MTPO 支持自诱导更新序列，且其全部操作的摊还时间为 $\mathcal T$，则可以在 $O(\mathcal T+m\log(\alpha m))$ 的算术操作时间内计算一个 $O(\alpha\log(\alpha m))$-近似可行最大流。另加一次静态最短路及排序 sweep，即可计算匹配该近似级别的割证书。

设 $m\ge1$、$s\ne t$，初始化：

$$
\delta=\frac{1}{2\alpha m},\qquad
\ell_e=\delta,\qquad x_e=0.
$$

伪代码：

```text
while true:
    result = MTPO.query(s, t)
    if result certifies dist(s,t) > 1/alpha:
        break
    P = result.path   # length(P) <= 1
    for each edge e in P:
        x[e] += 1
        length[e] *= 2
        MTPO.update(e, length[e])

K = ceil(log2(4 * alpha * m))
return f = x / K
```

**Lemma 1（总更新规模）。** 选中的路径长至多为 1，故其中每条边的更新前边权至多为 1，更新后边权至多为 2。边 $e$ 被使用 $k_e$ 次后，$\ell_e=\delta 2^{k_e}\leq 2$。所以

$$
k_e\leq K=\left\lceil\log_2(4\alpha m)\right\rceil,
\qquad\sum_i |P_i|=\sum_e k_e\leq mK.
$$

因此算法必须终止：每次返回路径至少消耗一次边更新，而总更新次数有有限上界。

**Lemma 2（总流量下界）。** 令 $T$ 为已发送的单位路径流数目，令 $W=\sum_e\ell_e$。每次沿路径增流，$W$ 的增量等于更新前路径权重，至多为 1。因此

$$
W\leq m\delta+T=\frac1{2\alpha}+T.
$$

终止时，每条 $s$–$t$ 路径权重均大于 $1/\alpha$。若 $F^*\geq1$，根据最大流整数性，存在 $F^*$ 条边不交的最优路径。求和得

$$
W\geq\frac{F^*}{\alpha}.
$$

联合两式：

$$
T\geq\frac{F^*}{\alpha}-\frac1{2\alpha}
\geq\frac{F^*}{2\alpha}.
$$

若 $F^*=0$，零流即为最优。

**Lemma 3（容量可行性）。** $x$ 是若干单位路径流的和，满足所有中间节点的流守恒。由 Lemma 1，$x_e\leq K$。因此 $f=x/K$ 容量可行，且

$$
\boxed{|f|\geq\frac{F^*}{2\alpha K}.}
$$

**Lemma 4（割证书）。** 终止时静态计算距离 $d(v)=\operatorname{dist}_{\ell}(s,v)$。若 $t$ 不可达，取从 $s$ 可达点集作为零容量割。否则设 $D=d(t)>1/\alpha$，对 $r\in[0,D)$ 定义 $S_r=\{v:d(v)\leq r\}$，其中不可达点距离为无穷大。

对于边 $(u,v)$，跨出 $S_r$ 的阈值区间长度不超过 $\ell_{uv}$，因为 $d(v)\leq d(u)+\ell_{uv}$。均匀选取阈值，割容量的期望至多 $W/D\leq\alpha W$。通过排序并扫描距离阈值，可确定性地找到一个容量不超过该上界的割。由于 $F^*>0$ 时 $T\ge1$，

$$
c(S_r,V\setminus S_r)\leq\alpha T+\tfrac12
\leq\tfrac32\alpha T
=\tfrac32\alpha K|f|.
$$

静态最短路及 sweep 只进行一次，在 DAG 中最短路可按拓扑序计算；排序可用 $O(n\log n)$ 时间。去除无关孤立点后 $n=O(m)$。

**结论：**这套 MWU 不要求 polylog 次路径查询；即便进行了 $\Theta(\sqrt n)$ 次查询也可以接受。返回路径数和边更新规模并非瓶颈，真正瓶颈是如何把全部搜索工作摊还掉。

注意：上述证明为算术操作模型。最终还需控制 $\alpha$、边权和流量表示的位复杂度；取多项式有界的整数或 dyadic 参数可避免指数级表示。

### 4.3 R2-1 的核心攻关

优先研究：

1. 单调距离标签的懒惰维护与自诱导更新；
2. 拓扑序批量传播，复用不同路径查询访问的前缀/后缀；
3. 以阈值认证替代维护所有点的乘性近似距离；
4. 针对 G_zigzag、G_cascading_zigzag 和 bottleneck layered DAG，证明或推翻总重扫描工作量的多对数上界；
5. 反复区分真实路径报告、仅返回数值以及仅维护 reachability 的能力，不能用后两者偷换路径 oracle。

**验收标准：**给出具体数据结构、更新/查询算法、正确性证明和总工作量证明，或给出具有完整数学证明的反例以淘汰某个候选机制。

## 5. 精确最大流的外层恢复

对于整数容量图，设近似流 oracle 返回容量可行流，价值至少 $R/\beta$，其中 $R$ 是当前残差最大流值。使用近线性 flow rounding 获取价值至少 $\lfloor R/\beta\rfloor$ 的整数流。

当 $R\geq 2\beta$ 时，每轮增广至少 $R/(2\beta)$，剩余最大流满足

$$
R_{i+1}\leq \left(1-\frac1{2\beta}\right)R_i.
$$

先进行 $O(\beta\log(mU))$ 轮（$U$ 为最大整数边容量），再运行至多 $\lceil 2\beta\rceil$ 次普通增广路径搜索，即可完成精确最大流。使用固定轮数，无需提前知道残差最优流大小。

Rounding 可复用既有分数流环消除算法，例如 [Flow Rounding, arXiv:1507.08139](https://arxiv.org/abs/1507.08139)。如果只需向下取整流量，先把流量缩放到整数值，再做保持整数净需求的 rounding。单位容量版本中，每轮残差图仍是单位容量图；一般容量图则须有支持一般整数容量的 oracle。

因此对 $U=\operatorname{poly}(n)$，如果 $\beta=\operatorname{polylog}n$ 且每轮为 $\widetilde O(m)$，精确最大流仍为 $\widetilde O(m)$。如果每轮为 $m^{1+o(1)}$ 且 $\beta=n^{o(1)}$，则整体为 $m^{1+o(1)}$。

## 6. 修订后的 Roadmap

| Stage | 主任务 | 验收 |
|---|---|---|
| R2-0 | 归约、rounding、残差收敛、DAG projection 接口与 benchmark | 外层数学归约完整，记录依赖和复杂度 |
| R2-1 | 证明单位容量 DAG 上 MTPO 的近线性总成本 | 具体 oracle，路径报告、认证和严格摊还分析 |
| R2-2 | 完成一般容量 DAG 近似 MFMC | 去除特殊规模承诺，符合 projection 的完整接口 |
| R2-3A | 复用 oracle-based DAG projection | 一般图 $m^{1+o(1)}$ 近似 MFMC；依赖审计通过 |
| R2-3B | 压缩 projection 的损失或直接求一般图近似流 | polylog 开销（更强目标，可与 R2-3A 分开） |
| R2-4 | 端到端精确最大流 | 全部归约接通、时间界、数据结构独立性和核心 Lean 定理 |

### Track 优先级

| Track | 方向 | 建议 |
|---|---|---|
| 2C | 单调增权 MWU + 阈值路径 oracle | 最高：核心主线 |
| 2A | 拓扑批处理 / 并发推进 | 高：作为 2C 的实现机制 |
| 2B | 有向割认证与势能稀疏化 | 中：可为 oracle 提供结构或改进投影 |
| 2D | 有向 $\ell_p$ / softmax 连续优化 | 备选：注意隐藏内循环与条件数开销 |

### Benchmark

延续原 Route 2 的 B1–B5：

- B1：G_zigzag；
- B2：G_cascading_zigzag；
- B3：bottleneck layered DAG；
- B4：cyclic residual graph；
- B5：稀疏混合二分图。

应分别记录查询次数、输出路径边数、实际扫描边数、重复扫描倍数、更新成本、割/流比和内存，而不是只记录运行时间。有限规模实验和 benchmark 不能替代渐近最坏情况证明。

## 7. 当前结论和下一步

- **具体已证明：**给定 MTPO 的粗近似最大流和割归约；小流量、大流量区域的算法；在合适 rounding 接口下的精确化收敛。
- **可以复用的已有结果：**DAG projection 和近线性 flow rounding；需审计调用链和适用参数。
- **尚未证明：**MTPO 近线性总搜索成本、一般容量 DAG oracle、完全不依赖 min-ratio cycle 的端到端实现，以及 projection 的 polylog 损失。
- **优先攻克：**固定 DAG、路径自诱导乘二更新、单阈值路径报告与认证的近线性摊还总成本。不要仅证明返回路径规模较小，也不要把一般动态最短路当作已解决的黑箱。

这条路线与第一条 $\ell_1$-IPM 路线的核心不同：第一条尝试改进动态 minimum-ratio cycle，而第二条允许粗近似流，以较弱的单调路径搜索接口构造独立的算法框架。

