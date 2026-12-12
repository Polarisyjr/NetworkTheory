# 哪些路线可以停

[路线图](README.md) · [子定理](lemmas.md) · [需要撤回的强结论](audit.md)

**已排除**表示存在明确反例或可推导的下界，且只排除本页指定的性质。**模型条件**表示先要付出指定成本，才有下界。**实验风险**表示观察到了失败，尚未封死这一类算法。没有一条是一般网络流的时间下界。以下图论推导为纸笔补证，Lean 所覆盖的部分单列链接。

## 已排除的具体保证

### A　只靠显式共同汇点路由，把支撑和负载都压到多对数

取 $B^\top Q(v)=\mu-\mathbf1_v$，$\sum_w\mu_w=1$，最大度 $\Delta$，每列支撑至多 $S$，最大边负载 $C=\max_e\sum_v|Q(v)_e|$。设 $\mu$ 支撑大小 $k$。每列边端点至多 $2S$，故 $k\le2S+1$。在 $w$ 对 $v\ne w$ 求和，$(n-1)|\mu_w|\le\Delta C$。得到 [M10](proofs/M10_Round3_Uncertainty_And_Proxy.lean#L66) 的 $(2S+1)\Delta C\ge n-1$。有界度下两参数不可能同时为多对数。**仍可做**隐式共享、延迟求值或改变表示。系数绝对负载并不直接等于机器写次数。

### B　MSF 自动给低平均伸展，或只做严格改善的单边交换

- **蛇形树。** $k\times k$ 单位网格逐行蛇行。先将蛇形路径所有边改为 $1/2$，唯一 MST 就是该路径。恢复到 1 后，若仅在能严格降总权时换边，这棵树不变。水平贡献 $k(k-1)$，每对邻行的竖边绕路为 $1,3,\ldots,2k-1$，合计 $(k-1)k^2$。除以 $2k(k-1)$ 得平均 $(k+1)/2$。[M34](proofs/M34_Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean#L181) 覆盖求和后的算术。允许等权重选或显式控制伸展时须另证。M22 给出的可行状态也不能直接推出指定 IPM 会访问它。
- **StarShift。** 按 [R29](../../29_atomic2_dynamic_tree_localmin_voronoi_and_subpoly_wall.md) 记 $W\ge3$ 为整数，$k=2W^2$。$k$ 个叶点成团，团边长 $a=3W/2$，叶点到两中心分别长 $W,1$。初树为第一星加第二中心到叶 0 的边。换入第二中心到叶 $i\ne0$ 的边时，删旧第二星边是等价重命名，删第一星的 $i$ 边使总伸展增加 [M36](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean#L69) 的 $d_1>0$，删第一星的 0 边与上一种情形由交换叶 0 和叶 $i$ 对称，增量相同。换入团边只能删其一端的第一星边。若删的是非零端且另一端为 0，增量最小为 $d_{4a}>0$。另一端非零时，删非零端多 $2W$，删 0 端时其余 $k-2$ 条到第二中心的距离都增加 $a$，增量更大。这些情况穷尽基本环。与第二星加一条第一星边相比，伸展总和之比至少 $W/2$，故相对全局最优也至少这么大。**正确描述是没有严格改善的邻居**，有 $k-1$ 个平局，且坏比值针对最优值之比，不能据此推出初树平均伸展超多对数。[小规模穷举](experiments/verify_sprint30_star_shift_local_min.py)

### C　单侧割势收费、分图独立找环、冻结过期长度

- 对任何环流 $c$ 和点势 $\psi$，$\langle B\psi,c\rangle=0$。两边割上的反向等量流可使净额为零，绝对流量仍为正。只看整个割的带符号势差无法给两条边分别收费。[M23](proofs/M23_Stage2B_2EdgeCut_Cancellation.lean)
- 偶环的边交替染成两色。两张单色图均为匹配，原图有环。只比较两张图各自的环会漏解。若只准用反对称线性偏移 $x$ 修补一个过短的双向代理，$\min\{(-1+x)/3,(-1-x)/3\}\le-1/3$。联合查询和非线性修正仍可研究。[M41](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean)
- 若整段维持 $\tilde\ell\ge1/s_0$ 且 $|\tilde\ell\,dx|\le1/4$，从 $x\le s_0$ 到 $x\ge1$ 需要至少 $4(1/s_0-1)$ 步。[M37](proofs/M37_Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean#L54) 排除在这种冻结区间内快速逃逸。重置时机和区间出现次数未被下界覆盖。

### D　删除给定树的中心边后，用少量换边维持原直径附近的硬上限

**修订的 DoubleBroom。** 两个中心各带 $q\ge2$ 条长 $L>1$ 的互不相交尾，原树含中心连边，额外边只连接左右叶端。删中心连边后，加入 $k<q$ 条跨边。[M46 的鸽巢引理](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean#L82) 保证两侧各有一条未被触碰的尾。为保持生成树连通，这两条尾必须完整保留。两中心间至少要走一条左尾、一条跨边和一条右尾，故两未触及叶间距离至少 $4L+1$。原直径 $2L+1$，新下界是原来的两倍减一。若要严格小于 $4L+1$，需 $k\ge q=(n-2)/(2L)$。这补上了 [M46.3](proofs/M46_Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean#L133) 假设的 hforce。

**电导率修正。** 按无权边割数除以较小侧度体积定义。取一个中心和该侧所有非叶尾点，删前割比为 $(q+1)/((2L-1)q+1)<1/L$，删后为 $1/(2L-1)$。因此 R38 的常数不对。[新增机证](checks/Repairs.lean) 给出严格比较。仍能保留量级，取叶间完美匹配，删后图是 $q$ 条长 $2L+1$ 的内部点不交路径。两中心异侧时割至少 $q$，较小体积至多 $q(2L+1)$。同侧时另一侧分解为内部连续段，每段至多 $2L$ 个度 2 点并贡献两条割边。删前加回中心边也保持 $\Omega(1/L)$。取 $L=\Theta(\log q)$，得到所需电导量级与 $\Omega(n/\log n)$ 单次交换限制。要让低直径重建也可行，可在叶端再加一棵交替左右的平衡树。具体取 $q=2^b-1$，把两棵有 $q$ 个点的满二叉树根相连，按二分染色映到两侧的叶子，每种颜色恰有 $q$ 点。额外度至多 3，故任意集合体积至多放大 4 倍，割数不减。保留这棵叶端树，另保留两侧各一条完整尾，其余尾各去掉紧邻中心的边，得到直径至多 $2L+2b-1$ 的生成树。取 $L=2b$ 即严格小于 $4L+1$。**不排除**常数倍放宽直径、换初始树或摊还重建。

### E　对称需求估计、显式精确距离和最短路阻断

- 单向边上正向单位需求可行，反向不可行。任意偶函数 $N(d)=N(-d)$ 都无法给双向有限乘性近似。若要求两向都可行，加容量 $\epsilon$ 的反向边即可产生 $1/\epsilon$ 的差异。[M40](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean) 只限制这种对称接口。
- **ShortcutDAG。** 单位路径 $0,\dots,L$ 加捷径 $0\to j$，$2\le j\le L$，按 $L$ 到 2 删除。删除 $0\to j$ 后，后缀 $j,\dots,L$ 的距离各增 1。精确标签显式逐点写需 $L(L-1)/2$ 次。没有 $1/\epsilon$ 因子，也不排除区间共享表示。[实验](experiments/verify_sprint47_route1_mwu_decremental_sssp_and_push_relabel.py#L191)
- **DinicTower。** $k$ 条内部点不交、长度 $1,\dots,k$ 的单位容量并联路。每轮只有一条最短路，故标准最短路阻断需 $k=\Theta(\sqrt m)$ 轮。每轮完整 BFS 即使只计剩余路径，前半轮各需 $\Omega(m)$ 扫描，故该实现总扫描 $\Omega(m^{3/2})$。允许提前停止、复用或其他长度规则时不能只引用 [M40](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean) 的 hW。[实验](experiments/verify_sprint35_weapons_ABC_stress_tests.py#L240)

## 先核实代价模型，再用下界

| 模型条件 | 可以推出什么 | 不能推出什么 |
|---|---|---|
| [M36](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean#L145)、[M45](proofs/M45_Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean#L51) 该设计确实要同时承担 $\beta^L$ 与 $n^{1/L}$ | 最大项至少 $\exp\sqrt{\ln n\ln\beta}$。若两项至多 $(\ln n)^c$，则 $\ln\beta\le c^2(\ln\ln n)^2/\ln n$。 | 上界公式里出现这两项就代表算法实际必须支付。跨层加法计费不受此限。 |
| [M36](proofs/M36_Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean)、[M40](proofs/M40_Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean) 两星间长路另有可切换捷径，固定中心偏移或距离坐标 | 取左中心为单点采样集，右星每个点的距离都随捷径改变，显式重写要线性次。 | 所有随机嵌入、隐式维护或近似方案都必须线性更新。 |
| [M47](proofs/M47_Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean) 每次暴露一批固定树，或明确要求 $\Omega(\sqrt T)$ 份各花 $\Omega(m)$ 的副本 | 可得下文修正的伸展界，或在 $T\ge m$ 时得 $\Omega(m^{3/2})$ 的副本成本。 | 所有动态树、隐私机制都须整批重建。 |
| [M41](proofs/M41_Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean) 四层 OuMv 图加回边，任意在线更新 | 有向可达等价。无向单位长时，含回边的有利环在 YES 长 4，NO 若存在则长至少 6，故间隙 $3/2$。 | 无条件时间下界。须指定猜想、预处理、更新与查询的联合预算及允许的序列。 |

**多树的安全版本。** $\Delta$ 正则图有边扩展 $|\partial S|\ge h|S|$（$|S|\le n/2$）。每棵固定生成树选重心和最大分支，分支大小在 $[(n-1)/\Delta,n/2]$，因为至多 $\Delta$ 个分支的总和是 $n-1$。把 $K$ 棵树对应的重心边从 1 加长到 $W$。每棵树的该割上至少 $[h(n-1)/\Delta-K]_+$ 条图边仍长 1，它们的树路都经过相应重边。因此每棵树平均伸展至少 $W[h(n-1)/\Delta-K]_+/m$。对常度、常扩展且 $K=o(n)$ 仍为 $\Omega(W)$。必须扣除重边，否则三角形取三棵不同路径树并分别加长三条不同边，所有边同乘 $W$，平均伸展仍为 $4/3$。这里允许攻击者看树并冻结其拓扑。

## 尚不能列为死胡同

M16 的抽样坏向量能否在合法轨迹中出现，M26–M32 的振荡、尾梯子、软阈值与过罚能否给真实迭代下界，M33 的精确优化器能否逐级贴壁，M34–M35 的二极管与假路径是否必定逐轮单翻转，都应保留为针对具体算法的检验。单个上界变正、固定规模超时、若干轮拟合斜率和特殊初值都不能替代渐近证明。
