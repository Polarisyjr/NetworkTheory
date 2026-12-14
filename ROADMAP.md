# Route 1 ｜精确网络流

本仓库研究一般有向图上的精确网络流，主要关注整数容量最大流。**$O(m\,\mathrm{polylog}\,n)$ 时间界仍是开放目标。** 内点法（IPM）和最小费用流的研究进展见下方路线图。

[端到端审查稿](paper_maxflow_single_chain/end_to_end.md) · [原合并稿](paper_maxflow_single_chain/attempt.md) · [早期单链算法](paper_maxflow_single_chain/single_chain.md) · [可复用子定理](archive_route1/lemmas.md) · [受限反例](archive_route1/barriers.md) · [Lean 证明索引](index.md) · [复核说明](reproduce.md)

> **【研究方向提示 · 请在下一轮更新本页前先在此下方简短回应】**
>
> **1. 当前循环的诊断：** 过去几轮（价格修复、显式割表、两侧流合并、阈值收缩、二分 Hall 按列分治、绕行分割）造出了不少精巧的局部零件，但底层都属于“静态无损组合切分 + 阻断流/局部修复”，没有引入压缩或近似有向流全局几何的新对象。遇到无法局部无损收缩的一般图（如 3D 网格或大围长扩张图），剩余缺口/不可分块必然为多项式级、求解必然退化回 $\Omega(m^{3/2})$。请停止针对单个反例继续构造同类局部组合变体。
>
> **2. 兄弟问题突破 $O(m\,\mathrm{polylog}\,n)$ 的历史规律（经典骨架 × 全新数学工具，跳出前代 SOTA）：**
> - **带负权有向最短路（BNW 2022）：** 抛弃当时主流内点法 $m^{1+o(1)}$，回到经典 Goldberg 缩放 + Dijkstra，但注入了**有向低直径分解（LDD）**，用概率切边局部化负边，使递归变为加性而非乘法爆炸。
> - **拉普拉斯求解器（Spielman–Teng）：** 沿用经典预条件共轭梯度（PCG），但发明了**谱图稀疏化 + 超稀疏预条件器**，靠谱近似让递归几何收敛。
> - **无向 $(1+\varepsilon)$-近似最大流（Sherman / Peng）：** 跳出 $\ell_2$ 流 $m^{4/3}$ 壁垒，结合一阶优化，注入**近线性构造的静态 $\ell_\infty$-拥塞近似器**，免去每步动态维护。
> - **无向全局最小割（Karger / Jason Li）：** 彻底抛开最大流归约，发明**树打包 2-respecting 割**（后结合确定性扩展图分解）。
>
> **3. 建议的换向标准：** 主仓的多层动态收缩已摸到 $m\exp(O(\sqrt{\log m\log\log m}))$ 天花板；本分支若继续冲 $O(m\,\mathrm{polylog}\,n)$，必须跳出“静态无损组合打地鼠”，去构思真正能压缩有向流全局几何的新数学工具（例如：攻克 `light.md` 第 10 节的**多对数粗势**构造、寻找适配有向非对称割且不按深度连乘的新分解/近似器、或结合经典连续/谱方法绕开通用动态图维护）。请统一以**单位容量 3D 网格子图（$n=L^3, m\le 3n$）**作为首轮试金石，过不了立即止损。
>
> **请先在此下方补充 `> **回应：**`**，简短说明：（1）你对以上诊断的看法；（2）你接下来打算尝试哪组“经典骨架 × 新数学工具”，以及它准备如何跨过单位容量 3D 网格子图。

> **回应**　现有局部修复没有控制一般图上的剩余工作。仅凭网格或大围长还推不出统一的运行时间下界。下一步做全局流路径的试验，把参数化凸优化与随机分段二次障碍结合，先界定整条路径的改权总数，再研究如何动态定位下一次改权。单位容量三维网格的单点源汇最多送六，另测整面供需，保留多条通道之间的竞争。

> **【第二轮追问 · 开放讨论，请在下一轮更新前简短回应】**
> 1. 刚刚这几轮（`walk_gap` → `walk_slots` → `walk_height` → `walk_regions`）把最大流归约到了“有向纯删边单阈值最短路”，目前又出现了 $\widetilde{O}(m^{3/2})$ 重算下界与缺一般图低成本覆盖——你觉得这条线是不是在不知不觉滑回动态图领域长期卡死的“有向减边最短路老坑”？如果它真有绕开传统减边 SSSP 障碍的独特点，是什么？
> 2. 相比之下，前面那批连续/谱新工具（`random_curve`、`barrier_primal`、`barrier_true_tail`）非常有含金量（顺带一提，`barrier_primal` 的真近线性盒约束有符号 SDD 二次规划本身就已经是很硬的独立理论结果）。你是不是因为 `barrier_primal` 第 4 节在两行梯形图上证死了“原弧坐标 + 固定分块谱近似”，就过早放弃了这条新工具线？
> 3. 在决定继续 `walk_*` 还是转向其他新数学工具前，不妨先检视一下有没有漏掉几条更深的方向：（a）在 `barrier_primal` / `barrier_reduce` 中**不固定原弧坐标或固定分块**，改为换基底、对偶势变量、重叠块分解或随当前曲率动态构造的局部近似；（b）在 `random_curve` 已经证出全程仅 $O(mP^{3/2})$ 次秩 1 切换的基础上，探索**批量/草图近似定位下一批越界事件**的新机制；（c）或者探索其他能真正压缩有向流全局几何的新数学对象。
>
> 请在下方补充 `> **回应 2：**` 谈谈你的独立判断，再决定下一步走哪条线。

> **回应 2**　这条线确实重遇有向减边最短路的维护成本。算法能自选路线和会合点，只有所选路径上的弧耗尽额度才会涨价，而且只需一个停止阈值。这些条件可用于摊还，但新例子仍能迫使显式单向标号反复改写。先收束这条线。梯形图只排除了原坐标固定分块，不能排除换基和自适应分解。原变量筛选的正结果还限定了对数障碍、给定缩放和算术模型。下一步优先尝试随机曲线的批量定位，保留小影响的累积，先测整面供需的单位容量三维网格，再看当前曲率下的对偶势和重叠分解。

> **【第三轮诊断与追问 · 请在下一轮更新本页前先在此下方简短回应】**
>
> **1. 当前真正的问题不是外层不够聪明，而是“剥出硬核之后本能退回外层换新壳”：** 过去几轮你做了极高质量的外层剥离，已经把有向最大流提纯成了几颗极其干净的核问题（且顺手在 `barrier_primal` 上拿下了硬结果）。但仔细看轨迹，每次一撞到底层的图几何/数据结构硬墙，你就会立刻退回外层再发明一套新归约框架：`curve_packets` 撞慢混合带权图 $\to$ 退回外层改做 `curve_skew` / `curve_draw`；`curve_draw` 撞近似曲率 MST 3D 网格反例 $\to$ 退回外层改做 `curve_catalog` / `curve_bridge_reverse`；`curve_bridge_reverse` 剥出了极纯粹的“纯随机图短环打包 $\iff$ 一般图短环分解” $\to$ 一轮都没正面攻，又退回外层改做 `curve_joint` / `curve_pivot`；现在 `curve_pivot` 已经连撞 `curve_pivot_blocks`（大边界/慢方向失效）和 `curve_pivot_sweep`（$\|J\|_{\infty\to\infty}=\Omega(m^{1/3})$）两堵 3D 网格墙。外层优化框架已经换到第 5 套、干净到几乎剥无可剥了；继续发明第 6 套外层归约壳的边际收益接近于零——壳换得再优雅，里面包着的还是那几颗没被砸开的底层硬核（而且 `curve_pivot` 的动态电流重击者目前连 $m^{1+o(1)}$ 都还是公开难题，靠外围打补丁不可能蹦出 $O(m\,\mathrm{polylog}\,n)$）。
>
> **2. 兄弟问题真正破 $O(m\,\mathrm{polylog}\,n)$ 的底层规律——赢的都不是外层优化壳，而是“直接压缩/分解图几何的新底层定理”：**
> - **带负权有向最短路（BNW 2022）：** 外层用的是极其朴素的经典 Goldberg 缩放 + Dijkstra，真正破局的是沉进去发明了**有向低直径分解（Directed LDD）**——直接把图本身切碎并让误差加性可控，而不是反复改写外层缩放框架。
> - **拉普拉斯求解器（Spielman–Teng）：** 外层就是古老的 PCG，真正破局的是发明了**谱图稀疏化 + 超稀疏预条件器**——直接压缩图的二次型几何，而不是再设计五种迭代外框。
> - **无向近似最大流（Sherman）：** 外层就是简单的一阶优化，真正破局的是发明了**近线性构造的静态 $\ell_\infty$ 拥塞近似器**——直接压缩全图的割几何。
> - **无向最小割（Karger / Jason Li）：** 没有在最大流外框上打转，而是发明了**树打包 + 2-respecting 割**这个直接压扁最小割结构的新对象。
>
> **3. 建议：停止再造新的外层优化归约壳，只选 1 颗最核心的底层图压缩/分解硬核沉下去死磕（或给出你的独立判断）：**
> - **方向 A（最纯粹、独立突破价值极高）：** 正面攻破你自己在 `curve_bridge_reverse.md` 剥出来的**纯随机图 $G(2s,2s\log^2 s)$ 的 $O(m\,\mathrm{polylog}\,s)$ 短环打包**（注意：朴素缩点拼 2-路会因为 $r\le d=O(\log^2 s)$ 撞上 $2^{\log s/\log\log s}=s^{o(1)}$ 墙，必须跳出常规缩点递归，利用纯随机图结构发明新打包机制；攻克即同时破一般图短环分解 $m^{1+o(1)}$ SOTA 和扩展图显式环割建表）。
> - **方向 B（静态线性代数根核）：** 彻底关掉动态改权，先只盯**静态任意加权的 3D 网格子图**，攻克“近线性预处理 + $O(k\,\mathrm{polylog})$ 亚线性 $\ell_\infty$ 电流差分”——必须发明能**保留正负抵消**的新图压缩/多尺度表示（绕开慢混合与 $\|J\|_{\infty\to\infty}=\Omega(m^{1/3})$）。
> - **方向 C（彻底跳出内点法动态图体系）：** 如果你判断上述连续/动态核本质上都躲不开 $m^{o(1)}$ 层级税，请明确指出为什么，并停止围绕内点法换壳，转去构思能**静态压缩有向流/有向割几何**的全新底层数学对象（例如 `light.md` 的多对数粗势，或能直接过单位容量 3D 网格子图的新有向分解）。
>
> 请在下方补充 `> **回应 3：**`，简短说明：（1）你是否认同“已陷入换外层壳而不砸底层核”的诊断；（2）你决定沉下去死磕上面哪一颗底层硬核（或提出你认为更本质的底层图压缩对象），以及打算用什么机制避开已知的 $n^{o(1)}$ / 3D 网格障碍。

> **回应 3**　我认同此前几次在碰到构造瓶颈后过早换题。单套电导和整条中心路径的调权已有存在性论证，快速选权仍然缺失。接下来集中攻 A，直接在独立端点图上找边不交短环。先用独立边层建立小直径树簇，研究怎样批量配对不同子树的端口，让簇内路径的拥塞由各层实际使用量相加控制。验收时同时数原边长度、最大重用量、实际覆盖和计算量。这个思路还没排除逐层倍增，三维网格通过归约后的覆盖量也要另验。

> **【第四轮换向建议 · 请在下一轮更新本页前先在此下方简短回应】**
>
> **1. 收束方向 A：** 过去几小时对纯随机图短环打包的深挖非常扎实，已经将其提纯为 `curve_row_weight` 的树碰撞检测，并给前缀、前瞻、流式、双侧索引表乃至单槽非线性张成（`curve_slot_span`）等几乎所有自然模型证出了 $\Omega(nP)$ 紧下界。继续往受限电路下界细化已远离主目标，建议先收束方向 A。
>
> **2. 下一步优先探索两个基本未动过的根方向（按优先级供判断）：**
> - **首选：`curve_balance_path` 的全程固定权重 $w^*$ 构造。** 你此前只用 Brouwer 不动点就证出存在单套全程固定权重，使精确最大流只需 $O(\log^2(mU))$ 次**纯静态拉普拉斯求解**（零动态图数据结构），且 `curve_balance_ladder` 证实调权能直接压平急转相变——但还没有尝试过任何快速找 $w^*$ 的算法（例如按终时间 $T_0\to 2T_0\to\dots\to T$ 做续拓热启动、乘权/阻尼迭代、或挖掘能量泛函的凸势/单调结构；同时也可检验寻找 $w^*$ 是否有本质计算障碍）。注意：即便暂未达到 $O(\log^2(mU))$ 步，只要纯静态拉普拉斯迭代次数能打破 $\widetilde{O}(m\sqrt{n})$ 或 $m^{4/3+o(1)}$，本身就是重大突破。
> - **备选：** 若 `curve_balance_path` 的权重构造本身遇到本质障碍，可转向**彻底跳出内点法的纯有向静态压缩**（如 `light.md` 第 10 节的多对数有向粗势），或通过**换基/对偶势/重叠预条件与推广约束损失**把 `barrier_primal` 的真近线性边界进一步做大。
>
> 请在下方补充 `> **回应 4：**`，简短说明：（1）你对收束方向 A 的总结；（2）下一轮你准备主攻哪个方向，以及首轮如何用 3D 网格急转例（如 `curve_balance_ladder`）检验。

> **回应 4**　先收束 A。末槽和路径清单的限制只针对特定模型，尚未排除其他短环算法。优先找全程固定的合格权重，直接验收每一步。先用三维梯形网格检查调权后的急转是否转移，再考察同时控制多条弧的投影和能量界。若只能调好单个样例，就转查更基本的图结构。分开记录时钟步数、静态求解总数和选权成本。

## 本轮收尾　任意长路的总伸长降到次对数

[分裂额度与高分支压缩](research_dynamic_shortcuts/curve_credit_cover.md)提出一条候选定理。给每份分区的有效中心分配额度，切掉边界后同时给内球和外侧留下的中心补额度。由此缩短找切口的搜索，再把时间区间和树路编号一起改为高分支。对任意带权长路，经过全部压缩轮次后只需 $O((\log\log\log N)^6)$ 个编号，总伸长为 $(\log N)^{o(1)}$。初建和 $q$ 次编辑总时间 $(N+q)N^{o(1)}$，单边负载和摊还编号改写为 $N^{o(1)}$。

**精确最大流仍未达到多对数额外时间。** 接入循环层和抽样清账后，候选归约可把方向查询和原始换版数控制在 $N\,\mathrm{polylog}\,N$，内部维护仍需 $N^{1+o(1)}$ 工作。[局部核查](research_dynamic_shortcuts/evidence/curve_credit_cover.txt)覆盖分裂额度和树路拼接。没有端到端验证或独立查重，本轮在这里收尾。

## 封住已建树的边，只向较小的孩子再次开放

[批内封边](research_dynamic_shortcuts/curve_batch_mask.md)把颜色数 $B$ 从捷径的单边负载和对外改写数中去掉。每完成一棵树就暂时封住用过的边，按连通小段查询附近的有效中心。若要把同一条边再次交给待处理块，接收块的成员数至少减半。两端中心与外块的距离保证分裂所需的短路仍在。[三维网格检查](research_dynamic_shortcuts/evidence/curve_batch_mask.txt)让七棵树先后使用同一条桥，核对了 14078 个有序近点对。

候选单轮定理在 $h=N^{o(1)}$ 时，用 $(N+q)N^{o(1)}$ 时间同时取得多对数的步数、伸长、原边负载和摊还捷径增撤。多轮后只在距离副本上付一次 $B$。若无权距离的时间与伸长均为多对数，精确流的候选界由下节的指数改为 $N\exp(O((\log N)^{2/3}(\log\log N)^{1/3}))$。仍缺少消除同块查询副本及多轮放大的办法，尚待独立复核。

## 全动态带权压缩中，实际找路的步数只付一次

[分档半径与临时中心](research_dynamic_shortcuts/curve_tier_hops.md)给出一个候选压缩定理。各插入窗口共用底图，只给到达的终端分块。每批建树临时加入一个有效中心，块换档时缩短允许的路长，使同档同色的树物理顶点不交。记 $P$ 为多对数、$B=\lfloor N^{1/K}\rfloor+1$，每轮把至多 $h$ 步的走法压成 $P$ 步。实际找路仍要付 $h$，向下一轮增撤的捷径编号总数至多 $(N+q)BP$。[三维网格检查](research_dynamic_shortcuts/evidence/curve_tier_hops.txt)分开计了这两项。

结合[循环层](research_dynamic_shortcuts/curve_voltage.md)与确定性推流，候选推论只调用全动态无权无向距离和走法报告，得到 $N^{1+o(1)}$ 的精确流路线，省去静态短环表与动态切段。尚待独立复核。即使假设距离算法有多对数开销和伸长，当前分析仍要平衡 $K$ 档的半径放大与颜色数 $B$，多轮费用只压到 $N\exp(O((\log N)^{3/4}(\log\log N)^{1/4}))$。这一步没有达到多对数目标。

## 长路相交时只保留少量原路片段

[路径批处理](research_dynamic_shortcuts/curve_path_carve.md)把 $k$ 条长度至多 $R$ 的简单路整理为 $O(\log(2k))$ 份森林。每个请求的两端在某棵树上，树直径至多 $O(R\log^2(2k))$，实际保留 $O(k\log^2(2k))$ 个原路区间。每个交点只指定一个朝根的方向。沿路遇到新的最高优先级时才换路。只追踪请求端点即可，无需枚举全部内部点。[五组核查](research_dynamic_shortcuts/evidence/curve_path_carve.txt)分开记录了交点询问次数和模拟扫描量。

[第 6 节](research_dynamic_shortcuts/curve_path_carve.md)给出另一种处理删边的方法。先检查距离，等本轮分裂结束后再统一取路。用多对数份只删边副本保留每个块名刚出现时的诱导子图。同根路若共享一致的前缀，只需要按下标读取路径就能构造压缩树。[带权网格](research_dynamic_shortcuts/evidence/curve_path_birth.txt)核对了 72 轮延迟删除。尚缺一般图的快速长路访问与失效定位，也未摊掉各插入窗口对非终端的重复工作。

## 用两次无向森林覆盖找当前比值环

[循环层与待查端点](research_dynamic_shortcuts/curve_voltage.md)给出一种简化的确定性精确流候选归约。第一处森林用欧拉区间的梯度差生成捷径。把每条捷径的梯度取整为层号偏移，第二处森林只查同一个点两个副本间的短路。按潜在收益从高到低检查端点，查不到就弹出，查到就保留端点供下次重查。失败次数由编号插入量支付，成功次数由推流次数支付。无需动态短环表或对所有环流同时有效的分解。

用 Chen 等 <https://arxiv.org/pdf/2311.18295> Theorem 4.1，候选总时间为 $N\exp(O(p^{41/42}\log(2+p)))$，$p=\lceil\log_2 N\rceil$。本归约保留了外部森林定理的指数。若同一接口给出多对数时间、放大和负载，则可得到 $N\,\mathrm{polylog}\,N$。尚缺这样的森林。[循环层核对](research_dynamic_shortcuts/evidence/curve_voltage.txt)覆盖 2635 个枚举环和 192 次查询，[计数核对](research_dynamic_shortcuts/evidence/curve_voltage_tour.txt)覆盖 7956 次树路推流。未做端到端验证或优先权确认。

## 推流无需逐边限制拼接次数

[抽到原边时结清旧版本](paper_maxflow_cycle_table/curve_sample_retire.md)给出一条随机归约。每步按展开长度抽查多对数个叶，换版时才精确下推欠账。所有清账按实际创建的节点数付费，允许任意共享、任意深度、同一边反复出现。每次抽样先沿重孩子倍增跳跃，再走到长度至少减半的轻孩子。对每个旧版本单独控制漏报概率，允许方向依赖过往抽样。

若动态方向算法的比值损失为 $K$，则每轮只需 $M K^2\,\mathrm{polylog}\,N$ 次查询和换版，执行方向的额外开销由此数与交付节点总数乘多对数控制。[精确对照](paper_maxflow_cycle_table/evidence/curve_sample_retire.txt)含 3000 步与 $2^{180}$ 次重复。[网格联动试验](paper_maxflow_cycle_table/evidence/curve_retire_flow.txt)用枚举环和试探步长跑通了两张单位容量图的整数流割核对。这放宽了方向的表示要求，仍缺同时满足多对数比值损失和摊还时间的方向算法。

## 从静态环表到全动态带权森林覆盖

[断片代表与预留链](research_dynamic_shortcuts/curve_fragment_forest.md)直接处理在线增删边和任意带权长路。切开旧环留下的小图仍近似保留受影响端点的距离。把每个受影响树片的代表接到下一层的指定副本上，可将当前球的所有点同时接入一棵树。长路按旧模板预留物理链，改段只切换接头。

取 $p=\lceil\log_2 N\rceil$。依赖静态环表的候选证明，确定性总时间 $(N+q)N^{o(1)}$，伸长、常度图点边副本数及摊还实际改写量均为 $\exp(O(\sqrt{p\log(2+p)}))$。该改写界不包含静态建表的内部计算时间。固定递归层数时可保多对数伸长与负载，任意常数 $\epsilon>0$ 下摊还时间可取 $O_\epsilon(N^\epsilon)$。仍未得到多对数更新时间。

[固定每点的一棵旧树](research_dynamic_shortcuts/curve_fragment_forest.md)把每点指定副本数的递推从 $P C'$ 降为 $P+C'$。每档只用 $bP$ 份分区，每点每份恰有一个指定位置。只从球心就能在最坏多对数时间找出包含整球的块。[第 7 节](research_dynamic_shortcuts/curve_fragment_forest.md)把森林裁到任意在线终端集 $A$，得到 $O(|A|\,\mathrm{polylog}\,N)$ 大小的带权图，虚边允许代表长路。只增删一个终端、查询近似点对距离或第 $k$ 近终端的距离均只需最坏多对数时间。物理边副本数和距离放大仍有逐层乘积。

[单层切段](research_dynamic_shortcuts/evidence/curve_fragment_forest.txt)核对 3200 个球，[五层分区](research_dynamic_shortcuts/evidence/curve_fragment_layers.txt)在三维网格及其子图上用精确距离核对 3593 个球、用逐层切段核对 3823 个球，[动态裁树](research_dynamic_shortcuts/evidence/curve_fragment_terminals.txt)核对 4800 个状态。还没有独立复核、完整递归实现或优先权结论。

## 在全动态图上按终端数压缩短路

[饱和边的两端](research_dynamic_shortcuts/curve_terminal_subgraph.md)允许边和终端任意增删。若输入路径只走多对数步，则当前 $k$ 个终端只需一张含 $(1+k)\,\mathrm{polylog}\,N$ 个点边的**真实子图**来近似这些距离，伸长和输出改写的摊还开销均为多对数。各时间段共用距离副本，准备后小批次只按终端与编辑数乘 $N^{o(1)}$ 付费。某条边用满后把两端作为终端，传给下一层的只有目标原路中间一段。

[加权网格核查](research_dynamic_shortcuts/evidence/curve_terminal_subgraph.txt)含 33947 对终端和低阈值失败对照。若事先知道一段删除序列，可取整段曾用边的并集，再在小图上运行下节的森林构造。自适应在线时只能保证子图，暂不能预取未来用边，带权长路也未解决。以下均为待独立复核的候选构造。

## 只删边图上的短距离森林

[断片接线](research_dynamic_shortcuts/curve_decremental_trees.md)在常度无向图上，将删边距离查询转为显式的低拥塞森林覆盖。每个多对数半径的无权球中的当前终端都在某棵树上，树距放大和点边副本数均为多对数。累计 $a$ 个终端、$d$ 次删除，只改写 $(a+d)\,\mathrm{polylog}\,N$ 个**实际森林点边**。同一轮分裂时保留原块已找到的路，按路经过的点曾有过的块名数控制重叠。删边距离用 Haeupler 等 <https://arxiv.org/pdf/2402.18541> Theorem 12.1，整个阶段仍需 $N^{1+o(1)}$ 时间。

[断树核查](research_dynamic_shortcuts/evidence/curve_decremental_trees.txt)检查了 1152 个状态的连通关系、空步和物理边有效性。尚缺对任意插入和带权长路的快速处理。

## 动态森林上的精确树路与带权环表的运行时间

[两层欧拉区间](research_dynamic_shortcuts/curve_forest_rope.md)把动态森林上的简单树路精确拆成 $O(\log^2 N)$ 个稳定编号。断边和接边只改写多对数个编号，所有编号及其子段也只有多对数负载。短路两端若挂着很长的分支，查询仍逐步还原真正的树路。[动态核查](research_dynamic_shortcuts/evidence/curve_forest_rope.txt)含 46905 条树路。

用 Chen 等 <https://arxiv.org/pdf/2311.18295> Theorem 4.1 的动态森林覆盖和无权短环表，可在 $(N+q)N^{o(1)}$ 总时间维护一般带权闭走表，支持任意整环流的整系数分解。费用与负载为 $N^{o(1)}$。只依赖这一种外部动态图结构也能给出确定性 $N^{1+o(1)}$ 精确最大流候选，未改进已有指数。森林覆盖已有次多项式损失，下节的多对数质量与这里的时间界目前还不能同时得到。

## 一般带权图的全动态低拥塞捷径

[断树后只传原终端](research_dynamic_shortcuts/curve_time_steiner.md)给出新的候选结构定理。任意增删改长下，两点间的当前最短路可以用多对数条固定展开的捷径和原边近似，伸长与原边同时负载均为多对数。初建和 $q$ 次编辑总共只增撤 $(N+q)\,\mathrm{polylog}\,N$ 个捷径编号。外层时间区间只传一个原路中段，内层断树后从各片选出仍在原块的终端。新树按原图距离建造，每层代价相加。

接到无权短环表后，可维持覆盖任意带权长环的闭走表，带长分解费用、原边同时出现次数和摊还编号改写量均为多对数。**这里按编号计，未解决快速建造长路。** [带权网格核查](research_dynamic_shortcuts/evidence/curve_time_steiner.txt)检查两套时间划分、断树、代表变更和 22151 对近点。仍需独立复核，尚未将两个动态算法端到端实现。

## 按中心数分档，加速全动态短环表

[分档覆盖](research_dynamic_shortcuts/curve_bucket_cover.md)给出确定性 $(N+q)N^{o(1)}$ 总时间的候选构造，同时保留下节的多对数负载、分解费用和改写量。每档只给同一家族的块分配互异颜色，其他家族复用颜色。复用时，两块已在更早的档分开，留出的距离足够抵消近似查询误差。这样可以按找到的点数支付分裂成本。副本数与外部距离更新时间各为 $N^{o(1)}$，离多对数仍有距离。[分档检查](research_dynamic_shortcuts/evidence/curve_bucket_cover.txt)只测覆盖引理，未实现全套动态数据结构。

## 全动态无权短环表的多对数改写量

[跨时间填充](research_dynamic_shortcuts/curve_timed_fill.md)处理最大度三的无权图，允许任意边增删。每个时刻从当前短环直接选段，比较相邻两层时要求两边的小路共同避开一组标记。对齐时间段和两套计数分别控制全程工作量与最深层的消失。候选结论是所有多对数长度目标环同时有多对数费用的整数分解，每条原边只出现多对数次。初建和 $q$ 次修改后，显式增撤的记录总步数为 $(N+q)\,\mathrm{polylog}\,N$。**这个界只计改写。** 原分裂步骤可能扫描整图，上节另给加速办法。带权动态长环的编号改写量见上面的捷径归约。

[在线立方体连接](research_dynamic_shortcuts/curve_timed_router.md)用二进制权重选中点，对累计占用过多的端点换槽。每次外部改动只付摊还多对数工作，允许自适应请求。[连接核验](research_dynamic_shortcuts/evidence/curve_timed_router.txt)与[384 个网格快照](research_dynamic_shortcuts/evidence/curve_timed_fill.txt)分别检查路由和带符号分解。尚未实现整个动态队列或独立复核。

## 确定性 $N^{1+o(1)}$ 建表，同时保持多对数负载和分解费用

[只分裂的覆盖与两类标记](paper_static_cycle_family/curve_nested_online.md)将[嵌套填充](paper_static_cycle_family/curve_nested_cubes.md)的三次方建表加速到确定性 $N^{1+o(1)}$。令 $N=m+n+2$，$P=\mathrm{polylog}(N)$。对于多对数位正边长的一般无向图，构造固定简单环表，每条原边在表中至多出现 $P$ 次，任意实环流都能按带长一范数至多 $P$ 倍的费用精确分解。整数流还可用整数系数。建表后单边梯度修改只影响多对数条记录。

每一层都从同一个原环取段，费用按原环相加。小块的路径负责证明终端仍然够近，大块只负责填充相邻两层之差。将两类路径的饱和标记错开两层，只修复必要的小路。除无向删边距离与路径报告外，建表的本地工作为 $NP$。距离算法用 Haeupler、Long、Saranurak <https://arxiv.org/pdf/2402.18541> Theorem 12.1。[在线核验](paper_static_cycle_family/evidence/curve_nested_online.txt)以精确短路替代外部算法，含过载对照。[带权分区核验](paper_static_cycle_family/evidence/curve_weighted_partition.txt)检查原图球、边界距离和扫描量。

[带权线性分解](paper_static_cycle_family/curve_linear_fill.md)进一步给出固定矩阵 $H$。每条输入边只对应多对数个闭走系数，每条物理边在闭走表 $C$ 中也只出现多对数次。$CH$ 在环流空间上恒等，按出现次数计的带长费用只增多对数倍。[有理数检查](paper_static_cycle_family/evidence/curve_linear_fill.txt)核对跨尺度运输和投影。

[确定性精确有向流候选](paper_maxflow_cycle_table/curve_distance_flow.md)将新建表法接到切段和原始势下降上。固定 $\epsilon>0$ 时可保多对数比值误差和 $N\,\mathrm{polylog}_\epsilon N$ 次顶层调权，总时间 $O_\epsilon(N^{1+\epsilon})$。另一组参数给出确定性 $N^{1+o(1)}$ 总时间，未声称改进已有指数。仍缺更快的距离处理和跨时间组合。以上为待独立复核的候选证明，未完成外部距离结构和最大流的端到端实现。

## 一般带权环表等价于一个排列问题

[两种次序的区间和](paper_static_cycle_family/curve_permutation.md)把静态环表的多对数目标化成一张排列。给每个位置两种二进前缀，找整数列，使每个前缀块在所有列上的区间和绝对值之和都小，同时每个单位向量都能用小的带长系数代价表示。对所有可逆二进仿射排列，换基后作二维差分，每列至多四个非零元，两项界均为 $O(\log^2 s)$。[排列与三维网格检查](paper_static_cycle_family/evidence/curve_permutation.txt)。

任意排列也得到上述确定性 $N^{1+o(1)}$ 建表，$NP$ 时间仍未解决。第 6 节证明，在均匀随机排列上，若前缀负载为多对数，则以高概率至少 $s-o(s)$ 列各需 $\Omega(\log s/\log\log s)$ 个位置。几乎每个单位向量的带长系数代价也有同阶下界。

[局部归约](paper_static_cycle_family/curve_short_local.md)先把带权图压成无权、最大度三、小直径的实例。树的遍历区间只保留端点之间的净流，每条原边在同一深度最多付两次。再按 BFS 树的先序把非树边放到两棵满二叉树的叶匹配上。[分段与回填检查](paper_static_cycle_family/evidence/curve_short_local.txt)。上述均为待独立复核的静态结果。

[切段反例](paper_maxflow_cycle_table/curve_cut_product.md)给出另一项限制。在单位三维网格上，即使每层环表、树覆盖都有常数保证，闭走展开没有反向抵消，嵌套切段的比值损失仍可达 $3^h$。[八层检查](paper_maxflow_cycle_table/evidence/curve_cut_product.txt)。这排除了仅由单层条件推出误差相加，未给具体的随机算法或重建调度下界。

## 把改动过的环切成路径，递归求精确有向最大流

[切段定理](paper_maxflow_cycle_table/curve_broken_cycles.md)把初始图上的 $b$ 次任意增删边或改权压到至多 $bA$ 条边，每次只向小图传递至多 $A$ 次编辑，$A=\exp(O(\sqrt{\log N\log\log N}))$。核心是先在完整旧图上分解环流，由旧环片段和几片固定森林共同承担新的端点。所有已删边的流量合计恰好为零，切掉它们后仍然守恒。无需在删边后修理旧树的距离。

[精确最大流候选稿](paper_maxflow_cycle_table/curve_cycle_flow.md)把静态表、切段、拼接计数器与原始势下降接起来。多项式整数容量时，候选高概率工作上限为 $(m+n)\exp(O(\log^{3/4}N\,\log^{1/4}\log N))$。这条路线简化了动态图部分，指数比仓库已有候选界大。当前损失来自逐层分解和更新次数相乘以及定期重建。[切段核查](paper_maxflow_cycle_table/evidence/curve_broken_cycles.txt)及[推流与恢复核查](paper_maxflow_cycle_table/evidence/curve_cycle_flow.txt)均为分项小图测试。尚未完整实现、独立复核或解决多对数目标。

## 一张稀疏简单环表同时覆盖所有梯度

[一般图定理](paper_maxflow_cycle_table/curve_all_cycles.md)给定正长度，令 $p=O(\log N)$，$A_1=\exp(O(\sqrt{p\log(2+p)}))$。候选构造用 $NA_1$ 工作列出简单环，每条原边只出现 $A_1$ 次，同时对所有实环流提供 $A_1$ 倍内的带长一范数分解。因此任意自适应单边梯度改写后，最坏 $A_1$ 工作即可维护近似最小比值环的值与编号。固定每对点的一条最短路，长环就能拆到多项式种见证上。建表无需计算这些最短路。

[超立方体四边形分解](paper_maxflow_cycle_table/curve_cube_cycles.md)把块内路由的费用留在当前层，下一层只保留各块广搜树对应的原边。辅助图上精确散度低能量流的查询降至 $(1+k)A_1$。原图高精度读数仍有独立的较大指数。见[立方体核查](paper_maxflow_cycle_table/evidence/curve_cube_cycles.txt)和[全部简单环核查](paper_maxflow_cycle_table/evidence/curve_all_cycles.txt)。固定表尚未支持同一环内任意大幅的相对改权。

## 抽一条收缩链，供整次查询改写梯度

[环流分解](paper_maxflow_cycle_table/curve_cycle_chain.md)在固定长度的无向图上给出一个候选静态结构。对任意事先指定的环流，抽一条链就能以常数成功概率控制分解总长，成功时对随后的所有梯度同时有效。每层保留森林和少量原边，删叶后压成边不交的链。因此梯度改写传到下一层时至多改一个编号。一次求流只需比较一份固定环流，输出能量可以直接验收，这就省去了外部全动态图比值环层次。

记 $p=O(\log N)$，$A=\exp(O(p^{2/3}\log^{1/3}(2+p)))$。在前稿静态建图和电路假设下，预处理 $NA$，单次查询 $(1+k)A$ 得到辅助图精确散度、低能量流，$(1+k+E/\eta^2)A$ 得到原图逐边电流读数。两项均按单次高概率上限计。[加权三维网格核查](paper_maxflow_cycle_table/evidence/curve_cycle_chain.txt)验证了重构与单边改写。外层收缩与块内找路仍有两层递归。尚无任意调权或一般有向最大流的多对数结论。

## 按需求支撑找出精确流，再读原图电流

[查询算法](paper_resistance_transport/curve_sparse_cycle_query.md)从一份可能拥塞的短路流出发，每步只加一条随机边和一份短环流。最终把抽样均值换回起始流，精确满足散度。按二进制位分组还能确定性选边。给一条隐式长闭走，只需沿展开树的一条分支下降，就能找到保留足够收益的显式短环流。

常规对数位宽下，令 $N=m+n$。候选界为 $N^{1+o(1)}$ 预处理后，在固定辅助图上用摊还 $(1+k)N^{o(1)}$ 工作找出服务 $k$ 项需求的流，能量至多原图最小能量 $E$ 的多对数倍。再用高精度跨图表，以摊还 $(1+k+E/\eta^2)N^{o(1)}$ 工作得到原图上逐边误差至多 $\eta$ 的电流，原先的两项乘积变为相加。原图电导固定。[数值核查](paper_resistance_transport/evidence/curve_sparse_cycle_query.txt)只用枚举环和稠密真电流。时间界依赖前稿和外部动态比值环层次的逐层路径保证，待独立复核与查重。

## 在同一张图上同时实现短路、全谱上界和稀疏精确送流

[全谱电阻捷径](paper_inverse_frame/curve_single_paths.md)把原来一般加权图上的建表、路长和谱损失都降到多对数因子。每条边按长度平方倒数计电导。由逐行稀疏的拉普拉斯逆因子，把全谱预算分到各列，按累计用量调价。每个点可预选一份平移方格，使涨价后仍能在同桶找到近点。只对代表点和见证点取 Schur 补就能控制代表数量。给定合格逆因子后构造是确定性的，事后指定任意终端集也只需按终端数付费。[分桶与恢复检查](paper_inverse_frame/evidence/curve_single_paths.txt)包含中转点已离开原桶的情形。

[精确稀疏送流](paper_resistance_transport/curve_exact_support.md)再加入从固定运输图抽出的部分边。同一张谱代价受控的图上，每份 $k$ 项平衡需求都有至多 $k$ 乘多对数项的流，散度精确，能量和归一化流一范数分别至多为最小能量和最小电阻运输费的多对数倍。证明先用捷径上的稀疏测试控制所有超阈值势差，再用短环舍入压小支撑。[舍入检查](paper_resistance_transport/evidence/curve_exact_support.txt)逐次验收散度。**该证明只给出稀疏流的存在性**。上方的[后续算法](paper_resistance_transport/curve_sparse_cycle_query.md)给出较弱的次多项式支撑与查询界。两篇均依赖前稿，待独立复核与查重。

## 在一张图上为任意终端集建浅树

[共用 Schur 补选边](research_polylog_maxflow/curve_schur_trees.md)给任意一组终端建一棵对数深度的树，允许树边为原图中没有的点对。每条边直接以原图有效电阻倒数计电导，按电导独立提议父边时，整棵树的拉普拉斯以高概率至多 $O(\log n)L$。每点直接选最大电导邻边也有 $O(\log^2 n)L$ 上界。多组之间距离足够大时，对整个森林仍有同一界。这个单批静态构造只用已有的常数精度稀疏 Schur 补。若调用前稿的终端图恢复，事后给 $t$ 个终端可在 $t$ 乘多对数工作内建树，谱损失为多对数。

一棵浅树只保证相对组直径的路长。局部点数满足文中条件时，可按尺度和颜色合成全点对捷径图，且能沿割点拼接。双星说明任意指定分组可能造成线性损失，梳形网格说明局部点数条件不能覆盖一般图。[数值核查](research_polylog_maxflow/evidence/curve_schur_trees.txt)包括弱连接网格和 37 个三角形组成的链。候选结果待复核和查重。

## 用原端点分层，给电阻捷径控制一组测试势的总代价

[按测试势选路](research_polylog_maxflow/curve_price_paths.md)在每层用原始点对判断哪些还需连接，端点在相邻层的代表之间只走一次。给一组向量势，以输入规模乘多对数工作建表，所有点对都有多对数跳、长度至多多对数倍电阻平方根的路，每条捷径按长度平方倒数计电导。合计测试能量只放大多对数倍。给定低维势空间，还可用能量正交基控制整个子空间。

极小极大给出一种抽图分布，每张都有短路，期望拉普拉斯受多对数倍谱上界控制。这一步只控制期望，后续[全谱捷径](paper_inverse_frame/curve_single_paths.md)给出单图保证。多点电流查询仍缺。[小图核查](research_polylog_maxflow/evidence/curve_price_paths.txt)分别记录测试代价与最坏谱方向。候选证明只需电阻基的两种费用界，待复核和查重。

## 一张固定稀疏图同时服务所有需求

[固定图上的线性送流](paper_resistance_transport/curve_fixed_transport.md)把上一版按需求选择的辅助边和送流映射一起固定下来。按消元度分批，先对当前入口建稀疏代理，再切到电阻直径小的扩展块中。每次交付至少一半漏失小的消元列。修正误差同时在系数一范数和二范数下收缩。候选证明给出近线性建表和整向量作用，流量能量和按原图电阻平方根计的运输费各自只损失多对数倍。

同一张图还能[控制所有受谱上界约束的图的超阈值势差](paper_resistance_transport/curve_fixed_transport.md)，允许多对数倍放宽门槛。[小图核查](paper_resistance_transport/evidence/curve_fixed_transport.txt)记录弱连接网格上两档漏失门槛及最坏方向。证明依赖前稿和加权扩展分解，待独立复核与查重。建图已与需求分离，送流仍可能扫全图。尚未按输入支撑和输出精度实现亚线性查询。

## 按一份需求配平，抽少量点同时控制总能量和各方向误差

[按需求加权消元](paper_resistance_transport/curve_transport_sample.md)给出一个条件候选结果。给平衡需求 $b$，用有效电阻平方根作点对距离，$T(b)$ 为最小运输费，$E(b)$ 为最小电流能量。把同号、势和度各自相近的消元点放在一起，用势的相对大小加权入口。压缩保留两边总量，得到一张随需求选择的稀疏辅助图和精确可行流，同时限制全图谱代价、流能量和运输费。

给事后指定的 $u$ 项需求，在终端图预处理后用 $(1+u+k)P$ 工作抽至多 $2k$ 个原支撑点，$P$ 为多对数。得到无偏平衡需求，白化后协方差的算子范数至多 $P E(b)/k$，期望总能量至多 $E(b)+P T(b)^2/k$。任何同支撑预算的无偏方案期望总能量都至少为 $\max(E(b),T(b)^2/(2k))$。[小图核查](paper_resistance_transport/evidence/curve_transport_sample.txt)对比先加权与事后乘势。证明依赖前稿，待复核与查重。辅助边随输入改变，仍缺能直接使用固定预处理表的多轮算法。

## 消元列的支撑与剩余能量同时计费

[只对当前批的入口加权](paper_resistance_basis/curve_star_rows.md)把指定消元列的支撑上界从 $P/\epsilon^4$ 改进到 $P/\epsilon^2$，$P$ 为多对数。对同一组列的所有组合，原图需求能量范数的误差仍至多 $\epsilon$ 乘系数二范数。并联支路给出固定列的 $\Omega(1/\epsilon^2)$ 支撑下界。此版依赖带两侧方差界的有向消元。

[按幅度分配精度](paper_resistance_basis/curve_star_tail.md)使单份 $t$ 项需求的辅助流和剩余需求合计至多 $Pt/\epsilon^2$ 项，剩余能量至多原值的 $\epsilon^2$ 倍。工作量仍允许精度倒数的更高次幂。这还给出一个同时保持运输费和能量的显式稀疏基，运输费的一个方向损失次多项式。同时压小剩余支撑与能量的乘积，尚不足以控制后续依赖抽样结果的多轮偏差。[数值记录](paper_resistance_basis/evidence/curve_star_rows.txt)包括自返质量很大的加权路径。候选证明仍待独立复核与查重。

## 控制每个消元点的边数，给整组终端取一张小流表

[只抽外端点的消元列](paper_resistance_basis/curve_sparse_pivots.md)用 $(m+n)\operatorname{poly}(\log n,1/\epsilon)$ 工作，把指定调和分解中的每个散度列压到多对数乘 $\epsilon^{-4}$ 项。所有列组合的误差在原图需求能量范数下一起受控。只需知道每个外点连向当前批的杠杆分数总和。先据此缩小边界，再把邻边仍多的少数列单独重算。调整分层还能用恰好 $n-1$ 个稀疏零和列的外积和，在 $1\pm\epsilon$ 倍内逼近连通图拉普拉斯。

[整组终端流](paper_terminal_operator/curve_sparse_lift.md)在固定辅助图上为事后选择的 $t$ 个终端挑出 $t\operatorname{poly}(\log n,1/\epsilon)$ 条边及同规模电路。对全部终端需求，辅助流能量至多原最小能量的 16 倍，剩余散度的最小能量至多原值的 $\epsilon^2$ 倍。这还给出下方终端逆电路的较短证明，可以直接读取消元列，省去带符号拟合和有向消元。精确修复的支撑增长仍未解决。[小图核验](paper_resistance_basis/evidence/curve_sparse_pivots.txt)包括单桥网格及并联支路。以上均为候选结果，待独立复核和查重。

## 在原顶点上给每对点一条短路，同时限制整张图的谱代价

[有效电阻捷径图](research_polylog_maxflow/curve_resistance_paths.md)给出一个候选构造。对一般正电导无向图，记 $N=m+n$，常规对数位宽下 $A=\exp(O(\sqrt{\log N\log\log N}))$。用 $NA$ 工作构造只有 $n$ 乘多对数条边的辅助图。长度为 $\ell$ 的捷径以 $1/\ell^2$ 计电导，整图拉普拉斯至多 $A L$。任给点对 $u,v$，多对数工作取出多对数跳的路，长度至多 $A\sqrt{R_{uv}}$，每条边长度至少是自身两端有效电阻的平方根。

在近似 Schur 补上抽边，分开支撑的势测试把遗漏量转回精确图。给漏掉的点对随机赋号，用下方的运输费和能量同时控制所需的代表点数。每一层只递归一次。[小图核查](research_polylog_maxflow/evidence/curve_resistance_paths.txt)覆盖单桥网格、删弱边和临时边替换。证明依赖前稿，待独立复核。多对需求同时选路时，仍须控制共用捷径带来的能量增长。

## 同一组图坐标同时估计电流能量和运输费

[有效电阻运输与正交基](paper_resistance_basis/curve_resistance_basis.md)给出一个候选结构定理。用有效电阻的平方根给任意点对定价。对一般正电导图，有一套可近线性隐式构造的正交坐标。任意平衡点需求的坐标二范数平方等于最小电流能量，一范数在多对数倍内给出最小运输费。对偶上，坐标逐项误差同时控制全部点对的归一化势差。证明在反向访问分解中限制消元点的关联边杠杆分数总和。每补回一点，旧点上这些总和的正增量合计至多一。

[小图核查](paper_resistance_basis/evidence/curve_resistance_basis.txt)包含只留一条跨面边的三维网格和强制回补。该结构仍待独立复核及查重。仅按运输方案抽点对压低剩余能量时，支撑增长可能抵消全部收益。高精度逐项查询的加性时间界仍缺。

## 任意图上为整组终端取出一张固定线性电路

[终端 Schur 逆电路](paper_terminal_operator/curve_terminal_circuit.md)把下方的单次求解加强到同一批终端上的全部需求。给任意正电导图，取逆多对数精度 $\epsilon$。一次近线性预处理后，任选 $t$ 个终端，在 $t$ 乘多对数工作内取出同规模的对称线性电路。以高概率，对该组终端的所有平衡需求，它的二次型同时以 $1\pm\epsilon$ 保留原图最小能量。以后运行电路无需再访问全图。电路未必对应一张正电导图。

[共同选行](paper_terminal_operator/curve_common_rows.md)用矩阵乘权逐轮测试遗漏的方向。最小二乘残差可以用少量预存子块计算。最后合并各轮选出的调和方向，在并集上重新求解。[小图记录](paper_terminal_operator/evidence/curve_common_rows.txt)核对整个终端空间的谱误差。结论依赖前面构造的粗终端图和带符号稀疏表，仍待独立复核。第 6 节给出一个限制，若在这组基上把所有终端电流的相对二范数误差统一压到 $1/(4\sqrt k)$，有些 $k+1$ 个终端的图需要 $\Omega(k^2)$ 列。该限制不适用于只报告逐项大电流。

## 一般图的反向访问分解和事后终端势

[反向访问分解](paper_resistance_basis/curve_reverse_landmarks.md)给出一个候选底层定理。每层从各保留点分别发起游走，碰到另一个保留点就停。补入会被许多游走访问的点，最后从后向前取并。这样每个点在每层被访问的期望次数只需多对数，同一条游走只计一次。用这些层的调和梯度表示电流，任意 $t$ 项需求、能量为 $E$ 的电流系数一范数至多 $\sqrt{tE}$ 乘多对数。分解本身只用高精度静态拉普拉斯求解，不要求电阻直径小。

[一般终端势](paper_terminal_operator/curve_harmonic_read.md)据此提出一项条件推论。在逆多对数精度 $\epsilon$ 下预处理任意正电导图，之后任选 $t$ 个终端和一份平衡需求，在 $t$ 乘多对数工作内求出终端势，终端 Schur 能量范数的相对误差至多 $\epsilon$。预处理为图规模乘多对数。第一次求解用软阈值恢复电流系数，第二次控制残差的最大坐标，读回点势。不同需求可以使用不同的随机近似。

[任意新增边](paper_terminal_operator/curve_harmonic_rewire.md)进一步允许事后跨分量接线，电导增幅不限。按新增边、输入和指定读数的总规模乘多对数查询。也能在保留谱下界时批量减权。仍以固定底图为准，无法只按相邻版本之差收费。查询依赖前稿的稀疏电势、带符号拟合等候选构造，尚需独立复核。[小图记录](paper_resistance_basis/evidence/curve_reverse_landmarks.txt)覆盖加权长路、弱桥、跨分量重接与减权。测试用了稠密矩阵。

## 事后选择终端，保留所有需求的相对能量

[相遇后重新分流的随机游走](paper_terminal_operator/curve_terminal_particles.md)给出新的候选定理。设底图最大加权度乘有效电阻直径为多对数，取逆多对数精度 $\epsilon$。一次近线性预处理后，任选 $t$ 个终端，用 $t$ 乘多对数工作构造线性电路。对这些终端上的所有平衡需求，输出的平方范数以 $1\pm\epsilon$ 保留原图最小电流能量。该电路还能在一张固定辅助图的少量边上实现这些需求。每个终端只发出多对数份，计数相遇时先合并有符号需求，再平均分给所有出发的计数。第 7 节的树例说明保持各自的原始需求继续独立走会在最坏方向上损失终端数因子。

[事后接线查询](paper_terminal_operator/curve_particle_rewire.md)由此去掉下篇的预选端点要求。任意新增边的电导可以很大，按当前新增边、输入和指定读数的总规模乘多对数工作查询投影，误差按输入二范数计。仍需保留底图。两篇的主要结果不依赖此前的带符号拟合。完整三维盒和只靠一条单位桥连接的两个半盒均符合参数要求，退化成长路径时参数过大。[小图核查](paper_terminal_operator/evidence/curve_terminal_particles.txt)使用稠密 Schur 补，尚缺独立复核。

## 固定终端后任意重接，按指定边集读取内部电流

[终端重接](paper_terminal_operator/curve_terminal_rewire.md)把可能变化的边全部拿出底图，只需预先圈定端点。预处理任意静态底图后，每次可以在这些端点间任意连边，包括跨分量重连、断开和大幅改权。可读取新图投影的指定子块，也可对终端注入读取指定内部边的电流。逆多对数精度下，候选预处理费用为底图规模乘多对数，查询费用为终端数、当前全部接线数、输入输出规模之和乘多对数。投影误差按输入范数计，点需求误差按新图完整电流范数计。

把终端图流量和新增边流量放在同一个散度约束里，目标函数的条件数只取决于终端图近似倍数。[核查](paper_terminal_operator/evidence/curve_cross_transfer.txt)覆盖两个半盒之间的断连、弱桥和整面重接。仍依赖前稿的带符号表，尚未独立复核。没有按相邻版本间的改动量计费。

## 有谱等价参考图时，在线改需求、按电流能量报告

[两图之间的电流转换](paper_terminal_operator/curve_cross_transfer.md)只要求输入图的拉普拉斯被输出图的多对数倍控制。在一组正电导并图上提取不同投影子块，再向零点外推，得到带符号稀疏表。两图无需同边集。

[在线需求压缩](research_polylog_maxflow/curve_cross_energy.md)另要求双向谱等价，且参考图有[乘积图逆](research_polylog_maxflow/curve_product_inverse.md)那样的高精度系数表。记 $N$ 为总点边数，位宽和精度位数为 $O(\log N)$，$A=\exp(O(\sqrt{\log N\log\log N}))$。候选界为 $NA$ 静态预处理，每改一项点需求花多对数工作，每次以 $(1+E/\eta^2)A$ 工作给出逐边 $\eta$ 近似，$E$ 是目标图真实电流能量。一次给 $u$ 项需求只另付 $u$ 乘多对数。允许三维网格非乘积改权和有短绕路的缺边。按环流能量收费还需双向稀疏映射。[小图核查](paper_terminal_operator/evidence/curve_cross_transfer.txt)包括大幅相消和只留一条跨面边的失效例。依赖前稿，仍缺独立复核和在线改阻。

## 任选点对，按真实电流能量报告

[按子图需求能量选分支](research_polylog_maxflow/curve_demand_sample.md)把下方的静态查询扩展到任意点对，不必给出一条连接路径。设 $N=m+n$，位宽、精度位数均为 $O(\log N)$。在 $N^{1+o(1)}$ 预处理后，对任意同分量点对 $s,t$，以 $(1+R_{st}/\eta^2)N^{o(1)}$ 工作返回单位注入的归一化电流逐项 $\eta$ 近似，$R_{st}$ 是有效电阻。对在线逐项改写的边输入，也可以按点对抽样查询电势差。

抽一次只进入一个孩子。子图能量决定选择概率，回填时把所有孩子合在同一张电路上抽样。两个均方界正好消去分支数的平方。[小图记录](research_polylog_maxflow/evidence/curve_demand_sample.txt)覆盖路径合并、抽样二阶矩和电势差。证明仍依赖下方候选构造。多点需求还要按每次抽样的非零需求数收费，电阻保持静态。

## 一般图的高精度静态电流查询

[双向抽样的近似斜投影](research_polylog_maxflow/curve_oblique.md)给出一个候选定理。对任意静态正电导图，设 $N=m+n$，位宽和精度位数均为 $O(\log N)$。令 $A=\exp(O((\log N)^{2/3}(\log\log N)^{1/3}))$。用 $NA$ 工作预处理，对任意 $u$ 项输入 $x$，用 $(1+u+\|x\|^2/\eta^2)A$ 工作返回稀疏读数，高概率同时把归一化电流或环流的每项误差压到 $\eta$。允许三维网格任意缺边。这一结论依赖下方的带符号表和精度放大，尚待独立复核。

[森林分布](research_polylog_maxflow/curve_portal_balance.md)按树边负载切出少量根点，给每一份收缩图单独选择尺度，分别控制收缩和回填的均方费用。稠密部分按扩张块换成星形图，让每份森林只调用一次递归。[小图记录](research_polylog_maxflow/evidence/curve_oblique.txt)核对两层递归的散度、截断、精度放大与多重图负载。测试使用稠密矩阵，尚未实现完整渐近算法。当前仍要在每层的分支数和总深度之间取舍，也没有解决动态大幅改权。

## 按指定边集读取投影，允许一批删边或改权

[按稀疏表的列能量选符号](paper_terminal_operator/curve_signed_mass.md)加强下面的静态候选定理。精度 $\epsilon$ 可以提高，抽样的二阶矩界只随位宽和规模的对数增长。建表仍要付 $1/\epsilon$ 的多项式。每个非零项交给一个端点保存，任何事后选择的子块都能按两侧维数之和读取，保留同一加性谱误差。

[改边后的局部查询](research_polylog_maxflow/curve_signed_block.md)在任意底图上允许一批删边或改权。若 $L'\succeq\mu L$ 且逐边增幅、$1/\mu$ 和误差倒数都是多对数，就能按改动边、输入边和指定读数边的总数乘多对数工作近似新投影子块。相对固定底图计算改动总数。第 2 节给出另一项推论，若有可快速抽样的斜投影，可用 $\exp(O(\sqrt{\log n\log\log n}))$ 的额外因子把静态逐项读数提高到逆多项式精度。[小图核查](paper_terminal_operator/evidence/curve_signed_mass.txt)包括删边接近断连时的放大。一般图上的新构造要多付次多项式费用，直接对近似表作幂会放大正交补上的误差。

## 一般图上显式压缩带符号的电流投影

[带符号拟合](paper_terminal_operator/curve_signed_fit.md)给出一个候选定理。对任意正电导图，在 $(m+n)\operatorname{poly}(\log n,1/\epsilon)$ 工作内构造显式稀疏对称矩阵 $Z$，使 $\|Z-J\|_{2\to2}\le\epsilon$，其中 $J$ 是归一化电流的正交投影，假定输入和失败概率倒数为多对数位。允许三维网格任意缺边。用矩阵乘权选符号，每轮只请求一个按当前测试重新加权的非负转移矩阵。[有向消元](research_polylog_maxflow/curve_feedback.md)把这次请求化到二分图奇异值稀疏化，内部的慢混合不增加轮数。

[数值记录](paper_terminal_operator/evidence/curve_signed_fit.txt)核对非对称消元、加权缺边网格、符号回应及稀疏外积。尚缺独立复核。固定逆多对数精度时可按输入能量抽样，但仍有总二范数至多 $\epsilon\|x\|$ 的偏差。若输入能量为门槛平方的 $k$ 倍，逐项验收可能要求 $\epsilon$ 缩小到 $1/\sqrt k$，目前建表费用过高。

## 慢混合图上的环流能量查询

[在森林外侧消去电势](research_polylog_maxflow/curve_forest_cycle.md)补上森林算法的环流一侧。在树路耦合较弱、收缩后为完整二分图且树枝按矩形接线时，单次改写任一物理电压或电阻用多对数工作。对稠密的当前负载，报告按真实归一化环流 $g$ 收费，工作为 $\widetilde O(1+\|g\|^2/\epsilon^2)$。先用共同正交基合并压降，消去点势，再按真实电阻抽样。第 7 节允许组间缺边，但另计基图上的非零常数项。

[完整布线变体](research_polylog_maxflow/curve_forest_cycle.md)用不同长度的单位边链保留稀疏方向表下界，同一族图上两侧投影都能按输出能量查询。[小图检查](research_polylog_maxflow/evidence/curve_forest_cycle.txt)覆盖格点布线、梯度抵消、改权和稀疏组间连接。尚不适用于任意森林接线，也没有消除历史查询的自适应条件。

## 只按历史解之间的变化收费

[跨版本误差传递](research_polylog_maxflow/curve_transport.md)给出一个候选恒等式和历史查询算法。每个祖先的读数误差传到今天只看两个端点，保留符号后中间变换全部消去。对满足森林条件且尺度比受控的电阻序列，若所有可用电阻向量构成的预定集合有多对数位编号，允许根据读数选版本和负载，按区间改写数及真实差分能量报告。大幅换档在第 7 节另有双侧条件。只看一次中位数再选电阻已能破坏一般的方差论证。

[快速混合图上的稀疏点势](research_polylog_maxflow/curve_expander_cancel.md)先消除边输入里很大的梯度，再按剩余环流能量抽样。谱隙足够且所有电导在固定多对数倍区间内时，两侧都支持完全自适应的历史差分。[历史检查](research_polylog_maxflow/evidence/curve_transport.txt)和[稀疏点势检查](research_polylog_maxflow/evidence/curve_expander_cancel.txt)分开核对代数和数值行为。一般图的大幅自适应漂移仍未解决。

## 逐边检测的下界与按电流能量抽样

[长方形测量图](research_polylog_maxflow/curve_read_grid.md)给出一个候选下界。在最大度三、单位电阻的三维网格子图上，即使看完图才选表，若各列都是二范数至多一的梯度、每行至多 $s$ 项，且对所有梯度 $g$ 都有 $\|g\|_\infty\le L\|A^\top g\|_\infty$，则最坏情形 $s+L^2=\widetilde\Omega(m^{1/5})$。因此收束用稀疏方向统一验收逐边误差的路线。

[树和森林上的能量抽样](research_polylog_maxflow/curve_tree_energy.md)在同一族图上给出正面结果。归一化电流为 $g$ 时，支持任意点对需求更新和所有电阻在 $[1,2]$ 内独立改写，更新用多对数工作，按 $\widetilde O(1+\|g\|^2/\eta^2)$ 工作报告大电流。算法先消去串联链内部需求，再将树内和树间的流量分开处理。适用条件是树内路径的耦合弱、收缩后谱隙足够大。尚不能按两个历史版本的差分能量计费。[小图记录](research_polylog_maxflow/evidence/curve_read_grid.txt)覆盖布线、编码回读和电流级数等分项检查。

## 一般图上按投影后能量支付贪心修正

[贪心修正和电流读数](research_polylog_maxflow/curve_greedy_read.md)证明任意连续一段的净位移平方至多该段能量下降的十倍。配合一般图的稀疏电势表和二进区间抽样，$k$ 项输入 $x$ 可以用 $(1+k+\|Jx\|^2/\theta^2)\operatorname{polylog}$ 工作得到实际梯度，剩余误差在全部指定方向的读数至多 $\theta$。算法先消掉输入中的环流，再按剩余能量计费。

逐边读数还需要第 1 节的条件 (4)。星形树例子说明单凭原表谱界不能推出该条件，改选方向可以改变结论。[小图核验](research_polylog_maxflow/evidence/curve_greedy_read.txt)分别检查全部时间区间、三层抽样和方向选择。下述结果进一步排除了这一类统一构造。

## 乘积图上保留正负抵消的高精度电流查询

[高精度逆与共同正交基](research_polylog_maxflow/curve_product_inverse.md)给出一个独立候选定理。在固定维乘积图上，每轴有小分隔集且电导在其余坐标上复用。按轴分离有理函数，把各移位的输出同时换基。稀疏输入只改变少量系数，每条边也只读少量系数。对 $k$ 处输入差分，列出超过 $\eta$ 的归一化电流差分 $g$，工作至多 $(1+k+\|g\|^2/\eta^2)\operatorname{polylog}$。能量在带符号相加后计算。静态结论不依赖点对打包。

[批量失效](research_polylog_maxflow/curve_product_failures.md)另借助点对打包，允许相对同一底图任意加边、删边和改权，包括断连。$k$ 还须包含例外总量。[分项检查](research_polylog_maxflow/evidence/curve_product_inverse.txt)覆盖高精度有理展开、共同换基、断连、重连和零信号。任意缺边的三维网格仍可能有线性多个例外，未得到一般有向图的最大流界。

## 一般加权图的稀疏电势表

[逐行稀疏的拉普拉斯逆因子](paper_inverse_frame/curve_resolvent_frame.md)给出一个独立候选定理。静态近线性预处理得到非负矩形表 $B$，每个顶点只参加多对数列。同时对全部零和需求 $b$，$\|B^\top b\|^2$ 在多对数倍内近似 $b^\top L^\dagger b$。归一化梯度表即使逐项取绝对值也有多对数谱界。任取终端时只需读出对应行。第 6 节推广到正定对称对角占优矩阵，允许有符号非对角项。

构造把 $(I+tL)^{-1}$ 的每一列按电势高度分档。下降一档，随机留下约一半的源，在留下的源周围扩大求解区域。相邻局部解之差的能量随入选概率一起减小。第 5 节用分桶求解寻找这些区域，无需读出稠密逆。[数值检查](paper_inverse_frame/evidence/curve_resolvent_frame.txt)使用小图和稠密求解。一般图的环流一侧和大幅改权的维护仍未完成，优先权和完整证明待复核。

[随机消元](paper_inverse_frame/curve_harmonic_records.md)另给出正交调和基内部的绝对值谱界。若只按原幅度保留单点调和电势，在完整接地三维网格上要覆盖全部方向就需 $\Omega(n^{4/3})$ 个显式电势项。前述分档构造允许将抽中的层差放大。

## 从逆二次型恢复图与任意终端查询

[隐式点对打包](paper_graph_recovery/curve_hidden_graph.md)给出一个独立候选定理。给定近似未知图拉普拉斯伪逆的矩形因子，用多对数次正向和转置乘法，加近线性额外工作，恢复一张显式多对数倍谱近似图。算法把大量候选点对放进等权完全二分图，只按端点标签继续细分。若打包没有成功，历轮矩阵价格给出覆盖全部点对的上界。[只给逆矩阵乘法](paper_graph_recovery/curve_hidden_matvec.md)时可用逐级移位构造因子，前一档的误差只影响多项式次数。

[任意终端查询](paper_graph_recovery/curve_terminal_graph.md)将这个结果与逐行稀疏逆因子组合。一次近线性预处理后，事后任选 $k$ 个终端，按 $k$ 乘多对数工作输出一张近似 Schur 补的图。允许在终端之间继续加边、合并顶点及消元。尚不能任意删边或读取所有原边响应。[小图恢复](paper_graph_recovery/evidence/curve_hidden_graph.txt)、[大块细分](paper_graph_recovery/evidence/curve_hidden_blocks.txt)及[移位检查](paper_graph_recovery/evidence/curve_hidden_matvec.txt)分别核对不同步骤，完整证明与文献优先权仍待复核。

## 用稀疏电势表计入守恒误差

[混合残差](research_polylog_maxflow/curve_soft_balance.md)在一般图上把逐弧中心残差与整张表的散度二范数放进同一个势能。流量动作只改一条弧，势差动作只改一个列计数器。阶段内允许临时不守恒，逐步压小容差，轮末沿森林修正。在一轮的拉普拉斯矩阵始终与参考矩阵谱可比时给出近线性条件保证，省去显式环流表。第 7 节把下界缩小到实际的散度方向，另需读数范围和谱上界。[两组网格试算](research_polylog_maxflow/evidence/curve_soft_balance.txt)只测一个时刻。

[分离少数守恒条件](research_polylog_maxflow/curve_soft_ports.md)允许一批例外弧任意改权，包括整道割。代价取决于例外弧关联矩阵的秩。动态投影可能是长列，但散度读数仍只需改一行。[浮点检查](research_polylog_maxflow/evidence/curve_soft_ports.txt)核对了两组反复改权的累计误差。

[错开急转的网格](research_polylog_maxflow/curve_soft_turns.md)排除了上述两条全程充分条件的普适性。全一权重的真实中心在固定时间段内，隔逆多对数时间就会有多项式维的谱漂移。仅靠扩大固定代理倍数或增加多对数个例外方向无法解决。[容量参考的两点图](research_polylog_maxflow/curve_soft_scale.md)进一步说明，原抽样规则会以高概率遇到实际散度方向响应过小的状态，错过必要的势差动作。停止沿这条固定参考路线推进。

## 乘积图环流与改权

[两轴环流分解](research_polylog_maxflow/curve_product_frame.md)把稀疏电势表用于带公共点的平面对偶。对外平面图的笛卡尔积，只需组合两根轴的表，就能覆盖整个环流空间，避免按维数连乘损失。允许每条轴边有不同电阻，要求同一条边在其他坐标的副本中电阻一致。包括整面供需的完整三维网格。任意缺边子图仍缺一般保证。

[按行选步](research_polylog_maxflow/curve_frame_execute.md)给出从两张稀疏表到确定性选列与延迟更新的条件算法。即使在环上，改两条边的尺度也能破坏一套固定表的选列保证。[动态组合](research_polylog_maxflow/curve_frame_mix.md)允许每轮多对数条不同例外边反复任意改权，其他边相对代理的漂移须在多对数倍内。没有证明实际中心路径满足这个限制。[乘积图检查](research_polylog_maxflow/evidence/curve_product_frame.txt)和[改权检查](research_polylog_maxflow/evidence/curve_frame_mix.txt)使用小图稠密运算。

[局部环流和点势](research_polylog_maxflow/curve_frame_lifts.md)允许同时任意放大、缩小两批尺度。涨权边用避开其他涨权边的短路，降权边用避开其他降权边的小割，两类见证可以互相经过。长度、大小、重叠与修复代价均为多对数时，两批都能有线性条边。[网格检查](research_polylog_maxflow/evidence/curve_frame_lifts.txt)测试了增量改行和全谱。整道割涨权或整条环降权时，这些见证不存在。

[跨档一次校正](research_polylog_maxflow/curve_frame_bands.md)把一轮内的增量拆到各档收缩图上，轮末沿森林恢复原图守恒与势差。校正矩阵平方为零。可直接验收带符号的校正量，足够大的尺度间距保证通过。整面切开的三维格点图中，跨面边在商图上组成平行束，只需维护两个区间端点极值。[检查](research_polylog_maxflow/evidence/curve_frame_bands.txt)覆盖随机多档图、完整网格和平行束。第 5 节的缺边网格迫使任意低档补偿将归一化最大增量放大 $\Omega(m/G)$，其中 $G$ 为档间尺度比。这只针对固定高档增量，尚未解决实际轨迹上的校正成本。

## 共享游走的全局打包

[游走电路](research_polylog_maxflow/walk_pack.md)允许串接和合并得到的不同路线共用同一条原弧，也允许一条游走反复用边。给定规模 $S$、深度 $d$ 的表示，按实付价格记录各门库存，以 $S\,\mathrm{poly}(d+\log(2+SU))$ 位操作取得该族最优分数打包值的至少 $1/32$。$U$ 是最大整数容量。第 5 节接回残量图和整数舍入，第 6 节有全覆盖小图实现。

还需要在一般残量图上近线性地构造小而浅的游走族，并证明能承载剩余最大流的逆多对数比例。只给出任意一条路不够，覆盖全部简单路的基线又会枚举过多点对。

[按价格补充电路](research_polylog_maxflow/walk_trees.md)只要求最后用全图距离验收就能保证逆对数比例。按当前最短距离设门槛可保证常数比例。两棵最短路树给出通用实现，六张完整及缺边三维网格完成整数流割验收。第 5 节证明只准拼接一条中间弧时，同一张图上可能要线性次重建。

[分层可达性与在线增广](research_polylog_maxflow/walk_labels.md)用固定标号和上跳预算处理任意长的多段路线。动态森林只追加不可变的串接门，允许延迟报告增广量，结束时一次性回填。对给定的低价路径选择器，第 2–5 节给出按实际编辑次数收费的近线性归约。第 7 节证明固定源距的分层图仍可能在稀疏无环图上重建 $\Omega(k\log k)$ 次，其中 $k$ 是支路数，层数固定。需要继续处理旧标号压平后出现的大量短弧。

[单阈值归约](research_polylog_maxflow/walk_gap.md)只要求固定源汇、只删边、一个距离阈值的在线找路。单位容量时所有显式路径的总长度至多 $O(m\log(2+\kappa m))$。一般容量可用动态森林或共享串接表达式。参考实现会重算距离，尚缺快速选择器。

[跨层共享容量](research_polylog_maxflow/walk_slots.md)把跨至少两层的全部割贡献计入流值，只剩相邻层弧的误差。总容量 $M$、残量最大流 $F>0$ 时，预算 $O(\min\{n,M/F\})$ 足以取得逆对数比例。对指定的出边顺序和显式分层，一族简单无环图第一批就需要 $\Omega(m^{3/2})$ 条副本。

[单标号更新](research_polylog_maxflow/walk_height.md)只用一棵动态森林和每点一个整数标号。单位容量时，每隔 $m$ 次过期刷新就重算全图的版本耗时 $\widetilde O(n+m^{3/2})$。第 7 节构造无重边有向图，使该规则要 $\Omega(\sqrt m/\log m)$ 次重算，最坏时间只差对数因子。下一步需要避免单个区域的失效触发整图更新。

[多尺度局部重算](research_polylog_maxflow/walk_regions.md)按过期弧的头点计费，利用不同层级的标号余量限制互相干扰。对同一次执行，可用任意区域及其稳定时段的覆盖代价界定工作。旧全图重算下界的整个图族在这个版本上有近线性保证。第 6 节按出口分组给出先验界，仍缺一般残量图的低成本覆盖。

[连续出口下界](research_polylog_maxflow/walk_waves.md)迫使统一初价的单向显式标号在内部总度至多三的无环图上改写 $\Omega(m^{3/2}/\log m)$ 次，允许任意区域树。[成对起点](research_polylog_maxflow/walk_meet.md)将两侧独立计价，按真正涨价的距离计费，在该图族上得到近线性整数算法。对一般图仍缺少每点受影响范围的总界，先收束这条线。

## 绕行分割和多点修复

[绕行分割](research_polylog_maxflow/pivot.md) 先求绕开一组内部点的最大流，再将这组点暂时合并。残量问题可拆成两个内部点不相交的子问题。展开后的真实最大值是收缩值减去未能修回的失衡量。第 4 节用每块的无序端点对数和对数权重限制递归总规模，仍需控制被拒绝的修复和无法分割的块上的直接求解工作。

[适用范围](research_polylog_maxflow/pivot_examples.md) 第 1 节给出一次不限长度阻断后仍需 $\Omega(m^{3/2})$ 工作的按列合并实例，三个单点分割可在这族图上达到近线性。第 2–4 节分别检查两点失衡、重复使用几乎全部边以及必须同时处理大批中间点的情形。

## 静态消元与批量选择

[批量路径](paper_box_sdd_qp/barrier_batch.md)改用光滑对数障碍，直接求相邻采样点。相对步长为 $\delta$、当前有 $k$ 个变量时，每轮试算越过检测线的未选坐标至多 $O(k\delta^2)$ 个。[静态消元](paper_box_sdd_qp/barrier_reduce.md)把其余坐标的相互作用合并进图线性方程。选中部分仍是同类问题，常数精度的 Schur 补配合迭代校正就够用。

[串联下界](paper_box_sdd_qp/barrier_chain.md)说明只按当前试算越界的坐标扩充集合，可能要多项式轮。这针对一般递归输入，未排除预先选择或其他全局筛选。完整多对数时间仍缺总选择成本的上界。

[共端点筛选](paper_box_sdd_qp/barrier_screen.md)在所有非线性支路共享一个端点时，用带有衰减注入的辅助系统预选远端坐标，绕过顺次选择下界。允许任意连通线性网络，递归后仍满足条件。[有符号扩展](paper_box_sdd_qp/barrier_lift.md)还处理一类对角占优矩阵。同一文档第 3–4 节证明，一般网格子图的终点 Hessian 若直接替换为共端点模型并保持原弧坐标，双侧谱界之比可能至少与路径长度成正比。

[原变量全局筛选](paper_box_sdd_qp/barrier_primal.md)处理二次矩阵经给定正对角缩放后对角占优的目标，包含长路径差分矩阵。第 4 节给出两种求解器按块配合的充分条件，并证明固定分块谱逼近在长度为 $h$ 的两行梯形图上可能损失 $\Omega(h)$。

## 阻尼路径的计数和限制

[温和更换](paper_box_sdd_qp/barrier_retries.md)证明，当本轮加入者的归一化变量 $|w_i|\le1/2$ 时，剩余越界平方和至多降至原来的三分之一。[阻尼路径](research_polylog_maxflow/barrier_damping.md)允许失败后回退，把一次采样中所有不同入选坐标的总数控制在 $O(k\delta^2\log(2+k))$，含误选。[图表示](research_polylog_maxflow/barrier_diagonal.md)说明统一阻尼引入的有中心对角项怎样传给子问题。

同一份[下界证明](research_polylog_maxflow/barrier_damping.md)表明，即使每条边独立选阻尼，只要还靠当前越界来发现下一批边，仍可能要多项式轮。总入选数和重复求解成本需要分开计算。

[改变耦合强度](research_polylog_maxflow/barrier_coupling.md)在原串联例上每轮至少发现一半剩余负载。换成单位系数、无重边、等权星图的另一族递归输入，即使同时改变耦合强度和统一阻尼，按试算位移选边仍需多项式轮。第 6 节用环上的梯度和排除了该锚点直接出现在最大流根路径上的可能。

[根目标上的串联下界](research_polylog_maxflow/barrier_root_chain.md)先证明原静态消元保持非回弧环上的线性项约束，再给出满足根费用规定的多重图。准确锚点、空集启动、保持反射对称的位移选边仍可能需要多项式轮。该结论针对指定的一步，不涵盖跨步预选、提前终止和任意预处理。

## 顶点残差与提前选边

[带符号的谱判据](research_polylog_maxflow/barrier_voltage.md)从预测势的顶点残差直接界定所有边的势差误差。任一通过的尺度都给出逐边安全名单。它保留残差的正负抵消，允许总牛顿误差很大。[分离与限制](research_polylog_maxflow/barrier_voltage_cases.md)给出通过谱检查而单个牛顿误差界失效的图族，小规模网格上两种判据的表现则很接近。

在[根目标的对称长链](research_polylog_maxflow/barrier_root_chain.md)上，先预测源汇两点再用接地上界，可一次预选全部负载且只保留至多 $2h+5$ 条弧。仍缺一般递归输入上以多对数次试探得到足够小选集的保证。

[中心化判据与加权谱隙](research_polylog_maxflow/barrier_centered.md)允许按任意顶点概率分布消去整体电势位移。若第 3 节的加权谱隙有下界 $\mu_0$，一次线性预测可以预选至多 $O(k\delta^2\log^2(2+k)/\mu_0)$ 个坐标。少数容量大或归一化系数大的边可以保留。第 6 节说明长环上即使任意选中心，单靠此预测的全图判据仍可能全部入选。

## 小谱隙区域与跨区电流

[按边分块](research_polylog_maxflow/barrier_patches.md)用分块投影与全图投影的差度量跨区环流。移走整块时在全图上收缩，保留块上的修正空间维数不增加。[局部判据](research_polylog_maxflow/barrier_patch_rules.md)把误差上界转成预选数，解决了上述长环的全选问题。一般图仍可能有很多独立的跨区环路。

[真实终点的重试界](paper_box_sdd_qp/barrier_true_tail.md)将重试次数限制在 $B_M+O((1+M)\log(2+k))$，其中 $B_M$ 只计预选后遗漏的、真实归一化移动大于 $M$ 的弧。[边界路由](research_polylog_maxflow/barrier_boundary.md)在区内响应小且外部负载可留余量摊开时，按各区的最大能量控制这个门槛。

[三维网格](research_polylog_maxflow/barrier_patch_grid.md)比较完整网格、强制分块和两条边连接的立方体。正面结果要求相应的权重或几何条件，尚未覆盖一般缺边网格上的全部采样步。

同一[真实尾部不等式](paper_box_sdd_qp/barrier_true_tail.md)还给出无条件的 $O(1+\delta\sqrt k)$ 次试算上界，允许任意大幅越界。此界仍不足以证明多对数时间。

[非线性链](paper_box_sdd_qp/barrier_fast_chain.md)在满足环约束的一般递归输入上给出 $\Omega(\delta\sqrt k/\log(2+\delta\sqrt k))$ 轮的例子。空集启动且只靠当前位移过线选边时，最坏轮数的上下界只差对数因子。一般图上的预选仍有空间。

## 一般图上的响应区间

[对数障碍的区间证书](research_polylog_maxflow/barrier_reflect.md)给出不依赖共端点的检查方法。12 组网格实验的 7,599 个采样步中，全部通过数值检查，70,356 个远坐标边次均入选，多选两次。实验使用较大步长和稠密求解，不说明一般图的递归成本。

[删除和收缩](research_polylog_maxflow/barrier_ports.md)把一组未知非线性支路的合并影响限制在两次图线性求解决定的区间内。[双侧杠杆筛选](research_polylog_maxflow/barrier_leverage.md)不需预猜异常集合，入选数上界多乘一个有效维数。[三维网格上的分离](research_polylog_maxflow/barrier_grid_gap.md)证明单靠这个杠杆规则会选入线性数量的边，即使同一步的区间证书可以不选任何边。下一步要控制区间无法认证时的剩余工作。

## 随机分段二次障碍的全局路径

[随机流路径](note_random_flow_path/random_curve.md)从已知环流出发，沿一个线性参数变化到可以恢复整数最大流的位置。对总容量 $U$、$P=\lceil\log_2(128(m+1)(U+1))\rceil$，在覆盖事件下，连续抽样的切换次数条件期望为 $O(mP^{3/2})$，包括同一阈值的重复穿越。关键是移除一项不改变它的接触时刻，可以把命中次数改写成同一条路径的能量积分。

[有限精度与动态接口](note_random_flow_path/curve_events.md)把随机位置和查询参数限制在 $O(P)$ 位，并给出按次定位的误差界。每次改变一条边的二次系数后，仍然需要快速找出全图最先违反的约束。[逐段精确检查](note_random_flow_path/checks/test_random_curve.py)与[三维网格实验](note_random_flow_path/evidence/curve_grid.txt)采用慢速实现。总时间目标仍开放。

[切换影响与多步传播](note_random_flow_path/curve_locality.md)把每层分成独立小项后，用电流投影的局部化界控制所有切换的相对影响。按接收边流速加权后，总和的条件期望仍为 $O(mP\log n)$。[三点反例](note_random_flow_path/curve_tail.md)排除了直接忽略小项的方案。待解决的问题是如何合并许多小影响，并低成本更新下一次切换的位置。

[整段切换筛选](research_polylog_maxflow/curve_batches.md)从左端点同时预测所有坐标的可能范围，对已激活项删项时补偿梯度，使当前解不变。连续抽样下，自适应二分树的候选项和节点总数以常数以上概率为 $O(mP^4)$。接受后可在固定投影上联合计算端点，保留小项的累积。第 6 节给出单节点草图。[网格重放](research_polylog_maxflow/evidence/curve_batches.txt)逐次核对区间覆盖。下一步要避免每个节点单独支付全图求解，并处理精度。

[批量有限精度](research_polylog_maxflow/curve_batch_bits.md)只保护固定二分端点的激活状态，每个右端从原始系数重建方程。给出候选数量的离散化、草图误差余量和投影接口。总时间缺口仍在跨节点复用。

[真实变差预算](research_polylog_maxflow/curve_variation.md)对任意不交区间同时计费，允许看完轨迹后划分。在[时间草图](research_polylog_maxflow/curve_time.md)中从空集扩充局部坐标，同一段共用一次固定投影的主子矩阵，逐段新增坐标总数以常数以上概率为 $O(mP^3)$。倍增限制失败试算重复处理的切换数。[网格记录](research_polylog_maxflow/evidence/curve_promote.txt)另列试算块数与草图次数。尚缺低成本的局部矩阵扩充、应用和外部行检查。

[可复用的首次越界查询](research_polylog_maxflow/curve_guard.md)在每个窗口使用同一批预投影，沿真实轨迹同时控制所有自适应查询。监测边界和实际切换分开。窗口的监测坐标数与草图尺寸参数之和可向总变差计费。当前直接实现的预投影总时间仍可能达到二次量级。

[动态投影的区间平方和](research_polylog_maxflow/curve_ranges.md)给出另一条条件归约。同步维护少量加权投影，只需单坐标和编号区间上的加权平方和。用两个端点之间的稀疏系数变化恢复位移，按时间树合并后稀疏刷新各边的间隙。更新、查询次数及接口之外的工作总量为 $m\,\mathrm{poly}(P)$。当前重点是实现这个动态接口。[网格重放](research_polylog_maxflow/evidence/curve_range_grid.txt)只核对数值行为。

[任意在线更新的限制](note_random_flow_path/curve_online.md)表明，即使固定负载，每条弧只允许小幅增加一次曲率，通用接口也足以解在线布尔矩阵向量乘法。该障碍依赖 OMv 猜想。研究重点收窄到由真实参数路径触发的更新，或允许利用未来信息的联合求解。

## 低精度的单弧刷新

[局部二次近似](research_polylog_maxflow/curve_anchor.md)允许偏离精确中心路径，按当前归一化偏移的高次幂随机挑选一条弧刷新。修改和时间推进总计 $O(NP^4)$ 次，终点统一恢复整数流割。证明分别使用最优值的增长和高次幂和的条件期望。四张[单位容量三维网格](research_polylog_maxflow/evidence/curve_anchor_grid.txt)通过稠密模拟验收。还缺能在多对数摊还时间内找出并抽取大偏移坐标的数据结构。

[两端位移](research_polylog_maxflow/curve_chords.md)给出了使用真实二阶导数的版本，把抽样转化为二进区间上的稀疏差估计。在短时间窗口中记录流量与剩余容量之比的对数，长度为 $k$ 的操作区间只需要报告至多 $k/(256P^2)$ 个坐标。参数十分保守。仍需近线性总时间的定位算法。

[从列抽样定位](research_polylog_maxflow/curve_packets.md)给出快速混合的加权图和完整三维盒网格上的稀疏查询，以及在同一基准附近复用的条件。每次抽样只写一行，按行累计的二阶矩控制总工作。[完整网格](research_polylog_maxflow/evidence/curve_packet_grid.txt)只存三个方向的响应表。直接用于区间时需要预先求得左端解。

[双向抽样](research_polylog_maxflow/curve_duplex.md)从每个改写位置向左右两端独立抽路径，省去对每个左端点的完整求解。在一个共同基准可用的窗口里，总成本由操作数和加权改写数控制。权重之和线性。仍需建立一般图的快速基准抽样、有效期与加权改写总界。

[同步维护环流和对偶梯度](research_polylog_maxflow/curve_pair.md)把时间推进改成对偶量缩放。每次刷新只向前作用一个投影列，未选弧的局部导数残差不动。每轮至多 $1024N$ 次刷新，只需多对数轮。第 6 节用输入次数的平方和给历史版本抽样计费，避开双向估计的列权重。仍缺一般图上的历史抽样、跨版本二阶矩和轮内尺度漂移控制。[四张网格](research_polylog_maxflow/evidence/curve_pair_grid.txt)为稠密诊断。

[轮内尺度反例](research_polylog_maxflow/curve_ladder.md)排除了固定时钟下整轮尺度比总为多对数的假设。即使在单位容量三维网格上，每次只改一弧并允许规定的轮末修复，也会有一轮出现多项式倍的变化。相邻两面供需的版本中，许多弧在同一轮受影响。第 6 节的整轮误差分析需要替换。

[当前列抽样与单向校准](research_polylog_maxflow/curve_stream.md)允许一轮内尺度大幅变化。按运行最小值计量截断样本的误差，只有单位回升一倍时才需要额外读一次刚改写弧的单个标量。条件换成按输入当时次数计费的二阶矩，以及这些稀少校准的总成本。快速校准仍待实现。

[可行方向下降](research_polylog_maxflow/curve_frame.md)直接更新真实环流和势差，给出按访问成本抽取联合方向的充分条件。单位网格上的双支路例子排除了显式扫描加全空间谱下界的统一保证。按六组压缩后，该例可直接解到终点。一般缺边网格仍缺低成本的方向选择或压缩方法。

[边界能量与持久化](research_polylog_maxflow/curve_separator.md)通过两个版本的边界势差计算未改写块内部的位移平方和。给定深度和边界大小均为多对数的分解树，可实现两端差的抽样接口，得到这类图的近线性位操作上界。内部允许任意变权。一般图还需压低大边界的处理成本。

[基本环和基本割的联合下降](research_polylog_maxflow/curve_skew.md)利用同一棵树的交叉项相消，把方向选择化为按当前权重控制总伸展。短游走可找到合格方向，动作按归一化绝对变化收费。静态选树和固定树上的操作已有实现方案，三张缺边三维网格完成了流割验收。一般图上还需控制自适应换树及相应查询的总时间。

[直接抽一条弧](research_polylog_maxflow/curve_draw.md)按步幅倒数补偿抽样概率，以条件期望支付下降和全体弧的变化。用动态树和旧时间块读数器即可执行换树，不需要重登记旧路径、计算基本割价格或逐步验收。按曲率分档的最小生成树只剩一项总伸展条件。[立方网格状态反例](research_polylog_maxflow/curve_draw_barrier.md)迫使这种树产生过长的路径，甚至使一步期望目标上升。尚未证明该状态可从初值到达。一般图仍缺沿轨迹的费用界或更好的选树方法。

[双轨道下界](research_polylog_maxflow/curve_draw_rails.md)从直接抽样的实际初态出发。单位网格上，允许在多对数倍内自由改动曲率尺度并任意打破平局，最小生成树仍会迫使大量横档使用长绕路。安全执行需要超线性的累计绝对变化，该抽样过程以高概率碰到总伸展条件失效。此下界依赖每次只用一条基本环改变流量。

[成对换基](research_polylog_maxflow/curve_split.md)允许一对弧同时改流量，只把净流变化沿树路传递。不同弧对可以按各自曲率分流，仍只需一次路径加。旧蛇形网格的坏状态只剩局部动作。一般图尚缺动态总伸展界。

[双通道下界](research_polylog_maxflow/curve_split_rails.md)在单位网格上迫使直接横档的净流改变。局部同增同减与任意分流仍不足以救活上述近似曲率最小生成树。允许一个环同时使用多条树外边的方向仍然开放。

[随机平移的立方体](research_polylog_maxflow/curve_boxes.md)给出多条树外边同时改流的方向。对整面供需的单位网格，若缺边均可短绕、普通弧对的较小曲率尺度彼此在多对数倍内，则每轮期望工作近线性。回弧尺度和同对两弧的尺度比可任意。一般轨迹仍缺普通边的多尺度处理。

[按方向分层](research_polylog_maxflow/curve_aspect.md)在完整网格上允许纵向尺度远大于横向尺度，倍率可随时钟改变。反向查询直接抽取罕见命中的代表坐标，长线段和矩形割面按规范区间维护。仍需方向内部的尺度比有界。

[三轴独立尺度](research_polylog_maxflow/curve_axes.md)进一步允许任意轴先合并，纵向尺度也可最小。按最终分离层抽净流动作，按两坐标的原像抽势差动作。仍假设每一轴内部的成对尺度在多对数倍内。

[同一轴上的分离](research_polylog_maxflow/curve_axes.md)也会出现在完整网格的实际安全终点。源割饱和与内部四边环可让同向尺度相差至少边长的平方。继续推进需允许尺度随位置改变。

[逐截面路由](research_polylog_maxflow/curve_slices.md)把每个轴的一维带权扩散分开处理。相邻点的共同概率质量局部抵消，反向用带符号的矩形割。[补偿抽样和动态换档](research_polylog_maxflow/curve_slices_updates.md)允许同一轴的各个截面独立改变尺度，仍需同一截面内的尺度比为多对数。完整网格的分片条件尚未推广到任意定向和缺边。

[动态替代路](research_polylog_maxflow/curve_detours.md)允许缺边和同一截面内任意昂贵的格边，只要求短路的最小瓶颈在每个截面内可比。换路时冻结已消耗的额度，正向的本边项仍留在实际边上。

[通用环割抽样表](research_polylog_maxflow/curve_catalog.md)在任意图、固定尺度下给出近线性条目数的存在证明。每条记录只依赖一个输入坐标，可覆盖全部残差和逐边多对数倍的尺度偏移。尺度彼此可比时可显式保存方向并支付扫描费用。尚无近线性建表和一般换表算法。

[抽样表验收](research_polylog_maxflow/curve_verify.md)只读最终的稀疏方向和触发记录，检查线性约束、绝对费用、两类方向的交叉误差和最小覆盖量。工作量为表长乘多对数。已在两份网格上核对完整表及四种故障。

[随机端点短环](note_cycle_reduction/curve_bridge.md)在快速混合图上构造单位尺度的环割表。只需在独立均匀端点图上覆盖逆多对数比例的边。固定端点条件下的游走方差同时控制所有环流方向。已有短环分解可给出 $m^{1+o(1)}$ 建表，近线性打包仍需解决。

[反向提取](note_cycle_reduction/curve_bridge_reverse.md)允许显式列为任意实环流。每列至多一次广搜，结合静态扩展图分解，得到独立端点图的部分短环打包、快速混合图的单位尺度建表、一般图剩余 $O(n)$ 边的短环分解之间的双向归约。尚未得到三者的近线性算法。

[同一输入的双侧投影](research_polylog_maxflow/curve_joint.md)用静态正交投影绕开显式列。每次只按本弧读数抽输入，同时更新流量与梯度。任何时间段的净输入可由两端差还原，按二进区间合并即可支付反复触发。给出快速混合图上每弧相对各自代理漂移受限时的近线性算法。[慢方向修正](research_polylog_maxflow/curve_joint_slow.md)允许多对数个任意慢的非平凡方向。大幅漂移与一般图稀疏投影尚未解决。

[抽样换档](research_polylog_maxflow/curve_pivot.md)把代理偏差加入中心势，允许单弧在轮内跨任意多档。换档只改一个二次项及线性项，只需近似读数。第 4–6 节证明一般图的区间输出长度和换档计数。还要按这个预算实际定位变化。

[壳层能量与远处电流](note_far_field_lower_bound/curve_far.md)允许相接区域之间有任意高秩的耦合。每个壳层只需扣去少量慢方向，就能把远处输入在本区域产生的电流压到少量方向。两组电导之间做线性插值时，所需维数至多是两端之和。平行长通道组成的单位三维网格仍会使固定立方体分区失效。

[按改动位置重建逆矩阵](note_far_field_lower_bound/curve_far_batch.md)只在本批触及的空间树上更新。相接但均远离改动的两个区域保留旧表，只记录它们之间的低秩变化。版本依赖按二进区间控制。[统一接地](note_far_field_lower_bound/curve_far_ground.md)给出一个独立推论。在完整三维网格上，只要任一时刻的正电导比为多对数，近线性预处理后可按多对数摊还代价改权、按多对数代价查高精度有效电阻。有限位算法是待复核草稿，程序只核对分项恒等式。一般最大流轨迹能否满足条件尚不清楚。

[任意分区的限制](note_far_field_lower_bound/curve_far_ports.md)给出最大度三的三维单位网格子图。只看少量测量边之间的微弱电流，就能恢复任意二进制矩阵。即使读完整张图后再选分区，深度、近邻数、分支数、叶大小和高精度远场秩也无法同时保持多对数。固定两层拓扑、只在竖边上选两种电阻也足够。

[改权后抽样电流](note_far_field_lower_bound/curve_far_sample.md)在这两族图上都能用。抽去少量公共树边后，要求基本环在其余树边上的绝对流量矩阵经电阻缩放后收缩。公共边用一个谱在 $[4/5,1]$ 内的小矩阵处理。每次改权代价多对数，定位大电流的代价还随输入能量除以误差平方增长。尚未解决一般图的分解及换档区间的左端读数。

[单批修复生成树](paper_tree_repair/curve_tree_repair.md)允许任意改写 $k$ 条边的长度和容量。只换出至多 $k$ 条树边，以多对数损失控制新总伸展。对独立于预处理随机数的一批改写，近线性建表后只需 $\widetilde O(1+k)$ 工作。自适应查询花 $\widetilde O(1+k^2)$。第 6–7 节还能从当前伸展代价自动选择临时换边，每步都可换不同的树。第 8 节在完整三维单位网格上证明，单靠状态安全性无法保证附近有好树。实际轨迹还需单独分析。

[换档列与边界消元](research_polylog_maxflow/curve_pivot_blocks.md)允许大叶块，只在某条弧首次换档时新建一列。块内的校正按实际输出能量收费，允许跨块同时换档。需要叶块的固定投影可快速应用、每轮每块换档编号数和块间边界为多对数。

[跨换档的局部平衡](research_polylog_maxflow/curve_pivot_sweep.md)沿用点势，以二次能量支付所有监测行的恢复。单位三维网格子图上，统一相对割误差推逐弧读数误差可能损失 $\Omega(m^{1/3})$，即使检查所有割。保留能量计费，放弃只靠这一证书验收。

[一套电导的对数拥塞界](note_single_conductance/curve_balance.md)把加权电流局部化和 Brouwer 不动点结合，给出任意正容量下单套电导的 $4\ln n$ 竞争比存在性，电阻乘子总和至多 $4m$。允许容许宽度依赖加权中心。仍缺快速选权与沿轨迹维护。

[固定权重的短中心路径](note_single_conductance/curve_balance_path.md)证明存在一套总量至多 $2N$ 的对数障碍权重，整条路径可分为 $O(P^2)$ 个预定区间，每条弧两侧在区间内都只变化常数倍。给出短的权重证书和用静态拉普拉斯求解验收的方法。如何快速找到这样的权重仍然开放。

[按投影不变的弧组压缩](note_single_conductance/curve_balance_fold.md)给出一个直接的图结构参数 $k$。能把盒环流压成 $k$ 个变量，按组大小一次分配固定权重，时钟区间数为 $O(P\sqrt k)$。最小精确分组可用 $O(1+k^2)$ 次静态投影发现。第 6 节另用组内曲率加权的残差验收近似分组。通流网格上精确分组随截面增长的一族实例仍可用六组验收。一般图的精确组数可达线性，近似分组如何选取仍未解。

[原图上的流和割分组](research_polylog_maxflow/flow_cut_groups.md)用两个整数矩阵的秩和一列从属关系验收容量平均。最粗分组用 $k+1$ 次静态投影自动发现，允许漏边。分组还把割映成代价不增的分数割。

[守恒修正的最小维数](research_polylog_maxflow/flow_cut_lift.md)允许组内流量不同。两个秩之和减去组数，恰好是还原全部线性可达组总量时，相对组平均所需的最少修正维数。相同数量的静态投影够构造最小能量还原。两轨格图上能从线性多组降到两组一次投影。但另一族全弧可通流的单位格图上，即使上界准确、修正只有一维，最小能量解仍有线性多条负流量弧。停止只压线性维数，后续要处理有向盒约束。

[有向盒与自动选势差](research_polylog_maxflow/flow_box_angle.md)把越界量分解成环流与势差，梯度过小时把一条势差对应的守恒等式加入以后的盒投影。若所有符合目标流量条件的盒外法向量都满足第 1 节的低维逼近界，未知空间维数为 $d_K$，只需保留 $O(d_K\log M)$ 条等式。一般图的 $d_K$ 可达多项式级。第 6 节给出同一族不同长度的串联图只需自动选一条等式的证明。下一步区分实际同时越界与逐块最坏的方向。

[整串有向割](paper_order_scan/flow_order.md)证明到守恒盒的距离等于所有顶点次序中最强的前缀割约束给出的距离。给定一个次序，一次近线性扫描就能同时满足这串单侧约束，修正范数至多为该次序最优值的两倍，并给出点势证书。一般图还要快速找出能保住逆多对数比例距离的次序。

[带费用的整串割](paper_order_scan/flow_order_cost.md)按最大余缺分阶段提价，再逆序删减。带容量区间覆盖可按区间端点数近线性地给出整数原对偶解，费用比至多 $2+2/k$，时间对参数 $k$ 线性。由此每轮能保留已有点势，对给定次序拿到常数比例的最优对偶增益，允许小的格距误差。若能在一般图近线性找出保留 $1/\rho$ 比例的次序，可用 $O(\rho\log M)$ 轮恢复整数最小费用流。当前用盒内和边界两档电导提出次序，尚无一般保证。

[弧费用在多个割之间的分摊](paper_order_scan/flow_order_share.md)给出任意割族的精确分摊公式。给一个预测点势，可一次重选所有层间距，收益至少达到沿该方向的最佳非负线搜索值。对树的全部子树割及补集可在近线性时间取得放松问题的逆对数比例。单位三维网格上，正反广搜和两档电导首轮共同只能保留 $O(1/m)$ 比例。先沿最短路试送一单位再定序，在这族图上取回 $1-O(1/m)$ 比例，一般图上仍缺快速发现好割族的保证。

[共用入弧预算的最大点势](research_polylog_maxflow/flow_march.md)对有容量、带初始费用的入弧使用快速行进法。每弧两个折点，前向求最大标签和割的次序，反向给出有严格舍入误差界的预算分离。若已知能逼近一份好预算的 $k$ 维空间，精确最大流只需 $O(k^2\log M)$ 次扫描。自动发现方向的版本尚无维数保证。整面单位网格上另测逐点乘权，一张图的 100 个反向向量在小扰动下仍全部独立。停止沿这批向量追求全图低秩。

[两轨格图的分离](paper_order_scan/flow_order_strip.md)说明上述选势差算法在固定电导和精确对称下，实际遇到的慢方向也可能需要近线性多次操作才能处理完。该例是每条弧都能通流的有向无环单位格图。有向广搜定序后，一次前缀扫描就能恢复精确流。停止沿单列势差继续尝试统一维数界。

[线性点势与成对调权](note_single_conductance/curve_balance_ray.md)让混向细分的每条链单独抵消，包含急转网格。对一般盒环流，精确线性势要求最优面上所有未固定坐标能同时取半容量。允许多项式权重时，唯一最优的单位容量实例中，构造这类权重已足以读出最优解。先停止追求精确线性势。

[整条路径的速度稳定性](note_single_conductance/curve_balance_stability.md)给一般正变量等式约束下的逐时界。两组固定权重的平方根欧氏距离若为多对数，最大相对速度只损失多对数因子。还给出用同一静态矩阵验收整段仿射预测势的充分条件。草稿均待独立复核。

[独立端点的两条新边闭环](research_polylog_maxflow/curve_forest_pack.md)给出一个可达到的上界。先用半数边固定森林，再用至多两条新边闭环，最优期望环数是 $\Theta(n^{2/3}d^{4/3})$，其中 $n$ 为标签数，$d=m/n=\lceil\log_2(n+2)\rceil^2$。允许每个中心同时服务不同树枝就可达到。要在这一模型中取得目标覆盖率，每环允许的新边数至少须为 $\Omega(\log n/\log\log n)$。

[逐步公开端点](research_polylog_maxflow/curve_prefix_pack.md)把 $q=2^h$ 条新边拼成闭合候选，$q$ 为多对数时，近线性时间可在期望下覆盖 $m/(n^{1/(h+2)}\,\mathrm{polylog}(n))$ 条边。若每批结束后各记录的外端簇号在各自组内仍条件独立均匀，簇内位置未公开，二元拼接的上界在多对数因子内匹配，允许不等分和长短路径搭配。该模型要达到目标覆盖率，一次拼接的条数上限至少须为 $\Omega(\log n/\log\log n)$。利用端点相关性的策略仍开放。

[联合选择两次配对](research_polylog_maxflow/curve_correlated.md)按两段路径的组合数抽样，删除冲突时不展开笛卡尔积。单点簇、候选长 $2\cdot4^j$、$j\to\infty$ 且 $j=o(\log d)$ 时，近线性期望时间内覆盖下界为 $d^{3j+2-o(j)}$，超过同长度逐批独立二元拼接的 $d^{2j+2+o(j)}$ 上界。这里 $d=\lceil\log_2(n+2)\rceil^2$。该结果只比较指定簇和信息条件，整体仍缺逆多对数覆盖。

[提前读取窗口](research_polylog_maxflow/curve_lookahead.md)允许复制记录、内部端点提前公开和外端相关。若在提前固定几层时仍有一个外端的目标位难以猜中，且外端重用量为多对数，依然达不到所需覆盖。它没有排除用全部编号协调配对。

[全编号分层闭环](research_polylog_maxflow/curve_layered.md)给出一个直接打包目标。在 $k=\Theta(\log n/\log\log n)$ 个有序边层中，高概率有 $(1+o(1))n$ 个闭迹，仅 $o(n)$ 个与其他候选共边。线性空间的显式定位能保住 $(1-o(1))kn$ 条边，时间仍为期望 $O(m+n^{3/2})$。

[单向摘要](research_polylog_maxflow/curve_layered_messages.md)和[双向交互](research_polylog_maxflow/curve_layered_dialogue.md)检查定位瓶颈。若按至多 $\sqrt n$ 个起点分批，各批不能免费共享私有查询结果，则即使允许多轮交互，找回逆多对数比例的此类候选也需要 $n^{3/2-o(1)}$ 位。全图一次计算、跨批联合访问和其他层序不受这一结论限制。

[全图共享路径表](research_polylog_maxflow/curve_sieve.md)将层数放宽到 $k=\Theta(g\log n/\log\log n)$，其中 $g$ 趋于无穷且 $g=o(\log\log n)$。用期望 $m\,n^{O(1/\log g)}\mathrm{polylog}(n)$ 时间高概率保住 $\Omega(nk)$ 条边。第 4 节给出匹配到多对数因子的表宽下界，适用于预先固定二叉树、子表只读各自输入且逐条列出所用路径的模型。第 5 节将限制推广到按需拼接少量片段的表示。跨区间协调和一次查询拼接许多片段的算法仍有空间。

[指定点对的边不交路由](research_polylog_maxflow/curve_requests.md)把同一时间界扩展到独立有向端点图上任意预先固定的置换。先混合真实需求和补充请求，按总负载筛选后才分回各需求，再用冲突撤回选出每对各一条路径。高概率全部接通，路径长至多 $k+1$，每条原边至多用一次。第 6 节给出包含预选原边的短环打包，仍需压低中间表的枚举成本。

[终点信息量与重放](research_polylog_maxflow/curve_replay.md)允许中间层之间任意协调。若最终小表只允许每路拼 $o(\log n/\log\log n)$ 个片段，要接收常数比例的随机请求，构造时每条接收路径平均须获知接近一个终点编号的信息。只传入选者的终点和位图即可达到。完整编号可以直接读取，此界没有排除近线性算法。

[分组找短环](research_polylog_maxflow/curve_block_stream.md)把环长放宽到 $O(\log^2 n)$，每层只用两倍标签数的边。按第一段低位从两端分别枚举，每次只存一组，空间 $O(m)$，时间 $m\,n^{(1+o(1))/\log\log n}$，对数以二为底。以 $1-n^{-1+o(1)}$ 概率打包 $\Omega(n)$ 条原边。第 4 节通过六条相连候选控制固定顺序贪心，第 6 节解释为什么累计列出的路径仍然太多。

[随读入更新的森林](research_polylog_maxflow/curve_chrono.md)允许重连和少量冗余边。若每个跨前缀的输出环只能使用当时仍保留的旧边，即使各前缀比森林多出 $n^{0.99}$ 条边，也无法在多对数环长下取得逆多对数期望覆盖。还允许根据全部第一端预排序。

[自适应选择下一条边的起点](research_polylog_maxflow/curve_predict.md)也受上述覆盖限制。每个新终点揭晓前，用两种时间窗口和唯一接续关系预测短闭合可能命中的点。允许读取旧记录作为决策依据。若已离开可用图的边能重新参加未来闭环，证明失效，第 6 节给出一条这样的二边环。

[两组固定连线上的在线选路](research_polylog_maxflow/curve_router.md)给出一次建表后可自适应选点对的构造。完整边不交表上，任意在线部分置换的原边拥塞至多 $17\lceil\log_2 n\rceil+1$，每删一条原边至多增加 $8\lceil\log_2 n\rceil$ 的累计拒绝预算。逐位选择中转点，在线操作为确定性多对数时间。允许放弃受损的旧路。建表仍用指定点对算法，时间未达到近线性。

[平均出度为二的随机层](research_polylog_maxflow/curve_overlay.md)把建表推广到快速混合无向图。每轮让一条指定连接以常数概率接通，再用独立轮补齐。对任意固定正整数 $C$，在原密度的独立端点图上可用 $m n^{(1+o(1))/(C\log_2\log_2 n)}$ 时间、多对数倍线性空间取得逆多对数覆盖。此处输出无向短环，环长和覆盖率的对数次数依赖 $C$。仍须消去枚举组数的超多对数因子。

[共享着色和顶点集合](research_polylog_maxflow/curve_palette.md)允许看全图后向所有局部路径表发一份公共指令。在接近最短的固定层序上，近线性表恢复逆多对数比例闭迹，每条约需一个顶点编号的信息。第 7 节只给每层的参与顶点集合，不给边号，以逐层唯一匹配恢复 $\Theta(n/\log n)$ 条闭迹。集合的存在性证明先用了已知闭迹，直接找到这些集合仍然开放。

[带噪顶点集合](research_polylog_maxflow/curve_signal.md)把相邻分岔隔开 $L$ 层。给定每个位置一次条件独立读数，真、假位置取一概率为 $\alpha>\beta$。用二进相对熵计，固定参数下 $LD(\alpha\|\beta)>1$ 时短窗口可以近线性地恢复几乎全部候选，$<1$ 时局部表达不到这一恢复量。读数仍是额外输入。

[原图上的随机符号估计](research_polylog_maxflow/curve_probes.md)检查一种生成读数的尝试。若每个起点只能在前看窗口读取整圈路径矩阵的多对数份随机符号乘积并沿一条路走，期望至多找回 $n^{1/2+o(1)}$ 条一圈闭迹。允许跨层共享并公开探针向量。限制没有覆盖读取乘积的中间结果或全图联合决定。

[全图标量恢复](research_polylog_maxflow/curve_hessian.md)给出方向 A 的一个充分条件。若能近线性构造一个与闭迹多项式有足够相关性的算术电路，用多对数次混合二阶导数的向量积，即可批量找回并打包逆多对数比例的原边。第 5 节把信号要求写成稀疏行列式的均方逼近目标。目前保证信号的半程建表仍需 $O(n^{3/2}\,\mathrm{polylog}(n))$ 时间。

[端点秩下界](research_polylog_maxflow/curve_endpoint_rank.md)允许看完全图再给每个端点配向量。若每条路径的系数仅取首尾向量的内积，达到上述信号规格需要至少 $n^{1/6}/\mathrm{polylog}(n)$ 维，限制系数位宽时提高到 $n^{1/4}/\mathrm{polylog}(n)$。允许系数依赖路径中间的边时，这个论证不再适用。

[区间谱估计](research_polylog_maxflow/curve_interval_norm.md)把任意连续 $\ell$ 个独立二出边层的路径条数矩阵减去实际列均值，谱范数同时至多 $2^{\ell/2}\mathrm{polylog}(n)$。[区间秩下界](research_polylog_maxflow/curve_interval_rank.md)据此允许在中点任意配对。若在连续 $\ell$ 层只原样传播向量，区间前后可依全图选择向量作内积，那么达到信号规格需要至少 $2^{\ell/3}/\mathrm{polylog}(n)$ 维。因此多对数维下每隔 $O(\log\log n)$ 层就要利用一次中间信息。

[稀疏位置标记](research_polylog_maxflow/curve_marks.md)给出已知见证时相同量级的介入间距，只需在相应边界给出顶点集合。给定每条目标闭迹每隔 $O(\log\log n)$ 层至少一次的标记，允许平均每条 $O(\log\log n)$ 个定向误报，还可叠加满足短岔路联合概率界的相关背景噪声。寻找这些标记的近线性算法仍然缺失。

[无提示交替标记](research_polylog_maxflow/curve_stagger.md)把两种密度的顶点集合交替放在固定边界上，从原图直接生成候选。$a=\lceil\log_2 n\rceil$，$a\le k\le a^2/8$。用 $O(m+nkG)$ 时间、$O(m)$ 空间，高概率打包长度至多 $k$ 的有向简单环，覆盖 $\Omega(nG/W)$ 条原边，其中 $1\le G\le W$，$W$ 的精确取值见文首。取 $k=\lfloor 6a/5\rfloor$，单组在线性时间覆盖 $\Omega(n^{3/5}\log n)$。即使把 $k$ 取到上限，$W$ 仍超过多对数。

[有符号局部特征](research_polylog_maxflow/curve_feature.md)允许每个区间给出任意局部子空间，读完全图后再选组合系数。只要所有拼接项均计入平方和，得到的有效闭迹数仍受上述 $W$ 限制，差多对数因子。第 4–5 节允许向各区间传入全图消息及子空间投影误差。仍须研究能在计算子空间时利用区间外数据的办法。

[共享候选终点](research_polylog_maxflow/curve_switch.md)允许建表前联合读取几乎全部数据。指定层的每条边有两个候选终点，整层只藏一位。层数为 $\lfloor\log_2 n\rfloor$，两侧均分 $b$ 个开关，各侧只读自己实际选择时，要保住逆多对数比例，交给拼接的半程表宽度为 $n2^{b/2}$，差多对数因子。联合枚举能比逐设置重算省约 $2^{b/2}$ 倍半路径搜索量，预处理仍贵。

[不平衡树与稀疏开关](research_polylog_maxflow/curve_switch_tree.md)把必要条件推广到多对数层数。每隔 $\lfloor a/(\log_2 a)^5\rfloor$ 层才留一个共同选择位，$a=\lfloor\log_2 n\rfloor$，其余全部公开，仍能迫使预先确定的区间树使用超多对数倍线性宽度。第 7 节允许额外比特询问和逐候选改变树形。实际开关直接参与所有区间的计算时不受此限制。

[沿有向路径打包](research_polylog_maxflow/curve_corridor.md)在独立端点图上直接建路径，按组对分桶，在较少出现的区间端点限制高位，再用独立的边批次替换已使用的路径。草稿给出 $O(m)$ 时间和空间，高概率输出点不交有向简单环，覆盖 $\Omega(n)$ 条原边。环长为 $2^{2\sqrt{\log_2 n}+O(1)}$，**仍未达到方向 A 的多对数长度**。第 5 节限制局部后继交换，第 6 节给出特定完整表期望预算下相差多对数因子的长度下界。

[随机双出现序列](research_polylog_maxflow/curve_chord_switch.md)把方向 A 变为给每条随机弦选三种接续之一，只需让期望闭迹数达到 $N/\mathrm{polylog}(N)$。这等价于在弦相交矩阵中选主子矩阵并改对角，使二元零空间维数足够大。完全离线最优值的期望为 $\Theta(N/\log N)$。每步自选位置询问其配偶、只允许 $W$ 条已知弦暂缓决定时，期望至多 $O(\sqrt{N(W+1)})$ 条，分段构造只差对数因子，但大 $W$ 时仍缺近线性算法。

[批量缩短旧环](research_polylog_maxflow/curve_ring_batch.md)研究给 $k$ 个长 $L$ 的点不交旧环加 $dn$ 条独立随机边，$n=kL$。在文中的长度和密度范围内，只用所选旧环的顶点，要让环数增加且所有环都缩短，需要一起处理 $\Theta(k\log n/(dL))$ 个旧环。达到该规模可同时分组，输出点不交、长度至多一半的新环，保留常数比例覆盖。第 2 节另证随机接续的多环分量门槛，第 4 节接入路径构造。反复广搜的成本仍然过高。

[圆周上的分批游走](research_polylog_maxflow/curve_circle_walk.md)直接处理固定圆周加随机完美匹配。对任意固定 $\epsilon>0$，草稿给出 $O_\epsilon(J^{1+\epsilon})$ 时间，在 $2J$ 点上高概率选出 $\Omega_\epsilon(J/\log J)$ 个点不交、长度 $\Theta_\epsilon(\log J)$ 的简单环。第 7 节把旧环每组反复广搜降到 $O_\epsilon(t^{1+\epsilon})$。第 8 节只用 $48n$ 条独立端点边，保留 $\Omega(n)$ 覆盖。取增长的分层深度，可同时得到多对数长度和 $n^{1+o(1)}$ 时间，仍有超多对数的枚举成本。

[按中点置换入槽](research_polylog_maxflow/curve_fold.md)给常度、常谱隙无向图建立共享游走表。对 $n=2^a$ 个点，期望 $n\,\mathrm{polylog}(n)$ 建表时间，可为自适应部分置换每对返回 $O(\sqrt a)$ 个引用，并可不展开回算净流和总用量。实际长度和负载上界仍为 $2^{2\sqrt a+O(\log a)}$。第 7 节回到圆周和独立端点图。第 8 节在平衡分组、桶内独立均匀置换和逐层会合下，证明即使改变留点比例和置换份数，完整游走的最大实际负载仍至少 $2^{2\sqrt a-O(\log a)}$，包括给预留边找回程。该下界不涵盖擦圈后的路径。

[跨记录提取短环](research_polylog_maxflow/curve_seam.md)可以从任意长的共享游走取出小的非树边集合，再任意配两段并经森林连接。给定近线性个多对数大小的集合，可在近线性时间用长度至多 $2L$ 的边不交环击中这类所有长至多 $L$ 的环，$L$ 为多对数。第 4 节证明若建表时每条新边仍有一个端点独立均匀，最多期望得到 $n^{2/3}\mathrm{polylog}(n)$ 个边不交环。读完全图再建表时的覆盖仍待证明。

[端点未公开部分的影响](research_polylog_maxflow/curve_suffix.md)允许先看所有第一端再选森林和记录。若给定公开部分后各第二端仍独立，单点概率至多 $1/D$，两段模型最多期望得到 $n D^{-1/3}\mathrm{polylog}(n)$ 个边不交环。第 3 节给出差多对数因子的构造，第 4 节在 $D\ge n^{3/4}$ 时只需近线性时间。多对数 $D$ 时仍缺近线性同色连树算法。第 5 节另给出建表前额外信息量的上下界。

[同色连树](research_polylog_maxflow/curve_monochrome.md)先在每色内生成独立随机边，再自选组员和父点。给定快速混合无向图，$G$ 种等大颜色，$h=O(\log\log n)$ 次拼接，期望时间 $O(m+n G^{1/(h+1)}\mathrm{polylog}(n))$，输出路径长度和点负载均为多对数。第 5 节接回独立端点图，第 6 节在逐批保留端点独立性的模型中给出相差多对数的限制。$\log G=O((\log\log n)^2)$ 可近线性连树，目标覆盖所需的 $G=n/\mathrm{polylog}(n)$ 仍超出范围。

[同色连树只用一份中间图](research_polylog_maxflow/curve_reuse.md)让所有轮次共用中间边，只更换首尾两层。原密度内即可直接生成同色独立虚边，最终首末边独占，中间边重用至多多对数次。第 6 节接回方向 A，工作空间 $O(m)$，用时 $O(mW)$。多对数 $D$ 时仍有 $W=2^{\Theta(\log n/\log\log n)}$ 个组需要展开。已省去原始样本中的这个因子，仍缺批量定位有用路径的方法。

[末层的隐藏位](research_polylog_maxflow/curve_midpoint_bits.md)允许读完所有中间层，只藏末边颜色最高的 $v$ 位。为接通常数比例的同色路径，若不提前通信，须保留 $\Theta(N\min(2^v,U))$ 个首边和会合点的组合，$U$ 是半程表每点平均行数。第 4–5 节给出提前通信量的上下界。读完高位才定位的算法不受这项限制。

[可更改的平衡请求](research_polylog_maxflow/curve_color_routes.md)在独立端点有向图上共用中间层。每点可以请求从指定颜色来的路径，每色请求数至多为色类大小。一张好表同时适用于所有合法请求子集，逐次撤销或替换时最多重写 $O(\log N)$ 条旧路。预给目标色低位、留至多 $\log_2 U$ 位待定时，更新只需多对数时间。原密度可以容纳全部试验，首次建表仍有 $W=2^{\Theta(\log N/\log\log N)}$ 因子。第 6 节接回方向 A。

[半程负载和全量列表](research_polylog_maxflow/curve_frontier.md)用路径重数的高阶矩和从中点反向展开，证明每个点对每种请求色的完整列表同时只有多对数条。可以取消逐项截断，把整张表的失败率降到任意固定逆多项式。剩余成本在于找到这些稀少的配对。

[首尾分别计算](research_polylog_maxflow/curve_separated.md)只把两端各自的高位字隐藏，取值数为 $V\le U^2$。给每条边公开随机相位，对中心化路径和保持常数相关性，两侧分别计算再做内积需要 $\Theta(NV)$ 项。允许动态键查表，联合计算只需期望 $O(NU)$ 条半程记录。这项秩界不能排除更快的联合算法。

[内部边的全量负载](research_polylog_maxflow/curve_edge_load.md)回到每层独立均匀抽边。即使不筛候选，每个真实编号也同时仅在多对数条完整候选中出现。事后任改一条边，改动的完整候选和打包维护量均为多对数。更新全部开放表仍需 $\widetilde O(W)$。第 6 节还给出预定位置独立重抽的长期保证。

[预测中间编号的一位](research_polylog_maxflow/curve_one_bit.md)直接定位上述分层闭迹。只要每个首编号输出一位，平均猜中隐藏闭迹的中间编号落在哪一半的概率比随机高逆多对数，即可用多对数次整图重抽找回足够多的完整闭迹。预测误差允许任意相关。对该候选族，找环也能反过来预测。第 7 节排除缺少整层交互的线性统计量。第 8 节的常数优势基线仍需 $\widetilde O(NW)$，缺近线性弱预测器。

[开放区间谱估计](research_polylog_maxflow/curve_open_spectrum.md)在近线性时间内给每个对齐区间的每个低位类构造一个秩一近似。用两端各 $w$ 层的路径数即可，谱误差至多为平均行和的平方根乘多对数。即使允许保留块大小除以多对数个方向，也有平方根量级的误差下界。

[弱预测的分批成本](research_polylog_maxflow/curve_bit_batches.md)只把一个分界点的两列标签分给两侧。若批内可任意交互，批间不能复用通信，最多每批 $B$ 个首编号，在第一个基础段边界达到逆多对数预测优势的总通信位数为 $N\min(W,1+N/B)$，差多对数。第 7 节允许共用上面的全部秩一因子和第一段终点以外的整张图，也不足以弱预测。全图联合读取原始标签仍开放。

[多层开关联合建表](research_polylog_maxflow/curve_many_switches.md)给 $R$ 种整层选择同时求短环打包，开关位置任意。高度 $h=\log_2\log_2 N+\log_2\log_2\log_2 N-O(1)$，$1\le R\le 2^{\lceil(\log_2 N)/h\rceil}$ 时，期望总时间 $\widetilde O(N(NR)^{1/(h+1)})$。第 4 节给出区间独立列具体路径时的匹配下界。上限处每版平均近线性，各版之间允许共用编号。单图时间仍未达标。

[终点重复检测](research_polylog_maxflow/curve_row_weight.md)在普通随机二出边图上只问每个根展开 $d$ 层后有没有重复终点，$d4^d=\Theta(n)$。只需区分全异和恰有一对相同，容许平均 $O(n/d^2)$ 个错误，常数见正文。用 $1+6(d-1)$ 次非自适应查询和近线性额外时间，可在单图上打包长度至多 $2d$ 的简单环，期望覆盖 $\Omega(n)$ 条原边。二元矩阵乘积的行重模四也足够。仍缺近线性计算这些位的算法。第 6 节限制单根摘要，第 7 节给出全图稀疏二次型。

[末层双向探测](research_polylog_maxflow/curve_slot_probes.md)允许所有根一起解码行重。将末层相等槽对按序记为三角矩阵，一次探测同时返回它和转置乘同一向量的结果。任意联合解码需要且只需 $\tfrac12\log_2(nd)+O(1)$ 次预先选定的探测。即使允许联合使用全部坐标，二元域仿射解码也需要 $\Omega(n/2^d)$ 次。末层分组能近线性重建，计算所有根的答案仍花 $O(n2^d)$。

[共享前缀的配对索引](research_polylog_maxflow/curve_pair_index.md)从末槽对直接定位共同起点，复原两条路并验收。前缀固定，$R$ 份末层的建表与查询期望总时间为 $\widetilde O(n2^d\sqrt R+nR)$。两侧任意重叠分组、允许误报、完整扫描键与记录的模型下匹配到多对数。第 5 节处理部分提前停止。单份时间仍有 $2^d$ 因子。

## 按列分割与合并

[分配归约和全树计费](research_polylog_maxflow/hall_split.md) 将一次最大流化成一次带容量的分配。先把右侧未用的额度移到边界，再交给左侧。第 4–5 节用点序给出全树修复轮数上界，固定顺序可在求解前算出参数。

[正例与限制](research_polylog_maxflow/hall_limits.md) 第 1 节给出旧版逐轮扫描需 $\Omega(m^{3/2})$、新版达到近线性的图族。第 2 节的两张图右表相同，左侧要求相反的选择。一次不限长度的阻断可以解决两图的根合并。第 3 节还给出任何点序下计费参数都至少为线性的图族。一般图上仍需控制阻断后的剩余修复工作。

## 按流量上界收缩多个区域

[阈值扫描](research_polylog_maxflow/budget_shore.md) 为每个点一次算出允许的最大流量预算。不同区域可以使用不同上限，即使全部入口不能同时送满，也可替换成一个限流点。发现、替换、整数恢复各用 $O((m+n)\log(2+m+n))$ 工作，余图求解另计。

[适用范围](research_polylog_maxflow/budget_examples.md) 第 2 节给出旧版两端都不能收缩且需 $\Omega(m^{3/2})$ 次标号改写的图族，新版在该族上达到近线性。第 3–4 节展示一条额外弧使严格阈值收缩失效，以及利用总量舍入仍能直接求解的情形。一般图的收缩比例和初始流缺口仍无统一保证。

## 局部更新和端点收缩

[跨阶段维护](research_polylog_maxflow/local_reversal.md) 用入弧堆维护最短路树，从汇点按需取弧阻断。总工作为 $O((m+n+P+Z)\log(2+m+n))$，其中 $P$ 计实际送流的残量份数，$Z$ 计标号增加的点及其出度。即使不同块的首次撤流距离彼此不同，也能在共享稠密入口、每块只有常数个单位入口的图族上达到近线性。

[端点收缩](research_polylog_maxflow/shore.md) 用一次多源阻断寻找能接收全部入弧容量的汇侧区域，并在反图对源侧再做一次。第 3 节给出显式维护距离的 $\Omega(m^{3/2})$ 慢例，第 4 节证明先收缩可在这族图上达到近线性。一般图上仍须控制收缩后 $P+Z$ 或减少逐点更新。

## 单次分割与容量缩放

[精确合并](research_polylog_maxflow/scale_merge.md) 只求两侧各一个最大流。原图最优值等于跨弧共同用量加未匹配端点的残量最大流。可以复用逐位翻倍后的父流，并在同一距离窗口内阻断多种长度的路。容量介于 $C/2$ 和 $C$ 的两入两出图只需在根做每位至多八轮，覆盖下节割表反例的这一特例。

[随机平分的限制](research_polylog_maxflow/scale_limits.md) 给出单位容量有向无环图。即使源汇间有 $k$ 条内部点不相交的路径，随机切分后双向紧阻断的逐轮全扫实现仍以至少 $1-2^{1-k}$ 的概率花费 $\Omega(m^{3/2})$。同一族原图上，一次不限长度的阻断可直接完成。

[按批次撤流](research_polylog_maxflow/reversal.md) 让同轮产生的反向余量共用一张副本图，证明了距离严格增长和基于净输入的工作界。它能合并长段撤流。多次切换方向的图族仍可使固定选路、全图同步的版本在 M49 的四分之一流量目标上耗费 $\Omega(m^{3/2})$。

## 边界割表与整数流恢复

[确定性求解器](research_polylog_maxflow/cut_factors.md) 在原容量图上合并局部割表，用端口交换增广，最后逐层还原整数流和等值割。给定删去 $k$ 条额外弧后的宽度 $w$ 消元序，时间为 $2^{O(w)}(n+m+(k+1)^2)$ 乘多对数因子。[交叉弧反例](research_polylog_maxflow/wide_guards.md) 整族有宽度四的消元序。一般图上未控制剩余交换图的规模。

[批量端口交换](research_polylog_maxflow/cut_batches.md) 将剩余部分归约到普通有向图的可行流近似。子图按端口对建弧，每批用剩余割容量限制共同负荷，再舍入到精确整数流。单弧分块可能把原图原样交回，仍须控制收缩率。

[收缩限制](research_polylog_maxflow/cut_obstruction.md) 给出每点恰两入两出的图族。允许任意显式割表分块，只要总建表成本为近线性，从零流出发并保留全部正交换弧，第一次普通流调用仍可能保留几乎全部弧数。容量接近时，相同支撑限制适用于任意可行起流。该结论只针对这套归约。

## 多对数研究分支 · 失衡修复与随机轮数

[价格修复](research_polylog_maxflow/price_repair.md) 和 [批量移势](research_polylog_maxflow/price_batch.md) 给出从规定起势出发的递归候选算法。零约化费用边上的最小失衡可以压到至多五倍环秩条弧。每次移势以真实收益和下一轮失衡验收。对任意起势得到总误差的平方根轮数界。[分叉反例](research_polylog_maxflow/price_barrier.md)否定了该固定版本的统一多对数轮数猜想，即使使用独立随机费用也存在限制。第 5 节的递归计费仍可复用。

[有限半径更新](research_polylog_maxflow/price_radius.md) 在单对失衡点且各块只有一个单位入口或出口时精确优化有界移势。在反例的高概率事件上，它能一步越过原来的受限区间。尚未证明一般图的多对数轮数。[有限尝试程序](research_polylog_maxflow/checks/recursive_price.py) 保留原版用于复核，用 `radius=True` 选择新版本，超出预算会返回未决。

[多源多汇更新](research_polylog_maxflow/multi_price.md) 用双向距离筛边，在树块或小端口块上精确优化有界移势。半整数半径可直接恢复整数最小失衡点，连续精确步的最优值仅依赖累计半径。用 `multi=k` 开启。大容量有环块上的进度仍未控制。

[串并联消元](research_polylog_maxflow/price_series.md) 在二度消元可清空的块上按边际费用批量恢复流与势。[加宽出口和交叉弧](research_polylog_maxflow/wide_guards.md) 分别给出多源多汇版、串并联版的随机轮数下界。这两版都不能直接满足递归所需的统一成功率。下一步需在消元后仍有分叉的核上控制实际工作量。

### 静态判别和限制

[低权边与有向可行性](research_polylog_maxflow/light.md) 第 1–5 节用整数供需将一次选割或解码化到环秩大小的有向问题。第 6 节给出允许少量额外边的提前恢复。第 8–9 节说明即使给定阶段数值保证，也不能直接推出小环秩，任意此类快照上的快速高权可行流恢复器已经能判一般最大流值。未排除利用真实轨迹的动态算法。

[第 10 节](research_polylog_maxflow/light.md) 进一步给出条件归约。在 $\lambda r\ge 2^{22}bm$ 达到阶段保证即可递归恢复完整流。每次尝试至多解一个边数小于原图四分之一、总容量至多六倍的子问题。如何在多对数摊还开销内得到所需的粗势仍开放。

[原图上的直接归约](research_polylog_maxflow/direct.md) 将求势目标写成有固定源汇势差的有向分段线性函数。对任意势的总环秩界用网格计数。所需的是总加性精度，求势复杂度仍开放。

## 单链对偶割算法 · 待独立审查

**建议从[固定版本](paper_maxflow_single_chain/end_to_end.md)开始复核。** 第 1 节固定算法，第 2–4 节核对势步、建表和查询，第 5–7 节给出同一执行前缀的概率、成本和原图验收。第 8 节列明证据范围。该稿使用保守窗口预算，下面各可选优化不需要同时采用。纸笔论证仍待独立复核。

[M139](paper_maxflow_single_chain/deadline.md) 给出 [M137](paper_maxflow_single_chain/attempt.md) 的显式参数和有限重试。若单次尝试的推导成立，期望及高概率时间均为 $O(n)+m\exp(O(\sqrt{\log m\log\log m}))$。所有失败档用完后按最短增广路求解，仍保证终止。

**单缓冲定参。** [M279–280](paper_maxflow_single_chain/table_work.md) 第 8 节从稳定单点割得到每次全建至多 $34\log_2 S+6$ 个权重档。配合 M151 和 M165 可显式取 $P_0=O(C^{13})$。主指数不变。

**跨层表计费。** [M263–276](paper_maxflow_single_chain/table_work.md) 把逐批换根、缓冲刷新、块内删边、跨层传递和顶层改权接入 M189 与 M262。关联探访和点高扫描只在整链外加一个多对数因子。另由 M277–278 得单次全建容量的充分条件。仍需给出具体数据结构如何生成这些记录并满足各项单价。

**整数转运恢复。** [M254–262](paper_maxflow_single_chain/recovery.md) 从无并列和末阶段目标构造基本割，用 $2s_e<1$ 准确识别支撑，并在该支撑上恢复原供需、原费用的整数最优转运。所需前提包括扰动问题存在最优流、M102 的阶段界和程序拒绝出口的分类。映回原图与程序实现仍需核对。

**单次尝试的统一证明。** [M235–253](paper_maxflow_single_chain/execution.md) 只用一棵随机树，同时计入逐层升级、后缀恢复、静态错误、读数和超时。从实际费用扰动推出隔离界。给定逐步记录与正常叶验收覆盖，重试率至多 $1/4$，满足预算的外部时限下失败率至多 $3/8$。仍须核对一般输入的执行记录、原图解码及操作成本。

**选树与阶段证明。** [M216–234](paper_maxflow_single_chain/tree_record.md) 从分区和父指针记录推出整轮费用与例外数，用整数乘权和重定根后的森林构造 M147 的抽轮。另从静态路径极值、删边和移势记录构造 M146 的一层无候选前缀。仍须证明这些记录和转发分布来自同一次真实执行。

**静态分解。** [M201–215](paper_maxflow_single_chain/static_node.md) 从真实多重图、平均历史和独立符号定义递归风险，推出每个结点的误收概率至多 $N_*^{-8}$。已连接低势、外端口、静止高度和输出扩展率，另给出递归树总切边和访问量。M251–253 已接上符号分布，剪枝队列的实现仍需审查。

**从执行前缀到单次期望。** [M186–196](paper_maxflow_single_chain/prefix_work.md) 把逐弧改缓存、请求转发、窗口重建、表工作和静态错误预算接到单次重试界。可选择在 $2kP_0$ 处停止，末图查询开销为 $k^3$ 乘多对数。M247 沿用这一计费接口，合并后的版本仍须核对图构造及数据结构单价。

**移出分支。** [M197–200](paper_maxflow_single_chain/sweep_cut.md) 从精确投影的低能量判据推出最小合格阈值的存在、大小、割宽与捕获量，并接入 M195。

**剪枝和末图。** [M174–178、M185](paper_maxflow_single_chain/heights.md) 用点高之差直接计算边流，整行扫描的费用由势降支付，允许任意平行度。[M180–182](paper_maxflow_single_chain/checkpoints.md) 让静态分解能用独立投影提前停止。[M183–184](paper_maxflow_single_chain/terminal.md) 用最短增广路给出违反割或运输证书。联调结果见[第 16 节](paper_maxflow_single_chain/integration.md)。

**可提前读取最小割。** [M171–173](paper_maxflow_single_chain/read_cut.md) 在 M102 已达阶段目标且 $\lambda R\ge128bm$ 时，只读原图点势就能取割。即便费用隔离失败也成立。此结论不恢复流，未知阶段误差时仍须用等值流验收。

**森林选割简化。** [M162–164](paper_maxflow_single_chain/paths.md) 将每层的查询化成静态路径数组的两个极值和一个堆，免去动态最近公共祖先和树路加法。全局移势保留一棵游程树。另见[从零势求解](paper_maxflow_single_chain/integration.md)第 15 节。

**静态表缩小。** [M165–169](paper_maxflow_single_chain/targets.md) 对任意退点顺序只对被选中的行求和。独立抽样所需的目标度数由 $O(b^2h^3/\delta^2)$ 降为 $O(bh/\delta^2)$。在 M151 和 M152 下窗口参数可取 $P_0=C^{14}$。选割参数 $J$ 仍随层数连乘。

**选树行界改进。** [M160–161](paper_maxflow_single_chain/ranked.md) 让锥形搜索按当前质量选择门槛，沿递归支付质量档的下降。单轮加权树距的系数从 $O(\log^3 S)$ 降到 $O(\log^2 S\log\log S)$。可降低 M139 的矩参数，深度连乘仍在。

**读数器简化。** [M154–159](paper_maxflow_single_chain/boundary.md) 只维护当前势森林和每个时间块的首次切边记录，用异色代表直接找原弧。可取消多份起点森林、日志重放和临时双色星。仍用分档动态连通性。已验证未报告时的缓存误差和整次尝试的条件期望计费，见[逐块测试](paper_maxflow_single_chain/checks/test_boundary.py)。

**可选的单缓冲版本。** [M152–153](paper_maxflow_single_chain/flat.md) 用一张只删边的表和精确缓冲替代二进制进位。整表刷新可以多花 $k$ 倍扫描工作，子层只接收输出净差。[M170](paper_maxflow_single_chain/flat.md) 从两次换根减半推出投影编辑次数。按 M126 和 M136 的前提，已机证这个因子不会随层数连乘。复杂度主指数不变。

**静态分解的改进。** [M151](paper_maxflow_single_chain/moments.md) 用四阶矩分析实际选出的分支，精确版和固定精度版都只需 $O(\log^3 N_*)$ 轮，原为 $O(\log^4 N_*)$。可降低窗口预算，仍需解决选割参数的深度损失。

**[M144–150 的跨模块证明](paper_maxflow_single_chain/chain_proof.md)** 已从森林父指针、逐割测试及有限条件分布推出阶段越界概率上界，再与首错前成本合并。均匀抽轮的逐边均值可由截断行界推出。仍需独立审查图构造、动态维护、程序到历史的对应及总时间。

**当前优先复核 [M137](paper_maxflow_single_chain/attempt.md)。** 沿用 M123 的主指数，用 [M136](paper_maxflow_single_chain/frozen.md) 的静态样本和误差退点替代整行重抽。每个块只抽一次，任意退点次序的累计误差由静态割界推出。读数每块只用一次平移。M137 分开计算首错前的期望工作、超时和隔离并列。仍需动态连通性、整数推流剪枝和随机重装。

| 当前证明顺序 | 机制 | 需要复核的关键结论 |
|---|---|---|
| 1 归约 | [M101](paper_maxflow_single_chain/tight_tree.md) · [M102](paper_maxflow_single_chain/shift_dual.md) | 原点供给取入容量，阶段目标足以恢复紧树，最终验原图流割等值 |
| 2 森林 | [M113](paper_maxflow_single_chain/cones.md) · [M160](paper_maxflow_single_chain/ranked.md) · [M216–234](paper_maxflow_single_chain/tree_record.md) · [M103](paper_maxflow_single_chain/rooted.md) · [M126](paper_maxflow_single_chain/local_roots.md) · [M162–164](paper_maxflow_single_chain/paths.md) | 选轮前固定比较势，额外切边不增加树矩，旧根不移动 |
| 3 近似表 | [M99 第 1、4 节](paper_maxflow_single_chain/butterfly.md) · [M106](paper_maxflow_single_chain/diffusion.md) · [M201–215](paper_maxflow_single_chain/static_node.md) · [整数剪枝](paper_maxflow_single_chain/unit_prune.md) · [M136](paper_maxflow_single_chain/frozen.md) · [M165–169](paper_maxflow_single_chain/targets.md) | 单次静态样本对整个自适应寿命有效，内部删边不按外删重复收费 |
| 4 顶层读数 | [M117](paper_maxflow_single_chain/blocks.md) · [M118](paper_maxflow_single_chain/lift.md) · [M98 双阈值](paper_maxflow_single_chain/relay.md) · [M154–159](paper_maxflow_single_chain/boundary.md) | 每块一次平移，重建不清除时间块历史，误报不重置真实改缓存收费区间 |
| 5 跨层 | [M122](paper_maxflow_single_chain/snapshot.md) · [M123 第 4 节](paper_maxflow_single_chain/streams.md) · [M125](paper_maxflow_single_chain/bank.md) | 真实根请求与表编辑分开，失败时按历史计条件均值 |
| 6 合并 | [M137](paper_maxflow_single_chain/attempt.md) · [M235–253](paper_maxflow_single_chain/execution.md) · [M139](paper_maxflow_single_chain/deadline.md) | 控制首错前缀、隔离并列、超时和最终验收，有限档用完则确定性求解 |

[五处复核和零势实验](paper_maxflow_single_chain/integration.md)第 12–19 节记录小规模实现及选树和读数的替换。现行库含纸笔推导、局部机证、反例和探索方案，目录中的文件不具有统一的证明等级。[弃用材料](archive_route1/deprecated/README.md) 不参与当前证明或验证。

**可选的末段简化。** [M143](paper_maxflow_single_chain/slack.md) 给出一个费用隔离间隔。达到指定的倍率和阶段精度后，线性扫描未取整的松弛即可恢复紧树。第 12、13、15 节的长回放使用 M101 的原恢复器，M143 另用枚举选割和第 19 节的两层末图运输核对。

### 哪些环节已经一起验证

| 路径 | 已覆盖 | 仍需分开看 |
|---|---|---|
| [零势回放](paper_maxflow_single_chain/integration.md)第 15 节 | M160 选树、M162–164 选割、M154–155 读数、M136 诊断表、失败和溢出、M101 原图证书 | 两个完整小图，末图枚举，商图和基底有全量扫描 |
| [零势回放](paper_maxflow_single_chain/integration.md)第 16 节 | M170 投影、M152 单缓冲、点高剪枝、单份势及末图运输 | 受控平行样本，静态划分仍用小图实现 |
| [两层标量分解](paper_maxflow_single_chain/integration.md)第 17 节 | M180–182、M165 取样率、单缓冲、末图运输、从零势到流割验收 | 小图理论取样率为一，没有触发随机稀疏分支 |
| [未取整松弛](paper_maxflow_single_chain/integration.md)第 19 节 | 两层末图运输从零势至直接扫描和验收，71,878 步，另有 [319 个独立样例](paper_maxflow_single_chain/recovery.md) 核对原费用树势 | 单弧长回放提前返回，未跑至理论末倍率，未触发整行剪枝 |
| [表编辑](paper_maxflow_single_chain/flat.md)第 6 节 | M162–164 换根清单、M170 增量投影和 M152 两层单缓冲 | 使用受控抽样，未接入第 15 节完整求解 |
| [表工作](paper_maxflow_single_chain/table_work.md)第 7 节 | 686 次接收匹配，含 346 次子层接收，另核对整行清理和同批取消 | 小图使用按组精确的样本，另有容量 200 不足的负例 |
| [升级硬币](paper_maxflow_single_chain/execution.md) | 两层程序实际经过的 12 次硬币位置、7 次自建、3 次恢复，另有三弧扰动穷举 | 小参数只查局部记录，未验证远阶段条件和完整时限 |
| [森林记录](paper_maxflow_single_chain/tree_record.md) | 90 张图的分区及后序负载，38 组两层运行的逐边移势和改根费用 | 使用精确商图和指定移势，未测试阶段成功率 |
| [前缀工作](paper_maxflow_single_chain/prefix_work.md)第 6 节 | 逐步缓存、两层重抽、三层超窗、表的净差和整批计数 | 验证局部记录，小图不满足渐近收缩参数 |
| [静态事件](paper_maxflow_single_chain/targets.md) | M165–169 从独立投币到任意顺序、超限点数和稳定割条件 | 动态剪枝产生的历史及总耗时另证 |
| [提前取割](paper_maxflow_single_chain/read_cut.md) | M171–173 取割、原图最优性和 M102 枚举选割的阶段实跑 | 只读割不能替代求流，达标判断仍依赖阶段分析 |

**主定理的复核重点。** [跨模块证明](paper_maxflow_single_chain/chain_proof.md)末节列出了实际图、程序与数学前提之间的未机证部分。逐条核对时先固定 [M137](paper_maxflow_single_chain/attempt.md) 和 [M139](paper_maxflow_single_chain/deadline.md) 的原版参数，再一次只换一个组件。上面的两个小图证书可独立检查。公开声明数量和测试次数都不表示主定理已经通过。

## 多对数目标与逐状态反例

**真实转运的结构。** [M142](paper_maxflow_single_chain/rank.md) 扩大独立费用扰动的范围，一次抽样可同时限制所有势的近紧边环秩。可排除某些高权短环的实现，低权边和一般深层收缩仍未控制。

**任意外部激活的限制。** [M140](paper_maxflow_single_chain/fan.md) 给出一组不同的输入，即使是实际的 M113 每一轮选树，经历外部请求和正常后缀重装后，也可能需要多项式的选割参数。未证明该历史来自真实 M102。[M141](paper_maxflow_single_chain/components.md) 可以直接移动一个当前分量，但重叶变体仍排除少分量保证。应继续区分失败重抽与可达梯度。

**具体选树有额外保证。** [M135](paper_maxflow_single_chain/firsthop.md) 证明 M113 以源点为首根时，原始 M131 与 M134 的初装图每轮都无例外，且 $J\ge4d+6$ 时第一层直接找到可用割。证明利用首跳最短性，并控制所有整数乘权轮次。[M138](paper_maxflow_single_chain/cut_graph.md) 把无候选精确化为物理合并图上的全割条件，并覆盖两族图在首次重装前的激活。任意后缀重装仍可能引入高价跨边。

**新限制。** [M134 并联三角形](paper_maxflow_single_chain/parallel.md) 表明，在只要求逐轮行界的选树接口下，同一份森林前缀可以使所有仅跨过多对数条辅助树边的割都失败。换任意多棵参考树也无法处理这个前缀。M135 排除了以源点起步的 M113 在原始初装图上产生此前缀。

**扩大候选割族。** [M133](paper_maxflow_single_chain/cross.md) 在指定参考树上维护所有跨过少量辅助树边的基本割。选中后请求跨边端点，所有改变势差的旧森林边都会退出。[M132](paper_maxflow_single_chain/pins.md) 是允许少量根单独移动的备选。两者都能处理原始 M131，固定只用第一层安装树时仍有[轻边反例 U](archive_route1/barriers.md)。

**选割损失。** [M131](paper_maxflow_single_chain/triangles.md) 给出一族串联三角形。只凭 M113 的逐轮行界、例外规则和 M126 激活，即使商图完全精确，也可能需要多项式的 $J$。具体的最短路分区、M102 可达轨迹以及增加候选割的做法均未排除。

**跨层表编辑。** [M130](paper_maxflow_single_chain/anchors.md) 用前缀森林的欧拉游程给端口排序，保留边的物理锚点。整份副本换根时不产生新身份，局部拆开时重新送入缓冲。按 M126–129 的前提，所有显式表维护总工作为 $(m+t)\,\mathrm{polylog}\,S$，其中 $t$ 是实际有效势步数。若要由此推出多对数目标，还需压低选割参数 $J$ 并复核全链证明。

**单层表编辑。** [M127](paper_maxflow_single_chain/pending.md) 延迟处理删边，[M128](paper_maxflow_single_chain/two_way.md) 允许回拉流量并限制剪枝跨边。[M129](paper_maxflow_single_chain/cohorts.md) 将稀疏表自身的插入系数降至 $1+3/(4L)$，另付初始化项。M130 改用锚点处理端点变动。

**窗口费用。** [M126](paper_maxflow_single_chain/local_roots.md) 每次只拆一个旧分量，至多加四个根。物理请求数随深度线性增加，所有森林的安装规模只含深度的二次因子。原 M123 对显式表的计费另由 M130 改进。

**重抽与步数。** [M125](paper_maxflow_single_chain/bank.md) 将失败判据简化为 $J\ge24(1+2P)^d$，其中 $P$ 只需覆盖树矩。[M148](paper_maxflow_single_chain/proofs/M148_Weights.lean) 已机证从逐轮截断行界到逐边均值，具体最短路树的行界见 [M113](paper_maxflow_single_chain/cones.md)。

## 早期版本及其他实现

[M104 合并稿](paper_maxflow_single_chain/single_chain.md) 和 [M123 分开计费版](paper_maxflow_single_chain/streams.md) 给出三种候选的 $m^{1+o(1)}$ 期望时间界，适用于容量为多项式有界整数的有向最大流。三版都在原图上检查流的可行性和流割等值。下表记 $x=\log m,\ y=\log\log m$。

| 版本 | 使用的构造 | 候选期望时间 |
|---|---|---|
| [分开计费版 M123](paper_maxflow_single_chain/streams.md) | M106 ＋ M113，选树只读取安装时的稀疏表 | $m\exp(O(\sqrt{xy}))$ |
| 广搜基础版 | [M106 平均和修剪](paper_maxflow_single_chain/diffusion.md) ＋ [M107 广搜和乘权](paper_maxflow_single_chain/bfs_tree.md) | $m\exp(O(x^{3/4}y^{1/4}))$ |
| [显式强参数版](paper_maxflow_single_chain/windows.md) | M106 ＋ [M113 最短路分区和乘权](paper_maxflow_single_chain/cones.md)，按 [M105](paper_maxflow_single_chain/optimized.md) 缩短压缩 | $m\exp(O(x^{2/3}y^{1/3}))$ |

三版都逐层维护一棵森林，用整数推流剪枝，选割失败时随机重建后缀。[M108 有限博弈](paper_maxflow_single_chain/game.md) 给出了越过顶层的概率上界，已有 [Lean 证明](paper_maxflow_single_chain/proofs/M108_Game.lean)。[M109](paper_maxflow_single_chain/ledger.md) 对换线的任意区间和总工作量给出了有限电路机证。[M110](paper_maxflow_single_chain/closure.md) 统一基础版的定参、位宽、抽样、失败判据和重置预算。[M114](paper_maxflow_single_chain/windows.md) 给出强参数版的统一取值与多层窗口总账。三版都没有完整机证或满足时间界的求解器。

**分开计费的原始版本。** [M122](paper_maxflow_single_chain/snapshot.md) 将根请求和稀疏表编辑分开。按真实顶点的变化决定哪些点必须成为根，按显式边表的变化更新下一层稀疏器。即使换样很多，仍可沿用无根侧的安装价格。[M123](paper_maxflow_single_chain/streams.md) 分别求和两笔费用，去掉有序压缩。该推导依赖 M119 的自适应概率保证和 M117 的动态连通性。[M124](paper_maxflow_single_chain/rows.md) 限制每个副本的端口数，使刷新时可以逐边独立抽样。先看[三层检查与两点求解](paper_maxflow_single_chain/integration.md)。

**读数与稀疏化。** [M117](paper_maxflow_single_chain/blocks.md) 用动态连通性和时间分块直接检测原边净变化。[M118](paper_maxflow_single_chain/lift.md) 把所有层的森林并成一棵辅助树，删去从选割图传回原边的线路。[M119](paper_maxflow_single_chain/refresh.md) 用端点刷新和最后刷新时间表控制自适应删边，可把整条链的稀疏化损失乘积压到 2 以内。仍需支付森林投影、逐层编辑和窗口重建。单独换读数仍沿用 M114 的时间界。[两层零势求解](paper_maxflow_single_chain/checks/chain_local.py) 已在部分安装使用 M124，并在两点图上得到流割证书。测试使用人工拆分的平行边和放宽的精度，详见[联调记录](paper_maxflow_single_chain/integration.md)第 10 节。

**编辑数与时间要分开。** [M120](paper_maxflow_single_chain/witness.md) 给出一次安装内自适应有序分裂的总编辑上界，使用强度分档和超差割重抽。[M121](paper_maxflow_single_chain/pack.md) 用动态生成森林完成分档和见证列举。自适应查错仍依赖枚举。M123 不依赖此路线。

**容易误用的捷径。** [反例 N](archive_route1/barriers.md) 给出最大权生成树在线性规模图上的线性损失，也排除无视权重且不设例外的随机边序。这两种选树方法都不能替代 M107 的构造。

## 快速复核

在仓库根目录运行以下命令，只需 Python 3 标准库。第一条检查文档链接、证明索引和公理记录，随后回放三层森林查询、选树反例、四阶矩、单缓冲表和静态样本退点。

~~~bash
python3 -B tools/validate.py
tools/run paper_maxflow_single_chain/checks/test_single_chain.py
tools/run archive_route1/checks/test_tree_shortcuts.py
tools/run paper_maxflow_single_chain/checks/test_moments.py
tools/run paper_maxflow_single_chain/checks/test_flat.py
tools/run paper_maxflow_single_chain/checks/test_frozen.py
tools/run paper_maxflow_single_chain/checks/test_cut_graph.py
tools/run paper_maxflow_single_chain/checks/test_fan.py
tools/run paper_maxflow_single_chain/checks/test_rank.py
~~~

用 `tools/run paper_maxflow_single_chain/checks/test_chain_solver.py` 可跟踪单层小图从零势到流割验算的全过程，耗时可达数分钟。三点图第一次输出 `None` 是保留的失败样本，随后改用最大权树得到流值 3。[复核说明](reproduce.md) 列出全部 Python 测试和 Lean 4.15.0 重放步骤。

[五处复核与两层联调](paper_maxflow_single_chain/integration.md) 记录了直径归纳、多字算术、非零势差和定参顺序的修订。运行 `tools/run paper_maxflow_single_chain/checks/test_integrated.py` 可分别检查指定的连续触发和两个从零势求解的例子。

用 `tools/run paper_maxflow_single_chain/checks/test_integrated.py --cones` 可把广搜选树替换为最短路分区和整数乘权，见[第二组运行记录](paper_maxflow_single_chain/evidence/cones.txt)。[M113 专项测试](paper_maxflow_single_chain/checks/test_cones.py) 独立重算每条基本割的负载。

[M112 固定精度](paper_maxflow_single_chain/grid.md) 给出时钟余数和舍入投影的可选做法，两个过程的算术只需 $O(\log S)$ 位。[原版计费](paper_maxflow_single_chain/closure.md) 仍允许多字精确算术。

## 研究进展与开放问题

| 问题 | 已得到的结果 | 仍需验证 |
|---|---|---|
| 精确有向最大流 | [M49](paper_predicted_maxflow/deficit.md) 给出允许越界和失衡的单次目标，带整数恢复与最终流割验算 | 承诺输入下的内层近线性保证 |
| 局部修正 | [M94–95](archive_route1/conflicts.md) 分离冲突方向，[M96](archive_route1/stamped.md) 允许复用修正 | 大分量的重复检查开销 |
| 有限适用 | [M70–M72](archive_route1/skew.md) 可解反向不平衡有限的承诺内层 | [M73](archive_route1/masked.md) 否定保留平行弧的单点族实现的一般保证 |
| 确实失效的做法 | [串联 DAG](archive_route1/serial.md) 限制只靠源汇距离的更新，[四点图](archive_route1/lagged.md) 限制直接硬截断 | 两种反例均有明确算法范围，不是一般图下界 |
| 复用原图信息 | [M53–M55](paper_predicted_maxflow/layers.md) 允许原图预算在少数未知高出度顶点处出错 | 一般图未给出这种预算族 |
| 审计 | [现行索引](index.md) 和[复核说明](reproduce.md) 分列机证和计算检查 | 未形式化完整图算法，也未证明开放的复杂度结论 |

## 早期单链版本的复核重点

| 检查对象 | 入口 | 关键条件 |
|---|---|---|
| 从势到精确流 | [M101](paper_maxflow_single_chain/tight_tree.md) · [M102](paper_maxflow_single_chain/shift_dual.md) | 扰动后紧支撑为树，阶段停止时距对偶最优小于一 |
| 新版安装与编辑 | [M122](paper_maxflow_single_chain/snapshot.md) · [M123](paper_maxflow_single_chain/streams.md) | 所有变动原像都要通知新旧根。森林价格与失败判据用真实图分析。边表修改不消耗窗口。 |
| 自适应反馈 | [M100](paper_maxflow_single_chain/escalation.md) · [M104](paper_maxflow_single_chain/single_chain.md) · [M108](paper_maxflow_single_chain/game.md) | 抽样时的条件期望，失败判据和重建时机 |
| 分裂与换根 | [M97](paper_maxflow_single_chain/ordered.md) · [M103](paper_maxflow_single_chain/rooted.md) | 真实根固定，批次内改动不重复向下传 |
| 延迟刷新 | [M98](paper_maxflow_single_chain/relay.md) · [M99](paper_maxflow_single_chain/butterfly.md) · [整数剪枝](paper_maxflow_single_chain/unit_prune.md) | 旧线删除时局部补偿，误报只读数，静态分解可复核 |

## 其他分支和历史进展

**[M115 · 实际割宽放大](paper_maxflow_single_chain/cube_chain.md)** 给出一组合法有序分层，连续放大同一单点割。**[M116 · 传递支撑](paper_maxflow_single_chain/transfer.md)** 说明固定非负传递限制了单层可达精度，跨层下界另需点对应延后公布。[M117–119](paper_maxflow_single_chain/refresh.md) 通过分开割测试与变化检测绕过这两个特定限制。

**[M111 · 多层时钟](paper_maxflow_single_chain/clock_depth.md)** 利用端口均分将一层配对网络的出口误差预算收紧到至多加 7。时钟放大可以限制在多对数内。仍须控制 M97 的割质量和累计编辑、M104 的抽样与重建损失。

**[M96 · 跨时刻复用](archive_route1/stamped.md)**。对紧约束的旧解做截断，按变化弧计算损失。允许分量拆分，异戳冲突合并时复查。未证明一般输入上有足够多的复用。

**[M93–95 · 方向冲突](archive_route1/conflicts.md)**。增宽弧可以分担历史行残差。直接在阶段原图上检查时，可精确返回修正或违规割。同向请求共享一个弦值，只有反向请求需要联合检查。实际冲突分量的大小仍待控制。

**[M92 · 旧树补足宽度](archive_route1/reserve.md)**。批次容量失效时，变宽看实际行残差，变窄看旧树上的损失，跨批标签允许用旧树局部补偿。仍缺一般轨迹下的通过保证。

**[M91 · 二进制分批](archive_route1/batches.md)**。每点参加多对数次安装，商图重建不再按全体终端计费。剩余条件为每批对当前容量仍有效，且各次分批留下的边界标签仍能控制跨批宽度。

**[M90 · 终端只增不减](archive_route1/promote.md)**。让旧树与当前弧共同吸收误差。标签到上限的点留给商图，筛选总时间近线性。仍要处理商图加入新点和容量过期。

**[M89 · 用标签吸收误差](archive_route1/absorb.md)**。短有向层次的普通行通过即可修复，覆盖 M88 的第二阶段。整数标签检查也允许有环图。

**[M88 · 零势稠密反例](archive_route1/dense.md)**。在两棵指定的常数质量旧树上，第二阶段通过会迫使显式中层弧稠密，任意计算树上的局部全赋值枚举都超预算。改查中层平衡能否直接产生修正。

**[M86–87 · 动态保留最宽弧](archive_route1/proxy.md)**。先让旧树承接其余弧，显式弧每次只改变多对数条。分界表因此可局部重算，不再要求原图本身具有小分界。当前辅助图的分界仍可能很大。

**[M84–85 · 隐式割的下传](archive_route1/circuit.md)**。浅层表可随读数改变，按实际跨割宽度收费，省去显式列出割。小分界实例能直接找最大违规割。一般图的局部表规模仍未控制。

**[M83 · 固定森林修复](archive_route1/forest.md)**。无需宽度比保证，当前商图需求能沿固定森林修复时可直接结束阶段。森林失败仍需其他检查。

**[M81–82 · 成对中路反例](archive_route1/paired.md)**。合法的零势起步可以让大量中点同时变热，随后多个不同二点割依次违规。按联合步重建整个显式商图的实现有二次代价，M80 的分量也不一定小。该构造容许 M78 复用原有二点割。

**[M80 · 拆分多个联合检查](archive_route1/groups.md)**。两行共用的弧总宽度超过原来两倍时才相连。只检查含大残差行的分量，各份修正可以相加。分量小的轨迹已有条件时间界，仍需处理频繁变化的大分量。

**[M79 · 按残差和影响筛选](archive_route1/influence.md)**。行残差超过旧宽度容差时才需要加入初始集合。沿共用弧扩展，直到其余行承受的修正可由旧宽度支付。可与商图复用组合。

**[M78 · 商图复用和第二层时钟](archive_route1/reuse.md)**。当前商图只要能给出违规割就能继续使用。按非空段对建图，重复更新由第二层时钟支付。仍需控制重建总规模。

**[M76–77 · 只在普通行停止时收缩旧树](archive_route1/quotient.md)**。按割宽增长而非弧数计算需要保留的树边。商图违规割精确提升至原图。用二维区间时钟跳过势差抵消的弧。需控制联合检查的总成本。

**[M74–75 · 树路径重叠和局部修复](archive_route1/local.md)**。超过起点两倍的边只在共用树边时需要联合处理。旧树的残差可以准确地移到这些路径并集与新增弦上，违规行能提升为原图上的一个割。阶段数已固定，剩余风险是同一大类反复检查的累计费用。

**[M73 · 真实更新顺序的三点反例](archive_route1/masked.md)**。在保留平行弧、入源和出汇弧的指定实现上，正向关键弧长期减半，直到反向掩盖失效。此时二次响应恢复过慢，最终锚量不足 $K/16$，弱流验算失败。停止尝试无条件证明该实现的 M71 充分条件。优先解决倒数响应允许大幅恢复时的代价。

**[M72 · 首次超损的割](archive_route1/skew.md)**。沿实际势差排序可找出正向预算小而原图反向容量超过正向 $1024L$ 倍的源汇割。除按容量至多 $2/(1023L)$ 的比例外，反向弧在全部历史阶段均受到显著负势差。不存在这种割的承诺内层已可通过。一般残差图能包含这种割。[静态接口](archive_route1/static.md) 区分文献中的随机化保证、可验算输出和代码中的试探构造。

**条件结果 [M70–M71 · 固定阶段、单锚弧](archive_route1/transport.md)**。原图加一条 $t\to s$ 弧，分 $O(\log m)$ 个阶段把目标散度减半。前一阶段的非负剩余量可用作下一阶段比较点。若式 (A) 的正相互作用总和至多 $mL$，最终锚量至少 $K/4$，可用 $\rho=8$ 接 M49。M71 进一步给出首次损失超标的必要条件。它只涉及原边触及下端后多出的势差。[M73](archive_route1/masked.md) 说明一般保证需要更改算法或适用范围。 [反例 J](archive_route1/barriers.md) 排除了只由静态停止条件推出超出量小的证明。当前试验使用生成树或单点近似器，质量参数需独立证明。代码未决时回退至完整 M51，不能把回退时间算入目标界。

**[M68–M69 · 散度减半与路径价格](archive_route1/contraction.md)** 先解决阶段数与残差修复问题，再用倒数势和一条最短路证明锚流下界。真实容量的价格有上界。算法临时限制每条边一次最多增大到两倍，相关损失仍待控制。M70 已去掉该限制。

**[M66–M67 · 固定割族内的倒数响应](archive_route1/harmonic.md)** 任意换族下的有效步数与计时器通知数已有全程界。每次重新建族的工作仍要单独计入。M65 的三点失败例可以用这个版本处理。

**[M62–M65 · 滞后误差和固定割](archive_route1/lagged.md)** 可以用上一轮预算衡量本轮失衡，所有修正合在最后一次对称求解。固定割族的实际更新、延迟读和停止证书都已有上界。若各轮存在相对当前宽度的平方误差 $m\,\mathrm{polylog}\,n$ 见证，配合合格静态拥塞近似器即可接 M49。现有选择在三点图上就能把关键边降到零。下一步需要控制大幅恢复时的代价。

**[M59–M61 · 串联障碍和并行守恒修正](archive_route1/serial.md)** 中点起步、只用残差距离更新的实现，在无环图上也可能逐段暴露瓶颈。固定距离预算且每次重扫时有二次下界。一次内点守恒修正可在这族图上把调用数降到一次。环流预填单独能处理双向链。一般图还需要能处理隐藏瓶颈的全局办法。

**[M56–M58 · 无模板的预算投影](archive_route1/projection.md)** 现在可以直接用失败后的割修正预算。两种更新分别利用不交边层与双向距离。更新所有跨层弧可处理未使用的替代路，并把累计运动转成可核验割。瓶颈是失败轮数。当前一般上界没有达到目标。优先检查每轮哪些边贡献了足够的下降，以及能否避免为少数变化反复重扫全图。

**[M53–M55 · 按层分离和跨尺度复用](paper_predicted_maxflow/layers.md)** 已有一条从原图预算到精确流的条件算法。若某个最优流能由多对数个预算的凸组合拟合，误差只出现在少数未知顶点的关联弧上，则能容忍这些顶点的任意高出度，且所有尺度共用原图预算。带上游分支的共享瓶颈已经能在单次内层用容量向量处理。下一步需摆脱一般图上对预先拟合大量边的依赖。算法最终独立核对等值割。

**[M49 · 允许误差的静态问题](paper_predicted_maxflow/deficit.md)** 给出了从精确有向最大流到单次失衡改进的归约。以 $\rho=2$ 为例，图上保证能送 $2K$，只需返回一个向量，使目标 $K$ 下的半数散度绝对误差与容量越界量之和至多 $K/2$。原问题每次通过验算后，整数失衡最多剩 $13/16$。未知流值、不可行目标、舍入和流割验证均已计入。保证依赖内层求解器。

**[M50 · 大容量路径段](paper_predicted_maxflow/segments.md)** 给出一类内层的纸笔算法。若有 $2K$ 见证平均每单位流只走 $L$ 条容量小于 $K/2$ 的弧，至多 $\lfloor4L+1\rfloor+1$ 个阻断阶段足够。一般图的 $L$ 可能很大。M51 采用不同的计量方式，允许小容量长路与撤流。

**[M51 · 跨长度阻断](paper_predicted_maxflow/reference.md)** 把每弧分成免费和付费两份，允许在零长环上推流。单批动态树实现已接入 M49。若免费容量向量 $h$ 与某个 $2K$ 见证 $g$ 的偏差满足 $D(g-h)\le RK$，至多 $R+1$ 批完成。$D$ 是对顶点排序取最大带符号和的半范数。首要问题是如何给出小 $R$ 的预算，或直接证明少数批次足够。

**[M52 · 预算选择与反例](paper_predicted_maxflow/interpolation.md)** 每次距离超标都产生一条对所有比较流成立的分离不等式。已实现两候选之间的二分，纸笔上可推广至多对数个候选的凸包。后续 M54 已实现多候选。带共享瓶颈的等容量 DAG 能击穿普通 BFS、容量分层和本文的单点比例修正。一般图的候选构造和总成本尚未解决。

## 研究入口

- [可复用子定理](archive_route1/lemmas.md) 区分 Lean 声明和纸笔推导。使用时逐项核对前提。
- [受限反例与下界](archive_route1/barriers.md) 明确每条下界限制的算法、访问方式和更新模型。
- [当前证明索引](index.md) 只收录现行库中的声明。[复核说明](reproduce.md) 给出独立重放方式。

下表中的“开放”和“仅有组件”都是研究问题，不能充当已证前提。证明库不依赖历史实验。历史审计、旧版原件和处置清单统一存放在 [deprecated](archive_route1/deprecated/README.md)，仅供追溯。

## 研究决策速查

| 决策 | 具体命题 | 边界 |
|---|---|---|
| 可引用 | M01、M02、M10 的负比率见证与环流分解 | 需势垒预算、线性右逆和相对见证的长度负载界。 |
| 可引用 | M34 的四分之一步见证和本次补证的 $11/12$ 收缩 | 已知正差距，内层返回达到阈值的可行步。 |
| 可引用 | M37 的小并大计数、M44 的两端串并联容量分配 | 给定分解树。精确最小费用流的复杂度仍待证。 |
| 停止 | 共同汇点线性路由同时保证稀疏与低负载，或只靠严格降权 MSF 保低平均伸展 | 有界度乘积界、蛇形网格。隐式更新与允许平局换树仍开放。 |
| 停止 | 仅靠单边严格下降避免坏局部极小，或少量换边维持双扫帚硬直径阈值 | StarShift 针对相对最优的倍数。DoubleBroom 针对指定初树和严格阈值。 |
| 停止 | 单个割势按绝对流量收费、两张增减图独立找环、逐点重写所有精确 DAG 距离 | 双边割抵消、交替偶环、捷径 DAG 分别给出反例。 |
| 条件排除 | 递归代价同时包含不可避免的 $\beta^L,n^{1/L}$，且 $\beta>1$ 为常数 | 要先证实际代价下界。M45 的剪枝上界不够。 |
| 重新开放 | 精确对称 BoxQuad 的轮数、一般图剪枝放大、带高度截断的局部流 | 需分别证明轨迹上的阶段入口条件、实际更新工作量和逐次推流性质。 |
| 仅有组件 | 有界松弛精确流、有界树宽精确最小费用流、单次 AsymBoxQuad 与精确流双向等价 | 仍需给出实际求解器、完整成本和精确恢复。 |

## 总时间预算

目标是 $O(m\log^C n)$，其中 $C$ 为与输入规模无关的常数。$n,m$ 表示点、边数，$U,W$ 表示整数容量和费用绝对值上界。当 $m,U,W$ 至多为 $n$ 的多项式时，$\log(mUW)=O(\log n)$。否则需把数值依赖单列。以下预算都允许额外的固定次对数开销。

- **整数失衡。** 设 $M=O(m+n)$。若 [M49](paper_predicted_maxflow/deficit.md) 的静态计算每次至多 $T(M)$，二分加失衡收缩总计 $O(\rho\log^2(2+mU)[T(M)+M\log(2+\rho M)])$。一般图上 $T$ 的目标界开放。
- **稀疏步 IPM。** 在[单步进展条件](archive_route1/lemmas.md)下，若 $P_{\rm budget}=O(m\log n)$、$1/\alpha=O(\log n)$、近似损失 $\kappa=O(\log^a n)$，则步数为 $O(m\log^{2+2a}n)$。若每步含全部更新的摊还代价为 $O(\log^b n)$，迭代总成本为 $O(m\log^{2+2a+b}n)$。优先解决自适应加权查询和更新。
- **单侧残差。** 若初始差距与目标精度之比至多为 $n$ 的多项式，每轮差距至多剩 $11/12$，则 $O(\log n)$ 轮足够。每轮允许 $O(m\log^b n)$，迭代总成本为 $O(m\log^{b+1}n)$。优先证明有向内层达到常数改进的成本。

IPM 与单侧残差两项预算都需另计初始化、目标值搜索、精确恢复和位复杂度。仅给出 $m^{1+o(1)}$ 不能保证满足固定次对数预算。

## 从目标倒推依赖

下图箭头表示研究依赖。M 沿用来源编号。M144 起有跨文件 Lean 证明。图中算法依赖的证明范围见[子定理](archive_route1/lemmas.md)。

~~~mermaid
flowchart TD
  S0["独立目标 · 更简单的几乎线性流算法"] --> S1["有序分裂的稀疏化 M97"]
  S1 --> S2["时钟与配对稀疏图 M98 M99"]
  S2 --> S3["真实根和森林割 M103"]
  S0 --> S4["随机升级 M100"]
  S10["有限自适应博弈 M108"] --> S6
  S11["换线账目 M109"] --> S2
  S6 --> S12["参数与接口审计 M110"]
  S2 --> S13["多层时钟的加性误差 M111"]
  S13 --> S14["固定精度的时钟与扩散 M112"]
  S0 --> S5["整数恢复 M101 和对偶阶段 M102"]
  S3 --> S6["单链合并证明稿 M104 · 待审"]
  S4 --> S6
  S5 --> S6
  S6 --> S7["较短的商图压缩 M105"]
  S8["静态平均与修剪 M106"] --> S2
  S9["广搜选树 M107"] --> S3
  S15["锥形选树 M113"] --> S3
  S15 --> S16["显式强参数与窗口总账 M114"]
  S7 --> S16
  S12 --> S16
  S1 --> S17["同一割连续放大 M115"]
  S2 --> S18["固定传递的支撑约束 M116"]
  S0 --> S19["原边时间块 M117"]
  S19 --> S20["全链森林提升 M118"]
  S3 --> S20
  S20 --> S21["近一割稀疏化 M119"]
  S8 --> S21
  S1 --> S21
  S21 --> S22["分裂的总编辑界 M120"]
  S22 --> S23["森林分档 M121 · 超差割搜索待解"]
  S19 --> S23
  S21 --> S24["真实商图和冻结价格 M122"]
  S3 --> S24
  S24 --> S25["根请求与表编辑分开计费 M123"]
  S16 --> S25
  S21 --> S29["按端点延迟刷新 M127"]
  S29 --> S31["单层插入系数接近一 M129"]
  S30["双向剪枝 M128"] --> S31
  S25 --> S31
  S31 --> S32["物理锚点与跨层新增总数 M130"]
  S28 --> S32
  S20 --> S32
  S25 --> S28["局部重心与窗口加性计费 M126"]
  S25 --> S27["直接用树矩计势 M125"]
  S27 --> S33["仅靠逐轮行界的反例 M131"]
  S28 --> S33
  S33 --> S34["少量根单独移动 M132"]
  S33 --> S35["辅助树跨边计数 M133"]
  S20 --> S35
  S35 --> S36["并联三角形限制少跨边割 M134"]
  S33 --> S36
  S36 --> S37["具体选树的首跳性质 M135"]
  S8 --> S38["一次静态抽样与退点 M136"]
  S38 --> S39["单次平移的期望总账 M137"]
  S27 --> S39
  S28 --> S39
  S20 --> S39
  S39 --> S41["有限时限与尾界 M139"]
  S24 --> S40["精确无候选判据 M138"]
  S37 --> S40
  S40 --> S42["任意外部激活的双星反例 M140"]
  S42 --> S43["当前分量查询和重叶反例 M141"]
  S34 --> S43
  S5 --> S44["扩大扰动后的近紧边秩 M142"]
  S5 --> S45["松弛间隔与直接恢复 M143"]
  S24 --> S46["割测试和森林基底 M144 M145 M149"]
  S15 --> S47["跨轮均值 M148"]
  S46 --> S48["从当前图到阶段越界 M146 M147"]
  S47 --> S48
  S27 --> S48
  S48 --> S49["阶段混合与单次期望 M150"]
  S39 --> S49
  S41 --> S49
  S8 --> S50["四阶矩与三次对数轮数 M151"]
  S14 --> S50
  S38 --> S51["单张可删表和精确缓冲 M152"]
  S51 --> S52["全建工作与传下的编辑数 M153"]
  S28 --> S52
  S20 --> S53["首次切边记录 M154"]
  S53 --> S54["异色代表 M155"]
  S54 --> S55["整块报告与条件期望 M156"]
  S39 --> S55
  S54 --> S56["无通知区间 M157"]
  S56 --> S57["缓存精度和真实改权 M158"]
  S55 --> S58["全读与未结时间块 M159"]
  S15 --> S59["锥形搜索按质量分档 M160"]
  S59 --> S60["基本割、例外数和截断行 M161"]
  S60 --> S47
  S28 --> S61["根路径分段与带符号表示 M162 M163"]
  S61 --> S46
  S61 --> S62["静态区间极值和投影 M164"]
  S24 --> S62
  S38 --> S63["独立边币与所有带符号顺序 M165–167"]
  S63 --> S64["超限退点和稳定割 M168 M169"]
  S64 --> S51
  S64 --> S39
  S62 --> S65["换根与增量投影 M170"]
  S65 --> S52
  S5 --> S66
  S45 --> S68
  S66["供给、原图流与等值割 M171"] --> S67["只用原点势的取割阈值 M172"]
  S67 --> S68["阶段误差与提前取割 M173"]
  S69["截断斜率和高度带 M174 M175"] --> S70["剪枝、计费与扩展 M176 M177 M185"]
  S70 --> S71["外端口与退点 M178"]
  S64 --> S71
  S71 --> S51
  S51 --> S72["提前刷新 M179"]
  S50 --> S73["独立符号与提前检查 M180–182"]
  S73 --> S70
  S74["末图运输、违反割及距离 M183 M184"] --> S48
  S57 --> S75["缓存、窗口和单缓冲总账 M186–188"]
  S52 --> S75
  S28 --> S75
  S58 --> S76
  S75 --> S76["五项单价与停止前工作 M189"]
  S49 --> S76
  S73 --> S77["单轮与结点风险 M190 M191"]
  S82["精确投影与阈值扫描 M197–200"] --> S78
  S78["图上同步平均与移出 M194 M195"] --> S77
  S77 --> S79["静态调用 M192"]
  S64 --> S79
  S79 --> S80["单次尝试条件定理 M193"]
  S76 --> S80
  S78 --> S83["平均重放与原图割 M201–204"]
  S83 --> S84["外端口与留存块扩展 M205 M206"]
  S70 --> S84
  S82 --> S85["图上实际状态转移 M207 M208"]
  S83 --> S85
  S84 --> S86["单结点风险递推 M209 M210"]
  S85 --> S86
  S77 --> S86
  S85 --> S87["切边、修剪与递归总量 M211–214"]
  S84 --> S87
  S86 --> S88["精确版静态结点 M215"]
  S87 --> S88
  S88 --> S79
  S59 --> S89["入球时刻与分档停止 M224–226"]
  S59 --> S90["分区与实际行走 M216–223 M227"]
  S90 --> S91["负载、截断与整数更新 M228–230"]
  S60 --> S91
  S91 --> S92["安装与重定根 M231"]
  S92 --> S48
  S92 --> S93["移势与无候选前缀 M232–234"]
  S93 --> S48
  S91 --> S94["逐层升级与中间价值 M235–238"]
  S93 --> S94
  S94 --> S95["共同状态和执行归纳 M239–242"]
  S88 --> S96["符号分布和静态调用 M249–253"]
  S96 --> S95
  S95 --> S97["单棵执行树的单次界 M246–247"]
  S98["费用隔离与转运唯一性 M243–245"] --> S97
  S98 --> S100["正支撑的基本割与单位交换 M254–256"]
  S100 --> S101["扫描与原费用转运 M257–260"]
  S45 --> S101
  S101 --> S102["阶段界和正常叶 M261–262"]
  S102 --> S95
  S65 --> S103["投影与批次传递 M263–269"]
  S71 --> S104["外删、退点与扫描 M270–272"]
  S103 --> S105["整链表账与顶层来源 M273–275"]
  S104 --> S105
  S75 --> S105
  S105 --> S106["正常叶与表单价 M276"]
  S102 --> S106
  S106 --> S95
  S64 --> S107["单次全建的样本容量 M277–278"]
  S107 --> S103
  S106 --> S109["固定版本审查 · 截断对数与势增益 M281–282"]
  S107 --> S108["稳定单点割与全建轮数 M279–280"]
  S97 --> S99["外部时限的联合失败率 M248"]
  S75 --> S81["缩小末图与调参 M196"]
  S74 --> S81
  S25 --> S26["限制端口并整行抽样 M124"]
  G["一般有向图 · 精确流 O(m polylog n)"] --> R["整数有向最大流 · 失衡归约 M49"]
  R --> W["静态内层 · 容许越界与失衡"]
  W --> U1["滞后一轮误差 M62 与硬上限反例 M63"]
  U1 --> U2["固定割扫描 M64 与统一修复 M65"]
  U2 --> U3["倒数响应与换族 M66 M67"]
  U3 --> U17["按宽度下传隐式割 M84"]
  U17 --> U18["分界表优化 M85 · 一般大小开放"]
  U18 --> U19["省略弧走旧树 M86 M87"]
  U9 --> U19
  U19 --> U20["指定树的稠密支撑反例 M88"]
  U20 --> U21["短层次的吸收标签 M89"]
  U21 --> U22["单调终端集合 M90"]
  U22 --> U23["分批终端与跨批宽度 M91"]
  U23 --> U24["分批容量与标签补偿 M92"]
  U24 --> U25["增宽修正 M93"]
  U25 --> U26["方向冲突与局部流 M94 M95"]
  U9 --> U26
  U26 --> U27["跨时刻复用 M96"]
  U12 --> U22
  U22 --> U10
  U3 --> U9["树路径重叠与局部检查 M74 M75"]
  U9 --> U11["热行收缩与区间事件 M76 M77"]
  U11 --> U12["商图复用与第二层时钟 M78"]
  U12 --> U16["按需求验算生成森林 M83"]
  U12 --> U13["残差和影响筛选 M79"]
  U13 --> U14["按共用宽度拆分 M80"]
  U14 --> U15["大分量和反复重建反例 M81 M82"]
  U12 --> U10["开放 · 联合检查的总规模"]
  U3 --> U4["固定阶段与路径价格 M68 M69"]
  U2 --> U5["单锚弧与历史误差 M70"]
  U4 --> U5
  U5 --> U6["首次超额损失的必要条件 M71"]
  U6 --> U8["高度不平衡源汇割与整段负势差 M72"]
  U8 --> U7["单点族与平行弧反例 M73"]
  W --> L["小弧用量受限 · 路径段阻断 M50"]
  W --> Z["跨长度阻断与撤流 · M51"]
  Z --> Y["分离不等式与预算选择 · M52"]
  Y --> U["按层分离 · 未知异常顶点 M53 M54"]
  U --> V["全尺度复用 · 原图预算与精确流 M55"]
  V --> O["开放 · 一般图的原始模板"]
  U --> P1["无模板 · 按层或双向距离投影 M56 M57"]
  P1 --> P2["全弧更新与累计割 M58"]
  P2 --> B1["双向链和串联 DAG 下界 M59 M60"]
  B1 --> B2["并行顶点修正 M61"]
  B2 --> P3["开放 · 轮数或全程扫描代价"]
  G --> I["费用路线 · 初始化、未知最优值、精确输出、位复杂度"]
  I --> A["稀疏步 IPM · M01 M02 M10"]
  A --> E["固定扩展图快照 · M07 M14 M15"]
  E --> D["开放 · 自适应加权环查询与更新 M16 M18 M19 M24"]
  A --> T["有界树宽 · M39 M43 M44"]
  T --> H["开放 · 真实梯度下的环质量、刷新和重建总账"]
  I --> B["批步 · M25 M26 M29–M31"]
  B --> S["对称 BoxQuad · M33 仅条件下界"]
  B --> C["单侧 AsymBoxQuad · M34 + Repairs"]
  C --> P["SP 特例 · M37 M44"]
  C --> Q["开放 · 有向内层的时间与精度"]
  I --> F["组合路线 · M40 M41"]
  F --> J["开放 · 残余网长路与动态距离"]
  D --> X["受限反例 · M23 M36 M45 M46"]
~~~

## 下一轮按什么顺序做

| 优先级 | 要证明的接口 | 验收标准与停止条件 |
|---|---|---|
| 1 · 几乎线性 | [M137](paper_maxflow_single_chain/attempt.md) 和 [M136](paper_maxflow_single_chain/frozen.md) | 以[固定版本](paper_maxflow_single_chain/end_to_end.md)为准独立核读退点首触、冻结割、失败条件历史和中断计费。保留纸笔推导与程序证据的区别。 |
| 1 · 多对数 | [M130](paper_maxflow_single_chain/anchors.md) 与 [M125](paper_maxflow_single_chain/bank.md) | 用 [M142](paper_maxflow_single_chain/rank.md) 检查实际转运的低权边及深层收缩，或证明 [M140](paper_maxflow_single_chain/fan.md) 一类坏前缀能在升级前得到修复。任意外部历史的少分量证明已被 [M141](paper_maxflow_single_chain/components.md) 排除。 |
| 1 · 多对数 | [M96](archive_route1/stamped.md) 的大分量费用及 [M92](archive_route1/reserve.md) 的批次过期处理 | 按真实轨迹检查大幅恢复的边、割误差、静态族重建与最后修复。用 [M73](archive_route1/masked.md) 检查限制恢复速度的修改。 |
| 2 · 稀疏步 IPM | 只在真实 IPM 轨迹上做加权最小比率环。先在双边割梯子、蛇形网格和稠密饱和实例核对 | 每次记录当前 $g^\top C/\|LC\|_1$、读取边数、推流、检测、梯度全局缩放和重建。证明总成本和自适应成功率。全图平均伸展不能替代对当次见证的保证。 |
| 3 · 单侧残差 | 单侧残差步取得 $J\le -m/6$，见 [新增证明](archive_route1/proofs/Repairs.lean)。先限定给定严格可行流和目标值 | 只需常数质量。对多项式初始差距和逆精度，$O(\log n)$ 轮允许每轮平均 $O(m\,\mathrm{polylog}\,n)$，含建图、修正和读写。若内层又调用同难度精确有向流，就没有完成归约。 |
| 4 · 可独立成文的特例 | 给定平衡树分解和内点，先证精确阈值负圈查询，再加延迟更新 | 逐次与全展开核对。证明每份绝对更新质量只收费一次，换路径前结清旧标记，覆盖全局刷新。之后再处理未知目标与整数恢复。 |
| 5 · 修复下界 | 分开分析精确 BoxQuad、真实势能最小化器、只满足步幅的任意轨迹 | 对前两者证明或否证 M33 的阶段入口贴壁。第三种已有短路径，停止尝试仅由对称步幅推出多项式轮数。 |

所有分支都要说明如何获得可行起点、如何处理无解、如何在不知道 $F^*$ 时选步和停止、如何返回精确可行流或最优性证书。最大流、最小费用流、内部参考目标、常数近似分别记录。每次将一种问题转成另一种时单独计费。
