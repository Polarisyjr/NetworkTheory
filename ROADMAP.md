# Route 1 ｜精确网络流

本仓库研究一般有向图上的精确网络流，主要关注整数容量最大流。**$O(m\,\mathrm{polylog}\,n)$ 时间界仍是开放目标。** 内点法（IPM）和最小费用流的研究进展见下方路线图。

[端到端审查稿](maxflow_single_chain/end_to_end.md) · [原合并稿](maxflow_single_chain/attempt.md) · [早期单链算法](maxflow_single_chain/single_chain.md) · [可复用子定理](route1_archive/lemmas.md) · [受限反例](route1_archive/barriers.md) · [Lean 证明索引](index.md) · [复核说明](reproduce.md)

## 共享游走的全局打包

[游走电路](holy_grail_polylog/walk_pack.md)允许串接和合并得到的不同路线共用同一条原弧，也允许一条游走反复用边。给定规模 $S$、深度 $d$ 的表示，按实付价格记录各门库存，以 $S\,\mathrm{poly}(d+\log(2+SU))$ 位操作取得该族最优分数打包值的至少 $1/32$。$U$ 是最大整数容量。第 5 节接回残量图和整数舍入，第 6 节有全覆盖小图实现。

还需要在一般残量图上近线性地构造小而浅的游走族，并证明能承载剩余最大流的逆多对数比例。只给出任意一条路不够，覆盖全部简单路的基线又会枚举过多点对。

[按价格补充电路](holy_grail_polylog/walk_trees.md)只要求最后用全图距离验收就能保证逆对数比例。按当前最短距离设门槛可保证常数比例。两棵最短路树给出通用实现，六张完整及缺边三维网格完成整数流割验收。第 5 节证明只准拼接一条中间弧时，同一张图上可能要线性次重建。

[分层可达性与在线增广](holy_grail_polylog/walk_labels.md)用固定标号和上跳预算处理任意长的多段路线。动态森林只追加不可变的串接门，允许延迟报告增广量，结束时一次性回填。对给定的低价路径选择器，第 2–5 节给出按实际编辑次数收费的近线性归约。第 7 节证明固定源距的分层图仍可能在稀疏无环图上重建 $\Omega(k\log k)$ 次，其中 $k$ 是支路数，层数固定。需要继续处理旧标号压平后出现的大量短弧。

[单阈值归约](holy_grail_polylog/walk_gap.md)只要求固定源汇、只删边、一个距离阈值的在线找路。单位容量时所有显式路径的总长度至多 $O(m\log(2+\kappa m))$。一般容量可用动态森林或共享串接表达式。参考实现会重算距离，尚缺快速选择器。

[跨层共享容量](holy_grail_polylog/walk_slots.md)把跨至少两层的全部割贡献计入流值，只剩相邻层弧的误差。总容量 $M$、残量最大流 $F>0$ 时，预算 $O(\min\{n,M/F\})$ 足以取得逆对数比例。对指定的出边顺序和显式分层，一族简单无环图第一批就需要 $\Omega(m^{3/2})$ 条副本。

[单标号更新](holy_grail_polylog/walk_height.md)只用一棵动态森林和每点一个整数标号。单位容量时，每隔 $m$ 次过期刷新就重算全图的版本耗时 $\widetilde O(n+m^{3/2})$。第 7 节构造无重边有向图，使该规则要 $\Omega(\sqrt m/\log m)$ 次重算，最坏时间只差对数因子。下一步需要避免单个区域的失效触发整图更新。

[多尺度局部重算](holy_grail_polylog/walk_regions.md)按过期弧的头点计费，利用不同层级的标号余量限制互相干扰。对同一次执行，可用任意区域及其稳定时段的覆盖代价界定工作。旧全图重算下界的整个图族在这个版本上有近线性保证。第 6 节按出口分组给出先验界，仍缺一般残量图的低成本覆盖。

[连续出口下界](holy_grail_polylog/walk_waves.md)迫使统一初价的单向显式标号在内部总度至多三的无环图上改写 $\Omega(m^{3/2}/\log m)$ 次，允许任意区域树。[成对起点](holy_grail_polylog/walk_meet.md)将两侧独立计价，按真正涨价的距离计费，在该图族上得到近线性整数算法。对一般图仍缺少每点受影响范围的总界，先收束这条线。

## 绕行分割和多点修复

[绕行分割](holy_grail_polylog/pivot.md) 先求绕开一组内部点的最大流，再将这组点暂时合并。残量问题可拆成两个内部点不相交的子问题。展开后的真实最大值是收缩值减去未能修回的失衡量。第 4 节用每块的无序端点对数和对数权重限制递归总规模，仍需控制被拒绝的修复和无法分割的块上的直接求解工作。

[适用范围](holy_grail_polylog/pivot_examples.md) 第 1 节给出一次不限长度阻断后仍需 $\Omega(m^{3/2})$ 工作的按列合并实例，三个单点分割可在这族图上达到近线性。第 2–4 节分别检查两点失衡、重复使用几乎全部边以及必须同时处理大批中间点的情形。

## 静态消元与批量选择

[批量路径](icml_A_box_sdd_qp/barrier_batch.md)改用光滑对数障碍，直接求相邻采样点。相对步长为 $\delta$、当前有 $k$ 个变量时，每轮试算越过检测线的未选坐标至多 $O(k\delta^2)$ 个。[静态消元](icml_A_box_sdd_qp/barrier_reduce.md)把其余坐标的相互作用合并进图线性方程。选中部分仍是同类问题，常数精度的 Schur 补配合迭代校正就够用。

[串联下界](icml_A_box_sdd_qp/barrier_chain.md)说明只按当前试算越界的坐标扩充集合，可能要多项式轮。这针对一般递归输入，未排除预先选择或其他全局筛选。完整多对数时间仍缺总选择成本的上界。

[共端点筛选](icml_A_box_sdd_qp/barrier_screen.md)在所有非线性支路共享一个端点时，用带有衰减注入的辅助系统预选远端坐标，绕过顺次选择下界。允许任意连通线性网络，递归后仍满足条件。[有符号扩展](icml_A_box_sdd_qp/barrier_lift.md)还处理一类对角占优矩阵。同一文档第 3–4 节证明，一般网格子图的终点 Hessian 若直接替换为共端点模型并保持原弧坐标，双侧谱界之比可能至少与路径长度成正比。

[原变量全局筛选](icml_A_box_sdd_qp/barrier_primal.md)处理二次矩阵经给定正对角缩放后对角占优的目标，包含长路径差分矩阵。第 4 节给出两种求解器按块配合的充分条件，并证明固定分块谱逼近在长度为 $h$ 的两行梯形图上可能损失 $\Omega(h)$。

## 阻尼路径的计数和限制

[温和更换](icml_A_box_sdd_qp/barrier_retries.md)证明，当本轮加入者的归一化变量 $|w_i|\le1/2$ 时，剩余越界平方和至多降至原来的三分之一。[阻尼路径](holy_grail_polylog/barrier_damping.md)允许失败后回退，把一次采样中所有不同入选坐标的总数控制在 $O(k\delta^2\log(2+k))$，含误选。[图表示](holy_grail_polylog/barrier_diagonal.md)说明统一阻尼引入的有中心对角项怎样传给子问题。

同一份[下界证明](holy_grail_polylog/barrier_damping.md)表明，即使每条边独立选阻尼，只要还靠当前越界来发现下一批边，仍可能要多项式轮。总入选数和重复求解成本需要分开计算。

[改变耦合强度](holy_grail_polylog/barrier_coupling.md)在原串联例上每轮至少发现一半剩余负载。换成单位系数、无重边、等权星图的另一族递归输入，即使同时改变耦合强度和统一阻尼，按试算位移选边仍需多项式轮。第 6 节用环上的梯度和排除了该锚点直接出现在最大流根路径上的可能。

[根目标上的串联下界](holy_grail_polylog/barrier_root_chain.md)先证明原静态消元保持非回弧环上的线性项约束，再给出满足根费用规定的多重图。准确锚点、空集启动、保持反射对称的位移选边仍可能需要多项式轮。该结论针对指定的一步，不涵盖跨步预选、提前终止和任意预处理。

## 顶点残差与提前选边

[带符号的谱判据](holy_grail_polylog/barrier_voltage.md)从预测势的顶点残差直接界定所有边的势差误差。任一通过的尺度都给出逐边安全名单。它保留残差的正负抵消，允许总牛顿误差很大。[分离与限制](holy_grail_polylog/barrier_voltage_cases.md)给出通过谱检查而单个牛顿误差界失效的图族，小规模网格上两种判据的表现则很接近。

在[根目标的对称长链](holy_grail_polylog/barrier_root_chain.md)上，先预测源汇两点再用接地上界，可一次预选全部负载且只保留至多 $2h+5$ 条弧。仍缺一般递归输入上以多对数次试探得到足够小选集的保证。

[中心化判据与加权谱隙](holy_grail_polylog/barrier_centered.md)允许按任意顶点概率分布消去整体电势位移。若第 3 节的加权谱隙有下界 $\mu_0$，一次线性预测可以预选至多 $O(k\delta^2\log^2(2+k)/\mu_0)$ 个坐标。少数容量大或归一化系数大的边可以保留。第 6 节说明长环上即使任意选中心，单靠此预测的全图判据仍可能全部入选。

## 小谱隙区域与跨区电流

[按边分块](holy_grail_polylog/barrier_patches.md)用分块投影与全图投影的差度量跨区环流。移走整块时在全图上收缩，保留块上的修正空间维数不增加。[局部判据](holy_grail_polylog/barrier_patch_rules.md)把误差上界转成预选数，解决了上述长环的全选问题。一般图仍可能有很多独立的跨区环路。

[真实终点的重试界](icml_A_box_sdd_qp/barrier_true_tail.md)将重试次数限制在 $B_M+O((1+M)\log(2+k))$，其中 $B_M$ 只计预选后遗漏的、真实归一化移动大于 $M$ 的弧。[边界路由](holy_grail_polylog/barrier_boundary.md)在区内响应小且外部负载可留余量摊开时，按各区的最大能量控制这个门槛。

[三维网格](holy_grail_polylog/barrier_patch_grid.md)比较完整网格、强制分块和两条边连接的立方体。正面结果要求相应的权重或几何条件，尚未覆盖一般缺边网格上的全部采样步。

同一[真实尾部不等式](icml_A_box_sdd_qp/barrier_true_tail.md)还给出无条件的 $O(1+\delta\sqrt k)$ 次试算上界，允许任意大幅越界。此界仍不足以证明多对数时间。

[非线性链](icml_A_box_sdd_qp/barrier_fast_chain.md)在满足环约束的一般递归输入上给出 $\Omega(\delta\sqrt k/\log(2+\delta\sqrt k))$ 轮的例子。空集启动且只靠当前位移过线选边时，最坏轮数的上下界只差对数因子。一般图上的预选仍有空间。

## 一般图上的响应区间

[对数障碍的区间证书](holy_grail_polylog/barrier_reflect.md)给出不依赖共端点的检查方法。12 组网格实验的 7,599 个采样步中，全部通过数值检查，70,356 个远坐标边次均入选，多选两次。实验使用较大步长和稠密求解，不说明一般图的递归成本。

[删除和收缩](holy_grail_polylog/barrier_ports.md)把一组未知非线性支路的合并影响限制在两次图线性求解决定的区间内。[双侧杠杆筛选](holy_grail_polylog/barrier_leverage.md)不需预猜异常集合，入选数上界多乘一个有效维数。[三维网格上的分离](holy_grail_polylog/barrier_grid_gap.md)证明单靠这个杠杆规则会选入线性数量的边，即使同一步的区间证书可以不选任何边。下一步要控制区间无法认证时的剩余工作。

## 随机分段二次障碍的全局路径

[随机流路径](note_random_flow_path/random_curve.md)从已知环流出发，沿一个线性参数变化到可以恢复整数最大流的位置。对总容量 $U$、$P=\lceil\log_2(128(m+1)(U+1))\rceil$，在覆盖事件下，连续抽样的切换次数条件期望为 $O(mP^{3/2})$，包括同一阈值的重复穿越。关键是移除一项不改变它的接触时刻，可以把命中次数改写成同一条路径的能量积分。

[有限精度与动态接口](note_random_flow_path/curve_events.md)把随机位置和查询参数限制在 $O(P)$ 位，并给出按次定位的误差界。每次改变一条边的二次系数后，仍然需要快速找出全图最先违反的约束。[逐段精确检查](note_random_flow_path/checks/test_random_curve.py)与[三维网格实验](note_random_flow_path/evidence/curve_grid.txt)采用慢速实现。总时间目标仍开放。

[切换影响与多步传播](note_random_flow_path/curve_locality.md)把每层分成独立小项后，用电流投影的局部化界控制所有切换的相对影响。按接收边流速加权后，总和的条件期望仍为 $O(mP\log n)$。[三点反例](note_random_flow_path/curve_tail.md)排除了直接忽略小项的方案。待解决的问题是如何合并许多小影响，并低成本更新下一次切换的位置。

[整段切换筛选](holy_grail_polylog/curve_batches.md)从左端点同时预测所有坐标的可能范围，对已激活项删项时补偿梯度，使当前解不变。连续抽样下，自适应二分树的候选项和节点总数以常数以上概率为 $O(mP^4)$。接受后可在固定投影上联合计算端点，保留小项的累积。第 6 节给出单节点草图。[网格重放](holy_grail_polylog/evidence/curve_batches.txt)逐次核对区间覆盖。下一步要避免每个节点单独支付全图求解，并处理精度。

[批量有限精度](holy_grail_polylog/curve_batch_bits.md)只保护固定二分端点的激活状态，每个右端从原始系数重建方程。给出候选数量的离散化、草图误差余量和投影接口。总时间缺口仍在跨节点复用。

[真实变差预算](holy_grail_polylog/curve_variation.md)对任意不交区间同时计费，允许看完轨迹后划分。在[时间草图](holy_grail_polylog/curve_time.md)中从空集扩充局部坐标，同一段共用一次固定投影的主子矩阵，逐段新增坐标总数以常数以上概率为 $O(mP^3)$。倍增限制失败试算重复处理的切换数。[网格记录](holy_grail_polylog/evidence/curve_promote.txt)另列试算块数与草图次数。尚缺低成本的局部矩阵扩充、应用和外部行检查。

[可复用的首次越界查询](holy_grail_polylog/curve_guard.md)在每个窗口使用同一批预投影，沿真实轨迹同时控制所有自适应查询。监测边界和实际切换分开。窗口的监测坐标数与草图尺寸参数之和可向总变差计费。当前直接实现的预投影总时间仍可能达到二次量级。

[动态投影的区间平方和](holy_grail_polylog/curve_ranges.md)给出另一条条件归约。同步维护少量加权投影，只需单坐标和编号区间上的加权平方和。用两个端点之间的稀疏系数变化恢复位移，按时间树合并后稀疏刷新各边的间隙。更新、查询次数及接口之外的工作总量为 $m\,\mathrm{poly}(P)$。当前重点是实现这个动态接口。[网格重放](holy_grail_polylog/evidence/curve_range_grid.txt)只核对数值行为。

[任意在线更新的限制](note_random_flow_path/curve_online.md)表明，即使固定负载，每条弧只允许小幅增加一次曲率，通用接口也足以解在线布尔矩阵向量乘法。该障碍依赖 OMv 猜想。研究重点收窄到由真实参数路径触发的更新，或允许利用未来信息的联合求解。

## 低精度的单弧刷新

[局部二次近似](holy_grail_polylog/curve_anchor.md)允许偏离精确中心路径，按当前归一化偏移的高次幂随机挑选一条弧刷新。修改和时间推进总计 $O(NP^4)$ 次，终点统一恢复整数流割。证明分别使用最优值的增长和高次幂和的条件期望。四张[单位容量三维网格](holy_grail_polylog/evidence/curve_anchor_grid.txt)通过稠密模拟验收。还缺能在多对数摊还时间内找出并抽取大偏移坐标的数据结构。

[两端位移](holy_grail_polylog/curve_chords.md)给出了使用真实二阶导数的版本，把抽样转化为二进区间上的稀疏差估计。在短时间窗口中记录流量与剩余容量之比的对数，长度为 $k$ 的操作区间只需要报告至多 $k/(256P^2)$ 个坐标。参数十分保守。仍需近线性总时间的定位算法。

[从列抽样定位](holy_grail_polylog/curve_packets.md)给出快速混合的加权图和完整三维盒网格上的稀疏查询，以及在同一基准附近复用的条件。每次抽样只写一行，按行累计的二阶矩控制总工作。[完整网格](holy_grail_polylog/evidence/curve_packet_grid.txt)只存三个方向的响应表。直接用于区间时需要预先求得左端解。

[双向抽样](holy_grail_polylog/curve_duplex.md)从每个改写位置向左右两端独立抽路径，省去对每个左端点的完整求解。在一个共同基准可用的窗口里，总成本由操作数和加权改写数控制。权重之和线性。仍需建立一般图的快速基准抽样、有效期与加权改写总界。

[同步维护环流和对偶梯度](holy_grail_polylog/curve_pair.md)把时间推进改成对偶量缩放。每次刷新只向前作用一个投影列，未选弧的局部导数残差不动。每轮至多 $1024N$ 次刷新，只需多对数轮。第 6 节用输入次数的平方和给历史版本抽样计费，避开双向估计的列权重。仍缺一般图上的历史抽样、跨版本二阶矩和轮内尺度漂移控制。[四张网格](holy_grail_polylog/evidence/curve_pair_grid.txt)为稠密诊断。

[轮内尺度反例](holy_grail_polylog/curve_ladder.md)排除了固定时钟下整轮尺度比总为多对数的假设。即使在单位容量三维网格上，每次只改一弧并允许规定的轮末修复，也会有一轮出现多项式倍的变化。相邻两面供需的版本中，许多弧在同一轮受影响。第 6 节的整轮误差分析需要替换。

[当前列抽样与单向校准](holy_grail_polylog/curve_stream.md)允许一轮内尺度大幅变化。按运行最小值计量截断样本的误差，只有单位回升一倍时才需要额外读一次刚改写弧的单个标量。条件换成按输入当时次数计费的二阶矩，以及这些稀少校准的总成本。快速校准仍待实现。

[可行方向下降](holy_grail_polylog/curve_frame.md)直接更新真实环流和势差，给出按访问成本抽取联合方向的充分条件。单位网格上的双支路例子排除了显式扫描加全空间谱下界的统一保证。按六组压缩后，该例可直接解到终点。一般缺边网格仍缺低成本的方向选择或压缩方法。

[边界能量与持久化](holy_grail_polylog/curve_separator.md)通过两个版本的边界势差计算未改写块内部的位移平方和。给定深度和边界大小均为多对数的分解树，可实现两端差的抽样接口，得到这类图的近线性位操作上界。内部允许任意变权。一般图还需压低大边界的处理成本。

[基本环和基本割的联合下降](holy_grail_polylog/curve_skew.md)利用同一棵树的交叉项相消，把方向选择化为按当前权重控制总伸展。短游走可找到合格方向，动作按归一化绝对变化收费。静态选树和固定树上的操作已有实现方案，三张缺边三维网格完成了流割验收。一般图上还需控制自适应换树及相应查询的总时间。

[直接抽一条弧](holy_grail_polylog/curve_draw.md)按步幅倒数补偿抽样概率，以条件期望支付下降和全体弧的变化。用动态树和旧时间块读数器即可执行换树，不需要重登记旧路径、计算基本割价格或逐步验收。按曲率分档的最小生成树只剩一项总伸展条件。[立方网格状态反例](holy_grail_polylog/curve_draw_barrier.md)迫使这种树产生过长的路径，甚至使一步期望目标上升。尚未证明该状态可从初值到达。一般图仍缺沿轨迹的费用界或更好的选树方法。

[双轨道下界](holy_grail_polylog/curve_draw_rails.md)从直接抽样的实际初态出发。单位网格上，允许在多对数倍内自由改动曲率尺度并任意打破平局，最小生成树仍会迫使大量横档使用长绕路。安全执行需要超线性的累计绝对变化，该抽样过程以高概率碰到总伸展条件失效。此下界依赖每次只用一条基本环改变流量。

[成对换基](holy_grail_polylog/curve_split.md)允许一对弧同时改流量，只把净流变化沿树路传递。不同弧对可以按各自曲率分流，仍只需一次路径加。旧蛇形网格的坏状态只剩局部动作。一般图尚缺动态总伸展界。

[双通道下界](holy_grail_polylog/curve_split_rails.md)在单位网格上迫使直接横档的净流改变。局部同增同减与任意分流仍不足以救活上述近似曲率最小生成树。允许一个环同时使用多条树外边的方向仍然开放。

[随机平移的立方体](holy_grail_polylog/curve_boxes.md)给出多条树外边同时改流的方向。对整面供需的单位网格，若缺边均可短绕、普通弧对的较小曲率尺度彼此在多对数倍内，则每轮期望工作近线性。回弧尺度和同对两弧的尺度比可任意。一般轨迹仍缺普通边的多尺度处理。

[按方向分层](holy_grail_polylog/curve_aspect.md)在完整网格上允许纵向尺度远大于横向尺度，倍率可随时钟改变。反向查询直接抽取罕见命中的代表坐标，长线段和矩形割面按规范区间维护。仍需方向内部的尺度比有界。

[三轴独立尺度](holy_grail_polylog/curve_axes.md)进一步允许任意轴先合并，纵向尺度也可最小。按最终分离层抽净流动作，按两坐标的原像抽势差动作。仍假设每一轴内部的成对尺度在多对数倍内。

[同一轴上的分离](holy_grail_polylog/curve_axes.md)也会出现在完整网格的实际安全终点。源割饱和与内部四边环可让同向尺度相差至少边长的平方。继续推进需允许尺度随位置改变。

[逐截面路由](holy_grail_polylog/curve_slices.md)把每个轴的一维带权扩散分开处理。相邻点的共同概率质量局部抵消，反向用带符号的矩形割。[补偿抽样和动态换档](holy_grail_polylog/curve_slices_updates.md)允许同一轴的各个截面独立改变尺度，仍需同一截面内的尺度比为多对数。完整网格的分片条件尚未推广到任意定向和缺边。

[动态替代路](holy_grail_polylog/curve_detours.md)允许缺边和同一截面内任意昂贵的格边，只要求短路的最小瓶颈在每个截面内可比。换路时冻结已消耗的额度，正向的本边项仍留在实际边上。

[通用环割抽样表](holy_grail_polylog/curve_catalog.md)在任意图、固定尺度下给出近线性条目数的存在证明。每条记录只依赖一个输入坐标，可覆盖全部残差和逐边多对数倍的尺度偏移。尺度彼此可比时可显式保存方向并支付扫描费用。尚无近线性建表和一般换表算法。

[抽样表验收](holy_grail_polylog/curve_verify.md)只读最终的稀疏方向和触发记录，检查线性约束、绝对费用、两类方向的交叉误差和最小覆盖量。工作量为表长乘多对数。已在两份网格上核对完整表及四种故障。

[随机端点短环](holy_grail_polylog/curve_bridge.md)在快速混合图上构造单位尺度的环割表。只需在独立均匀端点图上覆盖逆多对数比例的边。固定端点条件下的游走方差同时控制所有环流方向。已有短环分解可给出 $m^{1+o(1)}$ 建表，近线性打包仍需解决。

[反向提取](holy_grail_polylog/curve_bridge_reverse.md)允许显式列为任意实环流。每列至多一次广搜，结合静态扩展图分解，得到独立端点图的部分短环打包、快速混合图的单位尺度建表、一般图剩余 $O(n)$ 边的短环分解之间的双向归约。尚未得到三者的近线性算法。

[同一输入的双侧投影](holy_grail_polylog/curve_joint.md)用静态正交投影绕开显式列。每次只按本弧读数抽输入，同时更新流量与梯度。任何时间段的净输入可由两端差还原，按二进区间合并即可支付反复触发。给出快速混合图上每弧相对各自代理漂移受限时的近线性算法。[慢方向修正](holy_grail_polylog/curve_joint_slow.md)允许多对数个任意慢的非平凡方向。大幅漂移与一般图稀疏投影尚未解决。

[抽样换档](holy_grail_polylog/curve_pivot.md)把代理偏差加入中心势，允许单弧在轮内跨任意多档。换档只改一个二次项及线性项，只需近似读数。第 4–6 节证明一般图的区间输出长度和换档计数。还要按这个预算实际定位变化。

[换档列与边界消元](holy_grail_polylog/curve_pivot_blocks.md)允许大叶块，只在某条弧首次换档时新建一列。块内的校正按实际输出能量收费，允许跨块同时换档。需要叶块的固定投影可快速应用、每轮每块换档编号数和块间边界为多对数。

[跨换档的局部平衡](holy_grail_polylog/curve_pivot_sweep.md)沿用点势，以二次能量支付所有监测行的恢复。单位三维网格子图上，统一相对割误差推逐弧读数误差可能损失 $\Omega(m^{1/3})$，即使检查所有割。保留能量计费，放弃只靠这一证书验收。

[一套电导的对数拥塞界](holy_grail_polylog/curve_balance.md)把加权电流局部化和 Brouwer 不动点结合，给出任意正容量下单套电导的 $4\ln n$ 竞争比存在性，电阻乘子总和至多 $4m$。允许容许宽度依赖加权中心。仍缺快速选权与沿轨迹维护。

[固定权重的短中心路径](holy_grail_polylog/curve_balance_path.md)证明存在一套总量至多 $2N$ 的对数障碍权重，整条路径可分为 $O(P^2)$ 个预定区间，每条弧两侧在区间内都只变化常数倍。给出短的权重证书和用静态拉普拉斯求解验收的方法。如何快速找到这样的权重仍然开放。

[独立端点的两条新边闭环](holy_grail_polylog/curve_forest_pack.md)给出一个可达到的上界。先用半数边固定森林，再用至多两条新边闭环，最优期望环数是 $\Theta(n^{2/3}d^{4/3})$，其中 $n$ 为标签数，$d=m/n=\lceil\log_2(n+2)\rceil^2$。允许每个中心同时服务不同树枝就可达到。要在这一模型中取得目标覆盖率，每环允许的新边数至少须为 $\Omega(\log n/\log\log n)$。

[逐步公开端点](holy_grail_polylog/curve_prefix_pack.md)把 $q=2^h$ 条新边拼成闭合候选，$q$ 为多对数时，近线性时间可在期望下覆盖 $m/(n^{1/(h+2)}\,\mathrm{polylog}(n))$ 条边。若每批结束后各记录的外端簇号在各自组内仍条件独立均匀，簇内位置未公开，二元拼接的上界在多对数因子内匹配，允许不等分和长短路径搭配。该模型要达到目标覆盖率，一次拼接的条数上限至少须为 $\Omega(\log n/\log\log n)$。利用端点相关性的策略仍开放。

[联合选择两次配对](holy_grail_polylog/curve_correlated.md)按两段路径的组合数抽样，删除冲突时不展开笛卡尔积。单点簇、候选长 $2\cdot4^j$、$j\to\infty$ 且 $j=o(\log d)$ 时，近线性期望时间内覆盖下界为 $d^{3j+2-o(j)}$，超过同长度逐批独立二元拼接的 $d^{2j+2+o(j)}$ 上界。这里 $d=\lceil\log_2(n+2)\rceil^2$。该结果只比较指定簇和信息条件，整体仍缺逆多对数覆盖。

[提前读取窗口](holy_grail_polylog/curve_lookahead.md)允许复制记录、内部端点提前公开和外端相关。若在提前固定几层时仍有一个外端的目标位难以猜中，且外端重用量为多对数，依然达不到所需覆盖。它没有排除用全部编号协调配对。

[全编号分层闭环](holy_grail_polylog/curve_layered.md)给出一个直接打包目标。在 $k=\Theta(\log n/\log\log n)$ 个有序边层中，高概率有 $(1+o(1))n$ 个闭迹，仅 $o(n)$ 个与其他候选共边。线性空间的显式定位能保住 $(1-o(1))kn$ 条边，时间仍为期望 $O(m+n^{3/2})$。

[单向摘要](holy_grail_polylog/curve_layered_messages.md)和[双向交互](holy_grail_polylog/curve_layered_dialogue.md)检查定位瓶颈。若按至多 $\sqrt n$ 个起点分批，各批不能免费共享私有查询结果，则即使允许多轮交互，找回逆多对数比例的此类候选也需要 $n^{3/2-o(1)}$ 位。全图一次计算、跨批联合访问和其他层序不受这一结论限制。

[全图共享路径表](holy_grail_polylog/curve_sieve.md)将层数放宽到 $k=\Theta(g\log n/\log\log n)$，其中 $g$ 趋于无穷且 $g=o(\log\log n)$。用期望 $m\,n^{O(1/\log g)}\mathrm{polylog}(n)$ 时间高概率保住 $\Omega(nk)$ 条边。第 4 节给出匹配到多对数因子的表宽下界，适用于预先固定二叉树、子表只读各自输入且逐条列出所用路径的模型。第 5 节将限制推广到按需拼接少量片段的表示。跨区间协调和一次查询拼接许多片段的算法仍有空间。

[指定点对的边不交路由](holy_grail_polylog/curve_requests.md)把同一时间界扩展到独立有向端点图上任意预先固定的置换。先混合真实需求和补充请求，按总负载筛选后才分回各需求，再用冲突撤回选出每对各一条路径。高概率全部接通，路径长至多 $k+1$，每条原边至多用一次。第 6 节给出包含预选原边的短环打包，仍需压低中间表的枚举成本。

[终点信息量与重放](holy_grail_polylog/curve_replay.md)允许中间层之间任意协调。若最终小表只允许每路拼 $o(\log n/\log\log n)$ 个片段，要接收常数比例的随机请求，构造时每条接收路径平均须获知接近一个终点编号的信息。只传入选者的终点和位图即可达到。完整编号可以直接读取，此界没有排除近线性算法。

[分组找短环](holy_grail_polylog/curve_block_stream.md)把环长放宽到 $O(\log^2 n)$，每层只用两倍标签数的边。按第一段低位从两端分别枚举，每次只存一组，空间 $O(m)$，时间 $m\,n^{(1+o(1))/\log\log n}$，对数以二为底。以 $1-n^{-1+o(1)}$ 概率打包 $\Omega(n)$ 条原边。第 4 节通过六条相连候选控制固定顺序贪心，第 6 节解释为什么累计列出的路径仍然太多。

[随读入更新的森林](holy_grail_polylog/curve_chrono.md)允许重连和少量冗余边。若每个跨前缀的输出环只能使用当时仍保留的旧边，即使各前缀比森林多出 $n^{0.99}$ 条边，也无法在多对数环长下取得逆多对数期望覆盖。还允许根据全部第一端预排序。

[自适应选择下一条边的起点](holy_grail_polylog/curve_predict.md)也受上述覆盖限制。每个新终点揭晓前，用两种时间窗口和唯一接续关系预测短闭合可能命中的点。允许读取旧记录作为决策依据。若已离开可用图的边能重新参加未来闭环，证明失效，第 6 节给出一条这样的二边环。

[两组固定连线上的在线选路](holy_grail_polylog/curve_router.md)给出一次建表后可自适应选点对的构造。完整边不交表上，任意在线部分置换的原边拥塞至多 $17\lceil\log_2 n\rceil+1$，每删一条原边至多增加 $8\lceil\log_2 n\rceil$ 的累计拒绝预算。逐位选择中转点，在线操作为确定性多对数时间。允许放弃受损的旧路。建表仍用指定点对算法，时间未达到近线性。

[平均出度为二的随机层](holy_grail_polylog/curve_overlay.md)把建表推广到快速混合无向图。每轮让一条指定连接以常数概率接通，再用独立轮补齐。对任意固定正整数 $C$，在原密度的独立端点图上可用 $m n^{(1+o(1))/(C\log_2\log_2 n)}$ 时间、多对数倍线性空间取得逆多对数覆盖。此处输出无向短环，环长和覆盖率的对数次数依赖 $C$。仍须消去枚举组数的超多对数因子。

[共享着色和顶点集合](holy_grail_polylog/curve_palette.md)允许看全图后向所有局部路径表发一份公共指令。在接近最短的固定层序上，近线性表恢复逆多对数比例闭迹，每条约需一个顶点编号的信息。第 7 节只给每层的参与顶点集合，不给边号，以逐层唯一匹配恢复 $\Theta(n/\log n)$ 条闭迹。集合的存在性证明先用了已知闭迹，直接找到这些集合仍然开放。

[带噪顶点集合](holy_grail_polylog/curve_signal.md)把相邻分岔隔开 $L$ 层。给定每个位置一次条件独立读数，真、假位置取一概率为 $\alpha>\beta$。用二进相对熵计，固定参数下 $LD(\alpha\|\beta)>1$ 时短窗口可以近线性地恢复几乎全部候选，$<1$ 时局部表达不到这一恢复量。读数仍是额外输入。

[原图上的随机符号估计](holy_grail_polylog/curve_probes.md)检查一种生成读数的尝试。若每个起点只能在前看窗口读取整圈路径矩阵的多对数份随机符号乘积并沿一条路走，期望至多找回 $n^{1/2+o(1)}$ 条一圈闭迹。允许跨层共享并公开探针向量。限制没有覆盖读取乘积的中间结果或全图联合决定。

[全图标量恢复](holy_grail_polylog/curve_hessian.md)给出方向 A 的一个充分条件。若能近线性构造一个与闭迹多项式有足够相关性的算术电路，用多对数次混合二阶导数的向量积，即可批量找回并打包逆多对数比例的原边。第 5 节把信号要求写成稀疏行列式的均方逼近目标。目前保证信号的半程建表仍需 $O(n^{3/2}\,\mathrm{polylog}(n))$ 时间。

[端点秩下界](holy_grail_polylog/curve_endpoint_rank.md)允许看完全图再给每个端点配向量。若每条路径的系数仅取首尾向量的内积，达到上述信号规格需要至少 $n^{1/6}/\mathrm{polylog}(n)$ 维，限制系数位宽时提高到 $n^{1/4}/\mathrm{polylog}(n)$。允许系数依赖路径中间的边时，这个论证不再适用。

[区间谱估计](holy_grail_polylog/curve_interval_norm.md)把任意连续 $\ell$ 个独立二出边层的路径条数矩阵减去实际列均值，谱范数同时至多 $2^{\ell/2}\mathrm{polylog}(n)$。[区间秩下界](holy_grail_polylog/curve_interval_rank.md)据此允许在中点任意配对。若在连续 $\ell$ 层只原样传播向量，区间前后可依全图选择向量作内积，那么达到信号规格需要至少 $2^{\ell/3}/\mathrm{polylog}(n)$ 维。因此多对数维下每隔 $O(\log\log n)$ 层就要利用一次中间信息。

[稀疏位置标记](holy_grail_polylog/curve_marks.md)给出已知见证时相同量级的介入间距，只需在相应边界给出顶点集合。给定每条目标闭迹每隔 $O(\log\log n)$ 层至少一次的标记，允许平均每条 $O(\log\log n)$ 个定向误报，还可叠加满足短岔路联合概率界的相关背景噪声。寻找这些标记的近线性算法仍然缺失。

[无提示交替标记](holy_grail_polylog/curve_stagger.md)把两种密度的顶点集合交替放在固定边界上，从原图直接生成候选。$a=\lceil\log_2 n\rceil$，$a\le k\le a^2/8$。用 $O(m+nkG)$ 时间、$O(m)$ 空间，高概率打包长度至多 $k$ 的有向简单环，覆盖 $\Omega(nG/W)$ 条原边，其中 $1\le G\le W$，$W$ 的精确取值见文首。取 $k=\lfloor 6a/5\rfloor$，单组在线性时间覆盖 $\Omega(n^{3/5}\log n)$。即使把 $k$ 取到上限，$W$ 仍超过多对数。

[有符号局部特征](holy_grail_polylog/curve_feature.md)允许每个区间给出任意局部子空间，读完全图后再选组合系数。只要所有拼接项均计入平方和，得到的有效闭迹数仍受上述 $W$ 限制，差多对数因子。第 4–5 节允许向各区间传入全图消息及子空间投影误差。仍须研究能在计算子空间时利用区间外数据的办法。

[共享候选终点](holy_grail_polylog/curve_switch.md)允许建表前联合读取几乎全部数据。指定层的每条边有两个候选终点，整层只藏一位。层数为 $\lfloor\log_2 n\rfloor$，两侧均分 $b$ 个开关，各侧只读自己实际选择时，要保住逆多对数比例，交给拼接的半程表宽度为 $n2^{b/2}$，差多对数因子。联合枚举能比逐设置重算省约 $2^{b/2}$ 倍半路径搜索量，预处理仍贵。

[不平衡树与稀疏开关](holy_grail_polylog/curve_switch_tree.md)把必要条件推广到多对数层数。每隔 $\lfloor a/(\log_2 a)^5\rfloor$ 层才留一个共同选择位，$a=\lfloor\log_2 n\rfloor$，其余全部公开，仍能迫使预先确定的区间树使用超多对数倍线性宽度。第 7 节允许额外比特询问和逐候选改变树形。实际开关直接参与所有区间的计算时不受此限制。

[沿有向路径打包](holy_grail_polylog/curve_corridor.md)在独立端点图上直接建路径，按组对分桶，在较少出现的区间端点限制高位，再用独立的边批次替换已使用的路径。草稿给出 $O(m)$ 时间和空间，高概率输出点不交有向简单环，覆盖 $\Omega(n)$ 条原边。环长为 $2^{2\sqrt{\log_2 n}+O(1)}$，**仍未达到方向 A 的多对数长度**。第 5 节限制局部后继交换，第 6 节给出特定完整表期望预算下相差多对数因子的长度下界。

[随机双出现序列](holy_grail_polylog/curve_chord_switch.md)把方向 A 变为给每条随机弦选三种接续之一，只需让期望闭迹数达到 $N/\mathrm{polylog}(N)$。这等价于在弦相交矩阵中选主子矩阵并改对角，使二元零空间维数足够大。完全离线最优值的期望为 $\Theta(N/\log N)$。每步自选位置询问其配偶、只允许 $W$ 条已知弦暂缓决定时，期望至多 $O(\sqrt{N(W+1)})$ 条，分段构造只差对数因子，但大 $W$ 时仍缺近线性算法。

[批量缩短旧环](holy_grail_polylog/curve_ring_batch.md)研究给 $k$ 个长 $L$ 的点不交旧环加 $dn$ 条独立随机边，$n=kL$。在文中的长度和密度范围内，只用所选旧环的顶点，要让环数增加且所有环都缩短，需要一起处理 $\Theta(k\log n/(dL))$ 个旧环。达到该规模可同时分组，输出点不交、长度至多一半的新环，保留常数比例覆盖。第 2 节另证随机接续的多环分量门槛，第 4 节接入路径构造。反复广搜的成本仍然过高。

[圆周上的分批游走](holy_grail_polylog/curve_circle_walk.md)直接处理固定圆周加随机完美匹配。对任意固定 $\epsilon>0$，草稿给出 $O_\epsilon(J^{1+\epsilon})$ 时间，在 $2J$ 点上高概率选出 $\Omega_\epsilon(J/\log J)$ 个点不交、长度 $\Theta_\epsilon(\log J)$ 的简单环。第 7 节把旧环每组反复广搜降到 $O_\epsilon(t^{1+\epsilon})$。第 8 节只用 $48n$ 条独立端点边，保留 $\Omega(n)$ 覆盖。取增长的分层深度，可同时得到多对数长度和 $n^{1+o(1)}$ 时间，仍有超多对数的枚举成本。

[按中点置换入槽](holy_grail_polylog/curve_fold.md)给常度、常谱隙无向图建立共享游走表。对 $n=2^a$ 个点，期望 $n\,\mathrm{polylog}(n)$ 建表时间，可为自适应部分置换每对返回 $O(\sqrt a)$ 个引用，并可不展开回算净流和总用量。实际长度和负载上界仍为 $2^{2\sqrt a+O(\log a)}$。第 7 节回到圆周和独立端点图。第 8 节在平衡分组、桶内独立均匀置换和逐层会合下，证明即使改变留点比例和置换份数，完整游走的最大实际负载仍至少 $2^{2\sqrt a-O(\log a)}$，包括给预留边找回程。该下界不涵盖擦圈后的路径。

[跨记录提取短环](holy_grail_polylog/curve_seam.md)可以从任意长的共享游走取出小的非树边集合，再任意配两段并经森林连接。给定近线性个多对数大小的集合，可在近线性时间用长度至多 $2L$ 的边不交环击中这类所有长至多 $L$ 的环，$L$ 为多对数。第 4 节证明若建表时每条新边仍有一个端点独立均匀，最多期望得到 $n^{2/3}\mathrm{polylog}(n)$ 个边不交环。读完全图再建表时的覆盖仍待证明。

[端点未公开部分的影响](holy_grail_polylog/curve_suffix.md)允许先看所有第一端再选森林和记录。若给定公开部分后各第二端仍独立，单点概率至多 $1/D$，两段模型最多期望得到 $n D^{-1/3}\mathrm{polylog}(n)$ 个边不交环。第 3 节给出差多对数因子的构造，第 4 节在 $D\ge n^{3/4}$ 时只需近线性时间。多对数 $D$ 时仍缺近线性同色连树算法。第 5 节另给出建表前额外信息量的上下界。

[同色连树](holy_grail_polylog/curve_monochrome.md)先在每色内生成独立随机边，再自选组员和父点。给定快速混合无向图，$G$ 种等大颜色，$h=O(\log\log n)$ 次拼接，期望时间 $O(m+n G^{1/(h+1)}\mathrm{polylog}(n))$，输出路径长度和点负载均为多对数。第 5 节接回独立端点图，第 6 节在逐批保留端点独立性的模型中给出相差多对数的限制。$\log G=O((\log\log n)^2)$ 可近线性连树，目标覆盖所需的 $G=n/\mathrm{polylog}(n)$ 仍超出范围。

[同色连树只用一份中间图](holy_grail_polylog/curve_reuse.md)让所有轮次共用中间边，只更换首尾两层。原密度内即可直接生成同色独立虚边，最终首末边独占，中间边重用至多多对数次。第 6 节接回方向 A，工作空间 $O(m)$，用时 $O(mW)$。多对数 $D$ 时仍有 $W=2^{\Theta(\log n/\log\log n)}$ 个组需要展开。已省去原始样本中的这个因子，仍缺批量定位有用路径的方法。

[末层的隐藏位](holy_grail_polylog/curve_midpoint_bits.md)允许读完所有中间层，只藏末边颜色最高的 $v$ 位。为接通常数比例的同色路径，若不提前通信，须保留 $\Theta(N\min(2^v,U))$ 个首边和会合点的组合，$U$ 是半程表每点平均行数。第 4–5 节给出提前通信量的上下界。读完高位才定位的算法不受这项限制。

[可更改的平衡请求](holy_grail_polylog/curve_color_routes.md)在独立端点有向图上共用中间层。每点可以请求从指定颜色来的路径，每色请求数至多为色类大小。一张好表同时适用于所有合法请求子集，逐次撤销或替换时最多重写 $O(\log N)$ 条旧路。预给目标色低位、留至多 $\log_2 U$ 位待定时，更新只需多对数时间。原密度可以容纳全部试验，首次建表仍有 $W=2^{\Theta(\log N/\log\log N)}$ 因子。第 6 节接回方向 A。

[半程负载和全量列表](holy_grail_polylog/curve_frontier.md)用路径重数的高阶矩和从中点反向展开，证明每个点对每种请求色的完整列表同时只有多对数条。可以取消逐项截断，把整张表的失败率降到任意固定逆多项式。剩余成本在于找到这些稀少的配对。

[首尾分别计算](holy_grail_polylog/curve_separated.md)只把两端各自的高位字隐藏，取值数为 $V\le U^2$。给每条边公开随机相位，对中心化路径和保持常数相关性，两侧分别计算再做内积需要 $\Theta(NV)$ 项。允许动态键查表，联合计算只需期望 $O(NU)$ 条半程记录。这项秩界不能排除更快的联合算法。

[内部边的全量负载](holy_grail_polylog/curve_edge_load.md)回到每层独立均匀抽边。即使不筛候选，每个真实编号也同时仅在多对数条完整候选中出现。事后任改一条边，改动的完整候选和打包维护量均为多对数。更新全部开放表仍需 $\widetilde O(W)$。第 6 节还给出预定位置独立重抽的长期保证。

[预测中间编号的一位](holy_grail_polylog/curve_one_bit.md)直接定位上述分层闭迹。只要每个首编号输出一位，平均猜中隐藏闭迹的中间编号落在哪一半的概率比随机高逆多对数，即可用多对数次整图重抽找回足够多的完整闭迹。预测误差允许任意相关。对该候选族，找环也能反过来预测。第 7 节排除缺少整层交互的线性统计量。第 8 节的常数优势基线仍需 $\widetilde O(NW)$，缺近线性弱预测器。

[开放区间谱估计](holy_grail_polylog/curve_open_spectrum.md)在近线性时间内给每个对齐区间的每个低位类构造一个秩一近似。用两端各 $w$ 层的路径数即可，谱误差至多为平均行和的平方根乘多对数。即使允许保留块大小除以多对数个方向，也有平方根量级的误差下界。

[弱预测的分批成本](holy_grail_polylog/curve_bit_batches.md)只把一个分界点的两列标签分给两侧。若批内可任意交互，批间不能复用通信，最多每批 $B$ 个首编号，在第一个基础段边界达到逆多对数预测优势的总通信位数为 $N\min(W,1+N/B)$，差多对数。第 7 节允许共用上面的全部秩一因子和第一段终点以外的整张图，也不足以弱预测。全图联合读取原始标签仍开放。

[多层开关联合建表](holy_grail_polylog/curve_many_switches.md)给 $R$ 种整层选择同时求短环打包，开关位置任意。高度 $h=\log_2\log_2 N+\log_2\log_2\log_2 N-O(1)$，$1\le R\le 2^{\lceil(\log_2 N)/h\rceil}$ 时，期望总时间 $\widetilde O(N(NR)^{1/(h+1)})$。第 4 节给出区间独立列具体路径时的匹配下界。上限处每版平均近线性，各版之间允许共用编号。单图时间仍未达标。

[终点重复检测](holy_grail_polylog/curve_row_weight.md)在普通随机二出边图上只问每个根展开 $d$ 层后有没有重复终点，$d4^d=\Theta(n)$。只需区分全异和恰有一对相同，容许平均 $O(n/d^2)$ 个错误，常数见正文。用 $1+6(d-1)$ 次非自适应查询和近线性额外时间，可在单图上打包长度至多 $2d$ 的简单环，期望覆盖 $\Omega(n)$ 条原边。二元矩阵乘积的行重模四也足够。仍缺近线性计算这些位的算法。第 6 节限制单根摘要，第 7 节给出全图稀疏二次型。

[末层双向探测](holy_grail_polylog/curve_slot_probes.md)允许所有根一起解码行重。将末层相等槽对按序记为三角矩阵，一次探测同时返回它和转置乘同一向量的结果。任意联合解码需要且只需 $\tfrac12\log_2(nd)+O(1)$ 次预先选定的探测。即使允许联合使用全部坐标，二元域仿射解码也需要 $\Omega(n/2^d)$ 次。末层分组能近线性重建，计算所有根的答案仍花 $O(n2^d)$。

[共享前缀的配对索引](holy_grail_polylog/curve_pair_index.md)从末槽对直接定位共同起点，复原两条路并验收。前缀固定，$R$ 份末层的建表与查询期望总时间为 $\widetilde O(n2^d\sqrt R+nR)$。两侧任意重叠分组、允许误报、完整扫描键与记录的模型下匹配到多对数。第 5 节处理部分提前停止。单份时间仍有 $2^d$ 因子。

## 按列分割与合并

[分配归约和全树计费](holy_grail_polylog/hall_split.md) 将一次最大流化成一次带容量的分配。先把右侧未用的额度移到边界，再交给左侧。第 4–5 节用点序给出全树修复轮数上界，固定顺序可在求解前算出参数。

[正例与限制](holy_grail_polylog/hall_limits.md) 第 1 节给出旧版逐轮扫描需 $\Omega(m^{3/2})$、新版达到近线性的图族。第 2 节的两张图右表相同，左侧要求相反的选择。一次不限长度的阻断可以解决两图的根合并。第 3 节还给出任何点序下计费参数都至少为线性的图族。一般图上仍需控制阻断后的剩余修复工作。

## 按流量上界收缩多个区域

[阈值扫描](holy_grail_polylog/budget_shore.md) 为每个点一次算出允许的最大流量预算。不同区域可以使用不同上限，即使全部入口不能同时送满，也可替换成一个限流点。发现、替换、整数恢复各用 $O((m+n)\log(2+m+n))$ 工作，余图求解另计。

[适用范围](holy_grail_polylog/budget_examples.md) 第 2 节给出旧版两端都不能收缩且需 $\Omega(m^{3/2})$ 次标号改写的图族，新版在该族上达到近线性。第 3–4 节展示一条额外弧使严格阈值收缩失效，以及利用总量舍入仍能直接求解的情形。一般图的收缩比例和初始流缺口仍无统一保证。

## 局部更新和端点收缩

[跨阶段维护](holy_grail_polylog/local_reversal.md) 用入弧堆维护最短路树，从汇点按需取弧阻断。总工作为 $O((m+n+P+Z)\log(2+m+n))$，其中 $P$ 计实际送流的残量份数，$Z$ 计标号增加的点及其出度。即使不同块的首次撤流距离彼此不同，也能在共享稠密入口、每块只有常数个单位入口的图族上达到近线性。

[端点收缩](holy_grail_polylog/shore.md) 用一次多源阻断寻找能接收全部入弧容量的汇侧区域，并在反图对源侧再做一次。第 3 节给出显式维护距离的 $\Omega(m^{3/2})$ 慢例，第 4 节证明先收缩可在这族图上达到近线性。一般图上仍须控制收缩后 $P+Z$ 或减少逐点更新。

## 单次分割与容量缩放

[精确合并](holy_grail_polylog/scale_merge.md) 只求两侧各一个最大流。原图最优值等于跨弧共同用量加未匹配端点的残量最大流。可以复用逐位翻倍后的父流，并在同一距离窗口内阻断多种长度的路。容量介于 $C/2$ 和 $C$ 的两入两出图只需在根做每位至多八轮，覆盖下节割表反例的这一特例。

[随机平分的限制](holy_grail_polylog/scale_limits.md) 给出单位容量有向无环图。即使源汇间有 $k$ 条内部点不相交的路径，随机切分后双向紧阻断的逐轮全扫实现仍以至少 $1-2^{1-k}$ 的概率花费 $\Omega(m^{3/2})$。同一族原图上，一次不限长度的阻断可直接完成。

[按批次撤流](holy_grail_polylog/reversal.md) 让同轮产生的反向余量共用一张副本图，证明了距离严格增长和基于净输入的工作界。它能合并长段撤流。多次切换方向的图族仍可使固定选路、全图同步的版本在 M49 的四分之一流量目标上耗费 $\Omega(m^{3/2})$。

## 边界割表与整数流恢复

[确定性求解器](holy_grail_polylog/cut_factors.md) 在原容量图上合并局部割表，用端口交换增广，最后逐层还原整数流和等值割。给定删去 $k$ 条额外弧后的宽度 $w$ 消元序，时间为 $2^{O(w)}(n+m+(k+1)^2)$ 乘多对数因子。[交叉弧反例](holy_grail_polylog/wide_guards.md) 整族有宽度四的消元序。一般图上未控制剩余交换图的规模。

[批量端口交换](holy_grail_polylog/cut_batches.md) 将剩余部分归约到普通有向图的可行流近似。子图按端口对建弧，每批用剩余割容量限制共同负荷，再舍入到精确整数流。单弧分块可能把原图原样交回，仍须控制收缩率。

[收缩限制](holy_grail_polylog/cut_obstruction.md) 给出每点恰两入两出的图族。允许任意显式割表分块，只要总建表成本为近线性，从零流出发并保留全部正交换弧，第一次普通流调用仍可能保留几乎全部弧数。容量接近时，相同支撑限制适用于任意可行起流。该结论只针对这套归约。

## 多对数研究分支 · 失衡修复与随机轮数

[价格修复](holy_grail_polylog/price_repair.md) 和 [批量移势](holy_grail_polylog/price_batch.md) 给出从规定起势出发的递归候选算法。零约化费用边上的最小失衡可以压到至多五倍环秩条弧。每次移势以真实收益和下一轮失衡验收。对任意起势得到总误差的平方根轮数界。[分叉反例](holy_grail_polylog/price_barrier.md)否定了该固定版本的统一多对数轮数猜想，即使使用独立随机费用也存在限制。第 5 节的递归计费仍可复用。

[有限半径更新](holy_grail_polylog/price_radius.md) 在单对失衡点且各块只有一个单位入口或出口时精确优化有界移势。在反例的高概率事件上，它能一步越过原来的受限区间。尚未证明一般图的多对数轮数。[有限尝试程序](holy_grail_polylog/checks/recursive_price.py) 保留原版用于复核，用 `radius=True` 选择新版本，超出预算会返回未决。

[多源多汇更新](holy_grail_polylog/multi_price.md) 用双向距离筛边，在树块或小端口块上精确优化有界移势。半整数半径可直接恢复整数最小失衡点，连续精确步的最优值仅依赖累计半径。用 `multi=k` 开启。大容量有环块上的进度仍未控制。

[串并联消元](holy_grail_polylog/price_series.md) 在二度消元可清空的块上按边际费用批量恢复流与势。[加宽出口和交叉弧](holy_grail_polylog/wide_guards.md) 分别给出多源多汇版、串并联版的随机轮数下界。这两版都不能直接满足递归所需的统一成功率。下一步需在消元后仍有分叉的核上控制实际工作量。

### 静态判别和限制

[低权边与有向可行性](holy_grail_polylog/light.md) 第 1–5 节用整数供需将一次选割或解码化到环秩大小的有向问题。第 6 节给出允许少量额外边的提前恢复。第 8–9 节说明即使给定阶段数值保证，也不能直接推出小环秩，任意此类快照上的快速高权可行流恢复器已经能判一般最大流值。未排除利用真实轨迹的动态算法。

[第 10 节](holy_grail_polylog/light.md) 进一步给出条件归约。在 $\lambda r\ge 2^{22}bm$ 达到阶段保证即可递归恢复完整流。每次尝试至多解一个边数小于原图四分之一、总容量至多六倍的子问题。如何在多对数摊还开销内得到所需的粗势仍开放。

[原图上的直接归约](holy_grail_polylog/direct.md) 将求势目标写成有固定源汇势差的有向分段线性函数。对任意势的总环秩界用网格计数。所需的是总加性精度，求势复杂度仍开放。

## 单链对偶割算法 · 待独立审查

**建议从[固定版本](maxflow_single_chain/end_to_end.md)开始复核。** 第 1 节固定算法，第 2–4 节核对势步、建表和查询，第 5–7 节给出同一执行前缀的概率、成本和原图验收。第 8 节列明证据范围。该稿使用保守窗口预算，下面各可选优化不需要同时采用。纸笔论证仍待独立复核。

[M139](maxflow_single_chain/deadline.md) 给出 [M137](maxflow_single_chain/attempt.md) 的显式参数和有限重试。若单次尝试的推导成立，期望及高概率时间均为 $O(n)+m\exp(O(\sqrt{\log m\log\log m}))$。所有失败档用完后按最短增广路求解，仍保证终止。

**单缓冲定参。** [M279–280](maxflow_single_chain/table_work.md) 第 8 节从稳定单点割得到每次全建至多 $34\log_2 S+6$ 个权重档。配合 M151 和 M165 可显式取 $P_0=O(C^{13})$。主指数不变。

**跨层表计费。** [M263–276](maxflow_single_chain/table_work.md) 把逐批换根、缓冲刷新、块内删边、跨层传递和顶层改权接入 M189 与 M262。关联探访和点高扫描只在整链外加一个多对数因子。另由 M277–278 得单次全建容量的充分条件。仍需给出具体数据结构如何生成这些记录并满足各项单价。

**整数转运恢复。** [M254–262](maxflow_single_chain/recovery.md) 从无并列和末阶段目标构造基本割，用 $2s_e<1$ 准确识别支撑，并在该支撑上恢复原供需、原费用的整数最优转运。所需前提包括扰动问题存在最优流、M102 的阶段界和程序拒绝出口的分类。映回原图与程序实现仍需核对。

**单次尝试的统一证明。** [M235–253](maxflow_single_chain/execution.md) 只用一棵随机树，同时计入逐层升级、后缀恢复、静态错误、读数和超时。从实际费用扰动推出隔离界。给定逐步记录与正常叶验收覆盖，重试率至多 $1/4$，满足预算的外部时限下失败率至多 $3/8$。仍须核对一般输入的执行记录、原图解码及操作成本。

**选树与阶段证明。** [M216–234](maxflow_single_chain/tree_record.md) 从分区和父指针记录推出整轮费用与例外数，用整数乘权和重定根后的森林构造 M147 的抽轮。另从静态路径极值、删边和移势记录构造 M146 的一层无候选前缀。仍须证明这些记录和转发分布来自同一次真实执行。

**静态分解。** [M201–215](maxflow_single_chain/static_node.md) 从真实多重图、平均历史和独立符号定义递归风险，推出每个结点的误收概率至多 $N_*^{-8}$。已连接低势、外端口、静止高度和输出扩展率，另给出递归树总切边和访问量。M251–253 已接上符号分布，剪枝队列的实现仍需审查。

**从执行前缀到单次期望。** [M186–196](maxflow_single_chain/prefix_work.md) 把逐弧改缓存、请求转发、窗口重建、表工作和静态错误预算接到单次重试界。可选择在 $2kP_0$ 处停止，末图查询开销为 $k^3$ 乘多对数。M247 沿用这一计费接口，合并后的版本仍须核对图构造及数据结构单价。

**移出分支。** [M197–200](maxflow_single_chain/sweep_cut.md) 从精确投影的低能量判据推出最小合格阈值的存在、大小、割宽与捕获量，并接入 M195。

**剪枝和末图。** [M174–178、M185](maxflow_single_chain/heights.md) 用点高之差直接计算边流，整行扫描的费用由势降支付，允许任意平行度。[M180–182](maxflow_single_chain/checkpoints.md) 让静态分解能用独立投影提前停止。[M183–184](maxflow_single_chain/terminal.md) 用最短增广路给出违反割或运输证书。联调结果见[第 16 节](maxflow_single_chain/integration.md)。

**可提前读取最小割。** [M171–173](maxflow_single_chain/read_cut.md) 在 M102 已达阶段目标且 $\lambda R\ge128bm$ 时，只读原图点势就能取割。即便费用隔离失败也成立。此结论不恢复流，未知阶段误差时仍须用等值流验收。

**森林选割简化。** [M162–164](maxflow_single_chain/paths.md) 将每层的查询化成静态路径数组的两个极值和一个堆，免去动态最近公共祖先和树路加法。全局移势保留一棵游程树。另见[从零势求解](maxflow_single_chain/integration.md)第 15 节。

**静态表缩小。** [M165–169](maxflow_single_chain/targets.md) 对任意退点顺序只对被选中的行求和。独立抽样所需的目标度数由 $O(b^2h^3/\delta^2)$ 降为 $O(bh/\delta^2)$。在 M151 和 M152 下窗口参数可取 $P_0=C^{14}$。选割参数 $J$ 仍随层数连乘。

**选树行界改进。** [M160–161](maxflow_single_chain/ranked.md) 让锥形搜索按当前质量选择门槛，沿递归支付质量档的下降。单轮加权树距的系数从 $O(\log^3 S)$ 降到 $O(\log^2 S\log\log S)$。可降低 M139 的矩参数，深度连乘仍在。

**读数器简化。** [M154–159](maxflow_single_chain/boundary.md) 只维护当前势森林和每个时间块的首次切边记录，用异色代表直接找原弧。可取消多份起点森林、日志重放和临时双色星。仍用分档动态连通性。已验证未报告时的缓存误差和整次尝试的条件期望计费，见[逐块测试](maxflow_single_chain/checks/test_boundary.py)。

**可选的单缓冲版本。** [M152–153](maxflow_single_chain/flat.md) 用一张只删边的表和精确缓冲替代二进制进位。整表刷新可以多花 $k$ 倍扫描工作，子层只接收输出净差。[M170](maxflow_single_chain/flat.md) 从两次换根减半推出投影编辑次数。按 M126 和 M136 的前提，已机证这个因子不会随层数连乘。复杂度主指数不变。

**静态分解的改进。** [M151](maxflow_single_chain/moments.md) 用四阶矩分析实际选出的分支，精确版和固定精度版都只需 $O(\log^3 N_*)$ 轮，原为 $O(\log^4 N_*)$。可降低窗口预算，仍需解决选割参数的深度损失。

**[M144–150 的跨模块证明](maxflow_single_chain/chain_proof.md)** 已从森林父指针、逐割测试及有限条件分布推出阶段越界概率上界，再与首错前成本合并。均匀抽轮的逐边均值可由截断行界推出。仍需独立审查图构造、动态维护、程序到历史的对应及总时间。

**当前优先复核 [M137](maxflow_single_chain/attempt.md)。** 沿用 M123 的主指数，用 [M136](maxflow_single_chain/frozen.md) 的静态样本和误差退点替代整行重抽。每个块只抽一次，任意退点次序的累计误差由静态割界推出。读数每块只用一次平移。M137 分开计算首错前的期望工作、超时和隔离并列。仍需动态连通性、整数推流剪枝和随机重装。

| 当前证明顺序 | 机制 | 需要复核的关键结论 |
|---|---|---|
| 1 归约 | [M101](maxflow_single_chain/tight_tree.md) · [M102](maxflow_single_chain/shift_dual.md) | 原点供给取入容量，阶段目标足以恢复紧树，最终验原图流割等值 |
| 2 森林 | [M113](maxflow_single_chain/cones.md) · [M160](maxflow_single_chain/ranked.md) · [M216–234](maxflow_single_chain/tree_record.md) · [M103](maxflow_single_chain/rooted.md) · [M126](maxflow_single_chain/local_roots.md) · [M162–164](maxflow_single_chain/paths.md) | 选轮前固定比较势，额外切边不增加树矩，旧根不移动 |
| 3 近似表 | [M99 第 1、4 节](maxflow_single_chain/butterfly.md) · [M106](maxflow_single_chain/diffusion.md) · [M201–215](maxflow_single_chain/static_node.md) · [整数剪枝](maxflow_single_chain/unit_prune.md) · [M136](maxflow_single_chain/frozen.md) · [M165–169](maxflow_single_chain/targets.md) | 单次静态样本对整个自适应寿命有效，内部删边不按外删重复收费 |
| 4 顶层读数 | [M117](maxflow_single_chain/blocks.md) · [M118](maxflow_single_chain/lift.md) · [M98 双阈值](maxflow_single_chain/relay.md) · [M154–159](maxflow_single_chain/boundary.md) | 每块一次平移，重建不清除时间块历史，误报不重置真实改缓存收费区间 |
| 5 跨层 | [M122](maxflow_single_chain/snapshot.md) · [M123 第 4 节](maxflow_single_chain/streams.md) · [M125](maxflow_single_chain/bank.md) | 真实根请求与表编辑分开，失败时按历史计条件均值 |
| 6 合并 | [M137](maxflow_single_chain/attempt.md) · [M235–253](maxflow_single_chain/execution.md) · [M139](maxflow_single_chain/deadline.md) | 控制首错前缀、隔离并列、超时和最终验收，有限档用完则确定性求解 |

[五处复核和零势实验](maxflow_single_chain/integration.md)第 12–19 节记录小规模实现及选树和读数的替换。现行库含纸笔推导、局部机证、反例和探索方案，目录中的文件不具有统一的证明等级。[弃用材料](route1_archive/deprecated/README.md) 不参与当前证明或验证。

**可选的末段简化。** [M143](maxflow_single_chain/slack.md) 给出一个费用隔离间隔。达到指定的倍率和阶段精度后，线性扫描未取整的松弛即可恢复紧树。第 12、13、15 节的长回放使用 M101 的原恢复器，M143 另用枚举选割和第 19 节的两层末图运输核对。

### 哪些环节已经一起验证

| 路径 | 已覆盖 | 仍需分开看 |
|---|---|---|
| [零势回放](maxflow_single_chain/integration.md)第 15 节 | M160 选树、M162–164 选割、M154–155 读数、M136 诊断表、失败和溢出、M101 原图证书 | 两个完整小图，末图枚举，商图和基底有全量扫描 |
| [零势回放](maxflow_single_chain/integration.md)第 16 节 | M170 投影、M152 单缓冲、点高剪枝、单份势及末图运输 | 受控平行样本，静态划分仍用小图实现 |
| [两层标量分解](maxflow_single_chain/integration.md)第 17 节 | M180–182、M165 取样率、单缓冲、末图运输、从零势到流割验收 | 小图理论取样率为一，没有触发随机稀疏分支 |
| [未取整松弛](maxflow_single_chain/integration.md)第 19 节 | 两层末图运输从零势至直接扫描和验收，71,878 步，另有 [319 个独立样例](maxflow_single_chain/recovery.md) 核对原费用树势 | 单弧长回放提前返回，未跑至理论末倍率，未触发整行剪枝 |
| [表编辑](maxflow_single_chain/flat.md)第 6 节 | M162–164 换根清单、M170 增量投影和 M152 两层单缓冲 | 使用受控抽样，未接入第 15 节完整求解 |
| [表工作](maxflow_single_chain/table_work.md)第 7 节 | 686 次接收匹配，含 346 次子层接收，另核对整行清理和同批取消 | 小图使用按组精确的样本，另有容量 200 不足的负例 |
| [升级硬币](maxflow_single_chain/execution.md) | 两层程序实际经过的 12 次硬币位置、7 次自建、3 次恢复，另有三弧扰动穷举 | 小参数只查局部记录，未验证远阶段条件和完整时限 |
| [森林记录](maxflow_single_chain/tree_record.md) | 90 张图的分区及后序负载，38 组两层运行的逐边移势和改根费用 | 使用精确商图和指定移势，未测试阶段成功率 |
| [前缀工作](maxflow_single_chain/prefix_work.md)第 6 节 | 逐步缓存、两层重抽、三层超窗、表的净差和整批计数 | 验证局部记录，小图不满足渐近收缩参数 |
| [静态事件](maxflow_single_chain/targets.md) | M165–169 从独立投币到任意顺序、超限点数和稳定割条件 | 动态剪枝产生的历史及总耗时另证 |
| [提前取割](maxflow_single_chain/read_cut.md) | M171–173 取割、原图最优性和 M102 枚举选割的阶段实跑 | 只读割不能替代求流，达标判断仍依赖阶段分析 |

**主定理的复核重点。** [跨模块证明](maxflow_single_chain/chain_proof.md)末节列出了实际图、程序与数学前提之间的未机证部分。逐条核对时先固定 [M137](maxflow_single_chain/attempt.md) 和 [M139](maxflow_single_chain/deadline.md) 的原版参数，再一次只换一个组件。上面的两个小图证书可独立检查。公开声明数量和测试次数都不表示主定理已经通过。

## 多对数目标与逐状态反例

**真实转运的结构。** [M142](maxflow_single_chain/rank.md) 扩大独立费用扰动的范围，一次抽样可同时限制所有势的近紧边环秩。可排除某些高权短环的实现，低权边和一般深层收缩仍未控制。

**任意外部激活的限制。** [M140](maxflow_single_chain/fan.md) 给出一组不同的输入，即使是实际的 M113 每一轮选树，经历外部请求和正常后缀重装后，也可能需要多项式的选割参数。未证明该历史来自真实 M102。[M141](maxflow_single_chain/components.md) 可以直接移动一个当前分量，但重叶变体仍排除少分量保证。应继续区分失败重抽与可达梯度。

**具体选树有额外保证。** [M135](maxflow_single_chain/firsthop.md) 证明 M113 以源点为首根时，原始 M131 与 M134 的初装图每轮都无例外，且 $J\ge4d+6$ 时第一层直接找到可用割。证明利用首跳最短性，并控制所有整数乘权轮次。[M138](maxflow_single_chain/cut_graph.md) 把无候选精确化为物理合并图上的全割条件，并覆盖两族图在首次重装前的激活。任意后缀重装仍可能引入高价跨边。

**新限制。** [M134 并联三角形](maxflow_single_chain/parallel.md) 表明，在只要求逐轮行界的选树接口下，同一份森林前缀可以使所有仅跨过多对数条辅助树边的割都失败。换任意多棵参考树也无法处理这个前缀。M135 排除了以源点起步的 M113 在原始初装图上产生此前缀。

**扩大候选割族。** [M133](maxflow_single_chain/cross.md) 在指定参考树上维护所有跨过少量辅助树边的基本割。选中后请求跨边端点，所有改变势差的旧森林边都会退出。[M132](maxflow_single_chain/pins.md) 是允许少量根单独移动的备选。两者都能处理原始 M131，固定只用第一层安装树时仍有[轻边反例 U](route1_archive/barriers.md)。

**选割损失。** [M131](maxflow_single_chain/triangles.md) 给出一族串联三角形。只凭 M113 的逐轮行界、例外规则和 M126 激活，即使商图完全精确，也可能需要多项式的 $J$。具体的最短路分区、M102 可达轨迹以及增加候选割的做法均未排除。

**跨层表编辑。** [M130](maxflow_single_chain/anchors.md) 用前缀森林的欧拉游程给端口排序，保留边的物理锚点。整份副本换根时不产生新身份，局部拆开时重新送入缓冲。按 M126–129 的前提，所有显式表维护总工作为 $(m+t)\,\mathrm{polylog}\,S$，其中 $t$ 是实际有效势步数。若要由此推出多对数目标，还需压低选割参数 $J$ 并复核全链证明。

**单层表编辑。** [M127](maxflow_single_chain/pending.md) 延迟处理删边，[M128](maxflow_single_chain/two_way.md) 允许回拉流量并限制剪枝跨边。[M129](maxflow_single_chain/cohorts.md) 将稀疏表自身的插入系数降至 $1+3/(4L)$，另付初始化项。M130 改用锚点处理端点变动。

**窗口费用。** [M126](maxflow_single_chain/local_roots.md) 每次只拆一个旧分量，至多加四个根。物理请求数随深度线性增加，所有森林的安装规模只含深度的二次因子。原 M123 对显式表的计费另由 M130 改进。

**重抽与步数。** [M125](maxflow_single_chain/bank.md) 将失败判据简化为 $J\ge24(1+2P)^d$，其中 $P$ 只需覆盖树矩。[M148](maxflow_single_chain/proofs/M148_Weights.lean) 已机证从逐轮截断行界到逐边均值，具体最短路树的行界见 [M113](maxflow_single_chain/cones.md)。

## 早期版本及其他实现

[M104 合并稿](maxflow_single_chain/single_chain.md) 和 [M123 分开计费版](maxflow_single_chain/streams.md) 给出三种候选的 $m^{1+o(1)}$ 期望时间界，适用于容量为多项式有界整数的有向最大流。三版都在原图上检查流的可行性和流割等值。下表记 $x=\log m,\ y=\log\log m$。

| 版本 | 使用的构造 | 候选期望时间 |
|---|---|---|
| [分开计费版 M123](maxflow_single_chain/streams.md) | M106 ＋ M113，选树只读取安装时的稀疏表 | $m\exp(O(\sqrt{xy}))$ |
| 广搜基础版 | [M106 平均和修剪](maxflow_single_chain/diffusion.md) ＋ [M107 广搜和乘权](maxflow_single_chain/bfs_tree.md) | $m\exp(O(x^{3/4}y^{1/4}))$ |
| [显式强参数版](maxflow_single_chain/windows.md) | M106 ＋ [M113 最短路分区和乘权](maxflow_single_chain/cones.md)，按 [M105](maxflow_single_chain/optimized.md) 缩短压缩 | $m\exp(O(x^{2/3}y^{1/3}))$ |

三版都逐层维护一棵森林，用整数推流剪枝，选割失败时随机重建后缀。[M108 有限博弈](maxflow_single_chain/game.md) 给出了越过顶层的概率上界，已有 [Lean 证明](maxflow_single_chain/proofs/M108_Game.lean)。[M109](maxflow_single_chain/ledger.md) 对换线的任意区间和总工作量给出了有限电路机证。[M110](maxflow_single_chain/closure.md) 统一基础版的定参、位宽、抽样、失败判据和重置预算。[M114](maxflow_single_chain/windows.md) 给出强参数版的统一取值与多层窗口总账。三版都没有完整机证或满足时间界的求解器。

**分开计费的原始版本。** [M122](maxflow_single_chain/snapshot.md) 将根请求和稀疏表编辑分开。按真实顶点的变化决定哪些点必须成为根，按显式边表的变化更新下一层稀疏器。即使换样很多，仍可沿用无根侧的安装价格。[M123](maxflow_single_chain/streams.md) 分别求和两笔费用，去掉有序压缩。该推导依赖 M119 的自适应概率保证和 M117 的动态连通性。[M124](maxflow_single_chain/rows.md) 限制每个副本的端口数，使刷新时可以逐边独立抽样。先看[三层检查与两点求解](maxflow_single_chain/integration.md)。

**读数与稀疏化。** [M117](maxflow_single_chain/blocks.md) 用动态连通性和时间分块直接检测原边净变化。[M118](maxflow_single_chain/lift.md) 把所有层的森林并成一棵辅助树，删去从选割图传回原边的线路。[M119](maxflow_single_chain/refresh.md) 用端点刷新和最后刷新时间表控制自适应删边，可把整条链的稀疏化损失乘积压到 2 以内。仍需支付森林投影、逐层编辑和窗口重建。单独换读数仍沿用 M114 的时间界。[两层零势求解](maxflow_single_chain/checks/chain_local.py) 已在部分安装使用 M124，并在两点图上得到流割证书。测试使用人工拆分的平行边和放宽的精度，详见[联调记录](maxflow_single_chain/integration.md)第 10 节。

**编辑数与时间要分开。** [M120](maxflow_single_chain/witness.md) 给出一次安装内自适应有序分裂的总编辑上界，使用强度分档和超差割重抽。[M121](maxflow_single_chain/pack.md) 用动态生成森林完成分档和见证列举。自适应查错仍依赖枚举。M123 不依赖此路线。

**容易误用的捷径。** [反例 N](route1_archive/barriers.md) 给出最大权生成树在线性规模图上的线性损失，也排除无视权重且不设例外的随机边序。这两种选树方法都不能替代 M107 的构造。

## 快速复核

在仓库根目录运行以下命令，只需 Python 3 标准库。第一条检查文档链接、证明索引和公理记录，随后回放三层森林查询、选树反例、四阶矩、单缓冲表和静态样本退点。

~~~bash
python3 -B tools/validate.py
tools/run maxflow_single_chain/checks/test_single_chain.py
tools/run route1_archive/checks/test_tree_shortcuts.py
tools/run maxflow_single_chain/checks/test_moments.py
tools/run maxflow_single_chain/checks/test_flat.py
tools/run maxflow_single_chain/checks/test_frozen.py
tools/run maxflow_single_chain/checks/test_cut_graph.py
tools/run maxflow_single_chain/checks/test_fan.py
tools/run maxflow_single_chain/checks/test_rank.py
~~~

用 `tools/run maxflow_single_chain/checks/test_chain_solver.py` 可跟踪单层小图从零势到流割验算的全过程，耗时可达数分钟。三点图第一次输出 `None` 是保留的失败样本，随后改用最大权树得到流值 3。[复核说明](reproduce.md) 列出全部 Python 测试和 Lean 4.15.0 重放步骤。

[五处复核与两层联调](maxflow_single_chain/integration.md) 记录了直径归纳、多字算术、非零势差和定参顺序的修订。运行 `tools/run maxflow_single_chain/checks/test_integrated.py` 可分别检查指定的连续触发和两个从零势求解的例子。

用 `tools/run maxflow_single_chain/checks/test_integrated.py --cones` 可把广搜选树替换为最短路分区和整数乘权，见[第二组运行记录](maxflow_single_chain/evidence/cones.txt)。[M113 专项测试](maxflow_single_chain/checks/test_cones.py) 独立重算每条基本割的负载。

[M112 固定精度](maxflow_single_chain/grid.md) 给出时钟余数和舍入投影的可选做法，两个过程的算术只需 $O(\log S)$ 位。[原版计费](maxflow_single_chain/closure.md) 仍允许多字精确算术。

## 研究进展与开放问题

| 问题 | 已得到的结果 | 仍需验证 |
|---|---|---|
| 精确有向最大流 | [M49](icml_B_predicted_maxflow/deficit.md) 给出允许越界和失衡的单次目标，带整数恢复与最终流割验算 | 承诺输入下的内层近线性保证 |
| 局部修正 | [M94–95](route1_archive/conflicts.md) 分离冲突方向，[M96](route1_archive/stamped.md) 允许复用修正 | 大分量的重复检查开销 |
| 有限适用 | [M70–M72](route1_archive/skew.md) 可解反向不平衡有限的承诺内层 | [M73](route1_archive/masked.md) 否定保留平行弧的单点族实现的一般保证 |
| 确实失效的做法 | [串联 DAG](route1_archive/serial.md) 限制只靠源汇距离的更新，[四点图](route1_archive/lagged.md) 限制直接硬截断 | 两种反例均有明确算法范围，不是一般图下界 |
| 复用原图信息 | [M53–M55](icml_B_predicted_maxflow/layers.md) 允许原图预算在少数未知高出度顶点处出错 | 一般图未给出这种预算族 |
| 审计 | [现行索引](index.md) 和[复核说明](reproduce.md) 分列机证和计算检查 | 未形式化完整图算法，也未证明开放的复杂度结论 |

## 早期单链版本的复核重点

| 检查对象 | 入口 | 关键条件 |
|---|---|---|
| 从势到精确流 | [M101](maxflow_single_chain/tight_tree.md) · [M102](maxflow_single_chain/shift_dual.md) | 扰动后紧支撑为树，阶段停止时距对偶最优小于一 |
| 新版安装与编辑 | [M122](maxflow_single_chain/snapshot.md) · [M123](maxflow_single_chain/streams.md) | 所有变动原像都要通知新旧根。森林价格与失败判据用真实图分析。边表修改不消耗窗口。 |
| 自适应反馈 | [M100](maxflow_single_chain/escalation.md) · [M104](maxflow_single_chain/single_chain.md) · [M108](maxflow_single_chain/game.md) | 抽样时的条件期望，失败判据和重建时机 |
| 分裂与换根 | [M97](maxflow_single_chain/ordered.md) · [M103](maxflow_single_chain/rooted.md) | 真实根固定，批次内改动不重复向下传 |
| 延迟刷新 | [M98](maxflow_single_chain/relay.md) · [M99](maxflow_single_chain/butterfly.md) · [整数剪枝](maxflow_single_chain/unit_prune.md) | 旧线删除时局部补偿，误报只读数，静态分解可复核 |

## 其他分支和历史进展

**[M115 · 实际割宽放大](maxflow_single_chain/cube_chain.md)** 给出一组合法有序分层，连续放大同一单点割。**[M116 · 传递支撑](maxflow_single_chain/transfer.md)** 说明固定非负传递限制了单层可达精度，跨层下界另需点对应延后公布。[M117–119](maxflow_single_chain/refresh.md) 通过分开割测试与变化检测绕过这两个特定限制。

**[M111 · 多层时钟](maxflow_single_chain/clock_depth.md)** 利用端口均分将一层配对网络的出口误差预算收紧到至多加 7。时钟放大可以限制在多对数内。仍须控制 M97 的割质量和累计编辑、M104 的抽样与重建损失。

**[M96 · 跨时刻复用](route1_archive/stamped.md)**。对紧约束的旧解做截断，按变化弧计算损失。允许分量拆分，异戳冲突合并时复查。未证明一般输入上有足够多的复用。

**[M93–95 · 方向冲突](route1_archive/conflicts.md)**。增宽弧可以分担历史行残差。直接在阶段原图上检查时，可精确返回修正或违规割。同向请求共享一个弦值，只有反向请求需要联合检查。实际冲突分量的大小仍待控制。

**[M92 · 旧树补足宽度](route1_archive/reserve.md)**。批次容量失效时，变宽看实际行残差，变窄看旧树上的损失，跨批标签允许用旧树局部补偿。仍缺一般轨迹下的通过保证。

**[M91 · 二进制分批](route1_archive/batches.md)**。每点参加多对数次安装，商图重建不再按全体终端计费。剩余条件为每批对当前容量仍有效，且各次分批留下的边界标签仍能控制跨批宽度。

**[M90 · 终端只增不减](route1_archive/promote.md)**。让旧树与当前弧共同吸收误差。标签到上限的点留给商图，筛选总时间近线性。仍要处理商图加入新点和容量过期。

**[M89 · 用标签吸收误差](route1_archive/absorb.md)**。短有向层次的普通行通过即可修复，覆盖 M88 的第二阶段。整数标签检查也允许有环图。

**[M88 · 零势稠密反例](route1_archive/dense.md)**。在两棵指定的常数质量旧树上，第二阶段通过会迫使显式中层弧稠密，任意计算树上的局部全赋值枚举都超预算。改查中层平衡能否直接产生修正。

**[M86–87 · 动态保留最宽弧](route1_archive/proxy.md)**。先让旧树承接其余弧，显式弧每次只改变多对数条。分界表因此可局部重算，不再要求原图本身具有小分界。当前辅助图的分界仍可能很大。

**[M84–85 · 隐式割的下传](route1_archive/circuit.md)**。浅层表可随读数改变，按实际跨割宽度收费，省去显式列出割。小分界实例能直接找最大违规割。一般图的局部表规模仍未控制。

**[M83 · 固定森林修复](route1_archive/forest.md)**。无需宽度比保证，当前商图需求能沿固定森林修复时可直接结束阶段。森林失败仍需其他检查。

**[M81–82 · 成对中路反例](route1_archive/paired.md)**。合法的零势起步可以让大量中点同时变热，随后多个不同二点割依次违规。按联合步重建整个显式商图的实现有二次代价，M80 的分量也不一定小。该构造容许 M78 复用原有二点割。

**[M80 · 拆分多个联合检查](route1_archive/groups.md)**。两行共用的弧总宽度超过原来两倍时才相连。只检查含大残差行的分量，各份修正可以相加。分量小的轨迹已有条件时间界，仍需处理频繁变化的大分量。

**[M79 · 按残差和影响筛选](route1_archive/influence.md)**。行残差超过旧宽度容差时才需要加入初始集合。沿共用弧扩展，直到其余行承受的修正可由旧宽度支付。可与商图复用组合。

**[M78 · 商图复用和第二层时钟](route1_archive/reuse.md)**。当前商图只要能给出违规割就能继续使用。按非空段对建图，重复更新由第二层时钟支付。仍需控制重建总规模。

**[M76–77 · 只在普通行停止时收缩旧树](route1_archive/quotient.md)**。按割宽增长而非弧数计算需要保留的树边。商图违规割精确提升至原图。用二维区间时钟跳过势差抵消的弧。需控制联合检查的总成本。

**[M74–75 · 树路径重叠和局部修复](route1_archive/local.md)**。超过起点两倍的边只在共用树边时需要联合处理。旧树的残差可以准确地移到这些路径并集与新增弦上，违规行能提升为原图上的一个割。阶段数已固定，剩余风险是同一大类反复检查的累计费用。

**[M73 · 真实更新顺序的三点反例](route1_archive/masked.md)**。在保留平行弧、入源和出汇弧的指定实现上，正向关键弧长期减半，直到反向掩盖失效。此时二次响应恢复过慢，最终锚量不足 $K/16$，弱流验算失败。停止尝试无条件证明该实现的 M71 充分条件。优先解决倒数响应允许大幅恢复时的代价。

**[M72 · 首次超损的割](route1_archive/skew.md)**。沿实际势差排序可找出正向预算小而原图反向容量超过正向 $1024L$ 倍的源汇割。除按容量至多 $2/(1023L)$ 的比例外，反向弧在全部历史阶段均受到显著负势差。不存在这种割的承诺内层已可通过。一般残差图能包含这种割。[静态接口](route1_archive/static.md) 区分文献中的随机化保证、可验算输出和代码中的试探构造。

**条件结果 [M70–M71 · 固定阶段、单锚弧](route1_archive/transport.md)**。原图加一条 $t\to s$ 弧，分 $O(\log m)$ 个阶段把目标散度减半。前一阶段的非负剩余量可用作下一阶段比较点。若式 (A) 的正相互作用总和至多 $mL$，最终锚量至少 $K/4$，可用 $\rho=8$ 接 M49。M71 进一步给出首次损失超标的必要条件。它只涉及原边触及下端后多出的势差。[M73](route1_archive/masked.md) 说明一般保证需要更改算法或适用范围。 [反例 J](route1_archive/barriers.md) 排除了只由静态停止条件推出超出量小的证明。当前试验使用生成树或单点近似器，质量参数需独立证明。代码未决时回退至完整 M51，不能把回退时间算入目标界。

**[M68–M69 · 散度减半与路径价格](route1_archive/contraction.md)** 先解决阶段数与残差修复问题，再用倒数势和一条最短路证明锚流下界。真实容量的价格有上界。算法临时限制每条边一次最多增大到两倍，相关损失仍待控制。M70 已去掉该限制。

**[M66–M67 · 固定割族内的倒数响应](route1_archive/harmonic.md)** 任意换族下的有效步数与计时器通知数已有全程界。每次重新建族的工作仍要单独计入。M65 的三点失败例可以用这个版本处理。

**[M62–M65 · 滞后误差和固定割](route1_archive/lagged.md)** 可以用上一轮预算衡量本轮失衡，所有修正合在最后一次对称求解。固定割族的实际更新、延迟读和停止证书都已有上界。若各轮存在相对当前宽度的平方误差 $m\,\mathrm{polylog}\,n$ 见证，配合合格静态拥塞近似器即可接 M49。现有选择在三点图上就能把关键边降到零。下一步需要控制大幅恢复时的代价。

**[M59–M61 · 串联障碍和并行守恒修正](route1_archive/serial.md)** 中点起步、只用残差距离更新的实现，在无环图上也可能逐段暴露瓶颈。固定距离预算且每次重扫时有二次下界。一次内点守恒修正可在这族图上把调用数降到一次。环流预填单独能处理双向链。一般图还需要能处理隐藏瓶颈的全局办法。

**[M56–M58 · 无模板的预算投影](route1_archive/projection.md)** 现在可以直接用失败后的割修正预算。两种更新分别利用不交边层与双向距离。更新所有跨层弧可处理未使用的替代路，并把累计运动转成可核验割。瓶颈是失败轮数。当前一般上界没有达到目标。优先检查每轮哪些边贡献了足够的下降，以及能否避免为少数变化反复重扫全图。

**[M53–M55 · 按层分离和跨尺度复用](icml_B_predicted_maxflow/layers.md)** 已有一条从原图预算到精确流的条件算法。若某个最优流能由多对数个预算的凸组合拟合，误差只出现在少数未知顶点的关联弧上，则能容忍这些顶点的任意高出度，且所有尺度共用原图预算。带上游分支的共享瓶颈已经能在单次内层用容量向量处理。下一步需摆脱一般图上对预先拟合大量边的依赖。算法最终独立核对等值割。

**[M49 · 允许误差的静态问题](icml_B_predicted_maxflow/deficit.md)** 给出了从精确有向最大流到单次失衡改进的归约。以 $\rho=2$ 为例，图上保证能送 $2K$，只需返回一个向量，使目标 $K$ 下的半数散度绝对误差与容量越界量之和至多 $K/2$。原问题每次通过验算后，整数失衡最多剩 $13/16$。未知流值、不可行目标、舍入和流割验证均已计入。保证依赖内层求解器。

**[M50 · 大容量路径段](icml_B_predicted_maxflow/segments.md)** 给出一类内层的纸笔算法。若有 $2K$ 见证平均每单位流只走 $L$ 条容量小于 $K/2$ 的弧，至多 $\lfloor4L+1\rfloor+1$ 个阻断阶段足够。一般图的 $L$ 可能很大。M51 采用不同的计量方式，允许小容量长路与撤流。

**[M51 · 跨长度阻断](icml_B_predicted_maxflow/reference.md)** 把每弧分成免费和付费两份，允许在零长环上推流。单批动态树实现已接入 M49。若免费容量向量 $h$ 与某个 $2K$ 见证 $g$ 的偏差满足 $D(g-h)\le RK$，至多 $R+1$ 批完成。$D$ 是对顶点排序取最大带符号和的半范数。首要问题是如何给出小 $R$ 的预算，或直接证明少数批次足够。

**[M52 · 预算选择与反例](icml_B_predicted_maxflow/interpolation.md)** 每次距离超标都产生一条对所有比较流成立的分离不等式。已实现两候选之间的二分，纸笔上可推广至多对数个候选的凸包。后续 M54 已实现多候选。带共享瓶颈的等容量 DAG 能击穿普通 BFS、容量分层和本文的单点比例修正。一般图的候选构造和总成本尚未解决。

## 研究入口

- [可复用子定理](route1_archive/lemmas.md) 区分 Lean 声明和纸笔推导。使用时逐项核对前提。
- [受限反例与下界](route1_archive/barriers.md) 明确每条下界限制的算法、访问方式和更新模型。
- [当前证明索引](index.md) 只收录现行库中的声明。[复核说明](reproduce.md) 给出独立重放方式。

下表中的“开放”和“仅有组件”都是研究问题，不能充当已证前提。证明库不依赖历史实验。历史审计、旧版原件和处置清单统一存放在 [deprecated](route1_archive/deprecated/README.md)，仅供追溯。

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

- **整数失衡。** 设 $M=O(m+n)$。若 [M49](icml_B_predicted_maxflow/deficit.md) 的静态计算每次至多 $T(M)$，二分加失衡收缩总计 $O(\rho\log^2(2+mU)[T(M)+M\log(2+\rho M)])$。一般图上 $T$ 的目标界开放。
- **稀疏步 IPM。** 在[单步进展条件](route1_archive/lemmas.md)下，若 $P_{\rm budget}=O(m\log n)$、$1/\alpha=O(\log n)$、近似损失 $\kappa=O(\log^a n)$，则步数为 $O(m\log^{2+2a}n)$。若每步含全部更新的摊还代价为 $O(\log^b n)$，迭代总成本为 $O(m\log^{2+2a+b}n)$。优先解决自适应加权查询和更新。
- **单侧残差。** 若初始差距与目标精度之比至多为 $n$ 的多项式，每轮差距至多剩 $11/12$，则 $O(\log n)$ 轮足够。每轮允许 $O(m\log^b n)$，迭代总成本为 $O(m\log^{b+1}n)$。优先证明有向内层达到常数改进的成本。

IPM 与单侧残差两项预算都需另计初始化、目标值搜索、精确恢复和位复杂度。仅给出 $m^{1+o(1)}$ 不能保证满足固定次对数预算。

## 从目标倒推依赖

下图箭头表示研究依赖。M 沿用来源编号。M144 起有跨文件 Lean 证明。图中算法依赖的证明范围见[子定理](route1_archive/lemmas.md)。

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
| 1 · 几乎线性 | [M137](maxflow_single_chain/attempt.md) 和 [M136](maxflow_single_chain/frozen.md) | 以[固定版本](maxflow_single_chain/end_to_end.md)为准独立核读退点首触、冻结割、失败条件历史和中断计费。保留纸笔推导与程序证据的区别。 |
| 1 · 多对数 | [M130](maxflow_single_chain/anchors.md) 与 [M125](maxflow_single_chain/bank.md) | 用 [M142](maxflow_single_chain/rank.md) 检查实际转运的低权边及深层收缩，或证明 [M140](maxflow_single_chain/fan.md) 一类坏前缀能在升级前得到修复。任意外部历史的少分量证明已被 [M141](maxflow_single_chain/components.md) 排除。 |
| 1 · 多对数 | [M96](route1_archive/stamped.md) 的大分量费用及 [M92](route1_archive/reserve.md) 的批次过期处理 | 按真实轨迹检查大幅恢复的边、割误差、静态族重建与最后修复。用 [M73](route1_archive/masked.md) 检查限制恢复速度的修改。 |
| 2 · 稀疏步 IPM | 只在真实 IPM 轨迹上做加权最小比率环。先在双边割梯子、蛇形网格和稠密饱和实例核对 | 每次记录当前 $g^\top C/\|LC\|_1$、读取边数、推流、检测、梯度全局缩放和重建。证明总成本和自适应成功率。全图平均伸展不能替代对当次见证的保证。 |
| 3 · 单侧残差 | 单侧残差步取得 $J\le -m/6$，见 [新增证明](route1_archive/proofs/Repairs.lean)。先限定给定严格可行流和目标值 | 只需常数质量。对多项式初始差距和逆精度，$O(\log n)$ 轮允许每轮平均 $O(m\,\mathrm{polylog}\,n)$，含建图、修正和读写。若内层又调用同难度精确有向流，就没有完成归约。 |
| 4 · 可独立成文的特例 | 给定平衡树分解和内点，先证精确阈值负圈查询，再加延迟更新 | 逐次与全展开核对。证明每份绝对更新质量只收费一次，换路径前结清旧标记，覆盖全局刷新。之后再处理未知目标与整数恢复。 |
| 5 · 修复下界 | 分开分析精确 BoxQuad、真实势能最小化器、只满足步幅的任意轨迹 | 对前两者证明或否证 M33 的阶段入口贴壁。第三种已有短路径，停止尝试仅由对称步幅推出多项式轮数。 |

所有分支都要说明如何获得可行起点、如何处理无解、如何在不知道 $F^*$ 时选步和停止、如何返回精确可行流或最优性证书。最大流、最小费用流、内部参考目标、常数近似分别记录。每次将一种问题转成另一种时单独计费。
