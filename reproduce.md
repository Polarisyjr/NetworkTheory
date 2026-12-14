# 复核现行库

[研究入口](ROADMAP.md) · [固定版本](paper_maxflow_single_chain/end_to_end.md) · [现行索引](index.md) · [声明与公理](tools/axioms.tsv)

在仓库根目录运行。各专题目录的脚本用 tools/run 启动，它会进入脚本所在目录并把所有目录的 checks 加入导入路径。依赖 Python 3 标准库、Lean 4.15.0 和带 Mathlib v4.15.0 的 Lake 项目。命令中的环境和项目路径对应当前工作区，可替换为其他同版本项目。

~~~bash
set -eu
source ../lean_accel/env.sh
RUN=$(mktemp -d)
python3 -B tools/lean.py ../lean_accel/bench > "$RUN/axioms.tsv"
diff -u tools/axioms.tsv "$RUN/axioms.tsv"
python3 -B tools/validate.py
~~~

[Lean 检查器](tools/lean.py) 在新建的临时目录中按依赖顺序编译 proofs 下的源文件，允许导入 Mathlib 子模块及编号更早的现行模块。每次重放都重新生成所需的本地 olean 文件。在每个文件末尾追加公开声明的公理查询，检查编译结果、警告、占位符和公理依赖。本版从历史材料中选取 73 条主定理，另有 5 条修订定理、M49 至 M282 的 992 条定理及 16 条公开辅助引理，共 1,086 条公开声明。一条私有引理随文件编译。允许的公理为 propext、Classical.choice、Quot.sound。

[一致性检查](tools/validate.py) 核对现行模块清单、索引行号、文档链接和公理记录。它不能取代 Lean 重放。修改经过审阅的声明后，可用以下命令生成索引。

~~~bash
python3 -B tools/index.py
~~~

纸笔推导的范围由[子定理](archive_route1/lemmas.md)和[受限反例](archive_route1/barriers.md)说明。实验退出码、历史标题和旧定理名均不作为证明依据。现行证明、索引与检查工具可在没有历史目录的副本中独立使用。

## 整数失衡与路径段

~~~bash
tools/run paper_predicted_maxflow/checks/test_deficit.py
tools/run paper_predicted_maxflow/checks/test_segments.py
~~~

[失衡测试](paper_predicted_maxflow/checks/test_deficit.py) 用慢速增广构造带噪声的候选，核对 890 个最大流与枚举割、160 个多点供需实例、1,600 次舍入。[路径段测试](paper_predicted_maxflow/checks/test_segments.py) 检查交叉撤流、64 条长路的 16 个阶段、350 个已知见证和 30 次带最终割验证的完整运行。两套测试均使用确定的随机种子。显式路径参考代码未实现动态树阻断和日志重放，测试仅用于检查数值及图上行为。

## 两种弧长与动态树

~~~bash
tools/run paper_predicted_maxflow/checks/test_reference.py
~~~

[M51 与 M52 测试](paper_predicted_maxflow/checks/test_reference.py) 对照并联路、交叉长路、单位捷径、等容量共享入口和增加上游分支后的实例。另检查 5,000 个随机阻断问题、长公共前缀、600 个带比较流的实例和 120 个 M49 完整求解与枚举割。运行时开启断言。M51 使用[动态树阻断](paper_predicted_maxflow/checks/blocking.py)，M52 在[同一求解器](paper_predicted_maxflow/checks/reference.py)上实现线段二分。多候选方案后续在 M54 中实现。随机测试和阶段日志均不能验证一般渐近界。

## 多层与预算复用

~~~bash
tools/run paper_predicted_maxflow/checks/test_layers.py
~~~

[复核脚本](paper_predicted_maxflow/checks/test_layers.py) 直接按点集重算每条分离行，检查 180 次椭球中心切的样本包含关系、12 组少数大误差、100 组双向净额恒等式。另以 120 个小图枚举最小割，覆盖平行弧、自环、不连通图及多种预算，并测试长路、交叉与错误预算触发增大猜测的行为。小图上若行数上界达到点数，求解器会完整运行 M51。多维拟合部分另有触发实际分离与切割的用例。测试无法替代最坏情形分析。

## 无模板投影

~~~bash
tools/run archive_route1/checks/test_project.py
~~~

[投影测试](archive_route1/checks/test_project.py) 检查输入预算、投影方式、保留流量与否、是否全弧更新的组合。平行连接路对照包含 9 轮和 2 轮的回归检查。固定种子另跑 5,000 个随机图，带见证时逐轮检查误差下降，所有 flow 与 cut 分别核对流值、守恒、容量或割值。open 为未决。轮数记录不能用作复杂度证明。

## 串联与并行守恒

~~~bash
tools/run archive_route1/checks/test_serial.py
~~~

[回归脚本](archive_route1/checks/test_serial.py) 检查延迟二环和串联图，另测 2,000 个随机图的极大环流、一般盒点能量不等式和投影输出。内点修正打开时累计势可越过源汇区间，有专门的割阈值检查。

## 固定割与误差合并

~~~bash
tools/run archive_route1/checks/test_averaging.py
tools/run archive_route1/checks/test_cut_sweep.py
~~~

[合并测试](archive_route1/checks/test_averaging.py) 检查 1,000 组历史和 5 个硬截断实例。[固定割测试](archive_route1/checks/test_cut_sweep.py) 包含三点失败回放、延迟读取对照、350 个固定割问题、100 组树形历史、千点链和串联实例。质量 1 仅适用于有相应证明的族，通用生成树试探失败可以返回 open。

## 倒数响应、固定阶段和单锚弧

~~~bash
tools/run archive_route1/checks/test_balance.py
tools/run archive_route1/checks/test_contract.py
tools/run archive_route1/checks/test_transport.py
~~~

[倒数测试](archive_route1/checks/test_balance.py) 包括定时器、两种修复、100 个精确图的枚举割和强制回退。指定种子的 100 个小图共调用内层 588 次，502 次返回弱候选，86 次给出割，未触发回退。另一个专门的用例强制回退。[截断增长测试](archive_route1/checks/test_contract.py) 与[单锚弧测试](archive_route1/checks/test_transport.py) 分别覆盖三组完整轨迹和 30 个短轨迹。后者还小规模接入 M49。回放仅用于验证程序和局部不变量，精确输出、回退和条件复杂度分开评价。

一并重跑所有 Python 测试可执行以下命令。

~~~bash
set -eu
for casefile in */checks/test_*.py; do tools/run "$casefile"; done
python3 -B tools/validate.py
~~~

M71 的指定精度检查在同一个 [test_transport.py](archive_route1/checks/test_transport.py) 的 high_precision 中，使用 $P=64L$。各脚本的本轮输出保存在[回放记录](tools/tests.txt)，不作为定理证明。含选树、联调、精度与压缩对照的 105 个脚本的输出分批用系统 Python 3.8 加 -BS 重放并记录。

运行 tools/run archive_route1/checks/test_tail.py 可用分组算术检查[反例 J](archive_route1/barriers.md)，无需实际分配数千万条重复弧。

## M72 与静态接口

~~~bash
tools/run archive_route1/checks/test_badcut.py
tools/run archive_route1/checks/test_family.py
~~~

[排序和历史](archive_route1/checks/test_badcut.py) 逐阈值核对面积和最小加权割，并回放三点轨迹。[静态测试](archive_route1/checks/test_family.py) 将树形动态规划与内部标签全枚举比较，另查分量和非嵌套输入。使用系统 Python 3。这两个脚本不调用论文的随机化构造。

## M73 的参数

运行 tools/run archive_route1/checks/test_masked.py 可检查[指数尺度](archive_route1/checks/test_masked.py)、预算递推和标量屏障。脚本不展开巨大图，不能替代[真实轨迹的推导](archive_route1/masked.md)。

## M74–75 的局部修复

运行 tools/run archive_route1/checks/test_local.py 检查[局部图](archive_route1/checks/kernel.py)和[倒数更新](archive_route1/checks/local.py)。240 次小图逐割核对，120 次给定初势的局部运行检查计时器、割提升、斜率与缓存，另有三点完整回放和超出类大小限制时停止的用例。给定初势不用于断言 M66 从零开始的势上界。

## M76–77 的收缩和区间时钟

运行 tools/run archive_route1/checks/test_hot.py 可重放[商图测试](archive_route1/checks/test_hot.py)。对照 240 组小图、70 个指定初势，包含实际联合更新、完整三点运行和一万条平行边的聚合。

## M78 的商图复用

运行 tools/run archive_route1/checks/test_reuse_hot.py 核对[二级时钟](archive_route1/checks/test_reuse_hot.py)与直接扫描的到期集合，另含商图替换和整体回放。M77 的回放也用非空段对枚举器重新检查。

## M79 的筛选

运行 tools/run archive_route1/checks/test_closure.py，逐边重算[省略行的影响](archive_route1/checks/test_closure.py)，并核对实际更新、商图重建和直接停止。

## M80 的分量

运行 tools/run archive_route1/checks/test_groups.py，检查[分量证书](archive_route1/checks/test_groups.py)的反复合并拆分、影响计费和完整内层。

## M81–M82 的成对中路

运行 tools/run archive_route1/checks/test_crossing.py 可核对[参数界和缩小规模的整数回放](archive_route1/checks/test_crossing.py)。保留平行弧的重数，用每种弧一次计算求出总宽度与平方和。脚本按指定次序直接重读，不包含完整延迟通知和外层。实际大参数是纸笔分析。

## M83 的森林证书

运行 tools/run archive_route1/checks/test_treecheck.py，核对[树路径增量](archive_route1/checks/test_treecheck.py)与 7,200 次完整重算，并检查 70 条指定初势的阶段轨迹。通过次数属于样本统计。

## M84–85 的隐式割

运行 tools/run archive_route1/checks/test_circuit.py。对[动态表](archive_route1/checks/circuit.py)做 2,400 次逐步全割枚举、50 次从零开始的完整求解、一次弱候选检查和一个 4,097 条跨割弧的单步样本。枚举轨迹另用了人工步幅测试下传顺序，不用于估计 M66 的步数。

## M86–87 的局部换表

运行 tools/run archive_route1/checks/test_proxy.py，核对[前缀和辅助图](archive_route1/checks/test_proxy.py)。包含 10,000 次单值变化与排序全算、768 次与全割枚举比较、30 条指定初势的实际阶段及一个从零出发的完整几何合并样本。

## M88 的稠密支撑

运行 tools/run archive_route1/checks/test_dense.py，检查[参数余量与对称类回放](archive_route1/checks/test_dense.py)。只回放缩小整数参数下的首阶段，第二阶段下界由停止条件推出。

## M89–90 的标签

运行 tools/run archive_route1/checks/test_absorb.py 以及 tools/run archive_route1/checks/test_promote.py，分别核对[最小整数标签](archive_route1/checks/test_absorb.py)和[动态标记](archive_route1/checks/test_promote.py)。前者含整数解枚举、稠密层次与指定初势，后者含 3,000 次变化、商图和原图割枚举、84 条指定初势轨迹与一个完整内层。测试中的商图试探质量不充当理论保证。

## M91 的终端分批

运行 tools/run archive_route1/checks/test_batches.py，检查[合并与历史标签](archive_route1/checks/test_batches.py)。人工加入 64 批只检验结构与势差移交。另有 13 个点的实际二批轨迹和 110 条指定初势轨迹，过期证书单独计数。

## M92 的补充复核

运行 tools/run archive_route1/checks/test_reserve.py，对照[诱导森林](archive_route1/checks/test_reserve.py)与 240 次全子集搜索，使用 M91 的 110 条同种子轨迹检查过期分类。只将对照脚本中显式给定的相同步幅精度用于两版比较。

## M93–95 的方向冲突

运行 tools/run archive_route1/checks/test_redistribute.py、tools/run archive_route1/checks/test_conflicts.py、tools/run archive_route1/checks/test_signed.py。依次检查七点过期样本、整图流与全割枚举、分量更新与整图流。人工行状态和指定初势阶段均不用于推断零势轨迹的最坏代价。

## M96 的时间戳

运行 tools/run archive_route1/checks/test_stamped.py。对照[放宽与紧约束](archive_route1/checks/test_stamped.py)的整图可行性，分别计人工序列和指定初势阶段的复用。

## M97 的有序分裂

运行 tools/run paper_maxflow_single_chain/checks/test_ordered.py，核对[四层分块与端点改名](paper_maxflow_single_chain/checks/test_ordered.py)。底层只合并平行边，未实现文献中的随机数据结构。

## M98–107 单链候选的子测试

- [M98](paper_maxflow_single_chain/checks/test_relay.py) 检查删线补偿与每个起点的区间误差。
- [M99](paper_maxflow_single_chain/checks/test_butterfly.py) 和[整数剪枝](paper_maxflow_single_chain/checks/test_unit_prune.py) 分别检查槽网络与高度不变量。
- [M100](paper_maxflow_single_chain/checks/test_escalation.py) 枚举小规模自适应博弈及升级硬币。
- [M101](paper_maxflow_single_chain/checks/test_tight_tree.py) 用慢速最短增广和原图全割枚举核对恢复。 [M102](paper_maxflow_single_chain/checks/test_shift_dual.py) 以全割枚举核对对偶迭代。
- [M103](paper_maxflow_single_chain/checks/test_rooted.py) 重算真实根和保留边侧。[M104](paper_maxflow_single_chain/checks/test_single_chain.py) 回放三层森林和精确商图的 1,680 次查询，未同时运行 M97–100 的全部结构。

- [两层时钟](paper_maxflow_single_chain/checks/test_chain_relay.py) 检查 720 次随机势步，含 11,140 次删线，权重档固定。按真实原弧量核对区间上界。
- [M106](paper_maxflow_single_chain/checks/test_diffusion.py) 在 49 个小图上使用显式矩阵和放宽的扫描参数，直接核验方差和原图割条件，另测一次带外部端口的修剪。没有跑理论轮数。
- [M107](paper_maxflow_single_chain/checks/test_bfs_tree.py) 对 25 个树族做 294 轮整数乘权，按基本割与树路分别计算伸展。另用长路径检查分档幸存数。小图用的是专门的测试参数。

- [单层求解器](paper_maxflow_single_chain/checks/test_chain_solver.py) 保留一次无证书返回，用独立增广求得的最优值诊断差距。两种取树方法的结果分开记录。耗时可达数分钟。
- [反例 N](archive_route1/checks/test_tree_shortcuts.py) 枚举三角形的六种顺序。在路径加匹配图中删除贡献最大的 $r$ 项，比较剩余总变差和原图总变差。

- [两层联调](paper_maxflow_single_chain/checks/test_integrated.py) 对 M97–103、M106、M107 合并检查。包括一段受控触发和两次从零势到流割验算的完整小图求解。参数和限制见[联调记录](paper_maxflow_single_chain/integration.md)。

均用 tools/run 加对应脚本路径运行。

## M108 的有限自适应博弈

开头的 Lean 重放包含 [M108](paper_maxflow_single_chain/proofs/M108_Game.lean) 的 7 条定理。可从 `escape` 回溯到 `adaptive` 和 `cascade_bound`，分别核对初始预算、整段运行和单次升级。模型与图算法的对应关系见[有限博弈证明](paper_maxflow_single_chain/game.md)。

## M109 的电路证明

[有限电路和多次操作](paper_maxflow_single_chain/proofs/M109_Ledger.lean) 的 6 条声明包含在上面的 Lean 重放中。模型边界见[欠量恒等式](paper_maxflow_single_chain/ledger.md)。Python 端仍可用 checks/test_relay.py 和 checks/test_chain_relay.py 检查具体操作。

## M110 与 M111

[合并审计](paper_maxflow_single_chain/closure.md) 和[时钟预算](paper_maxflow_single_chain/clock_depth.md) 的标量与有限求和证明均包含在 Lean 重放中。两层联调使用 M99 的小块特例。M111 调整后的直接保留门槛独立于该次联调。

## M112 的固定精度对照

[局部机证](paper_maxflow_single_chain/proofs/M112_Grid.lean) 给出五个算术引理。用 `tools/run paper_maxflow_single_chain/checks/test_grid.py` 复核整数时钟的区间误差和舍入投影的估计，参数及适用范围见[固定精度](paper_maxflow_single_chain/grid.md)。

## M113 与 M114 的复核

`tools/run paper_maxflow_single_chain/checks/test_cones.py` 检查 [M113](paper_maxflow_single_chain/cones.md) 的 63 组树族、2,016 轮乘权。另运行 `tools/run paper_maxflow_single_chain/checks/test_integrated.py --cones` 取得[第二组记录](paper_maxflow_single_chain/evidence/cones.txt)。[M114](paper_maxflow_single_chain/windows.md) 的任意层数安装总账包含在 Lean 重放中。

## M115 与 M116 的范围

`tools/run paper_maxflow_single_chain/checks/test_cube_chain.py` 验证[反例 O](paper_maxflow_single_chain/cube_chain.md) 的单元和父层归并。`tools/run paper_maxflow_single_chain/checks/test_transfer.py` 验证[反例 P](paper_maxflow_single_chain/transfer.md) 的星形对照与不均匀支撑。两者的多层一般化另见正文。

## M117 至 M119 的复核

用 `tools/run paper_maxflow_single_chain/checks/test_blocks.py` 检查动态连通性、平移计数、树交换与原边通知。用 `tools/run paper_maxflow_single_chain/checks/chain_blocks.py` 单独复现[两层求解](paper_maxflow_single_chain/evidence/blocks.txt)，该长运行不在 test_*.py 中。用 `tools/run paper_maxflow_single_chain/checks/test_refresh.py` 检查[刷新见证](paper_maxflow_single_chain/refresh.md)，后者未接入两层程序。

## M120 的复核

用 `tools/run paper_maxflow_single_chain/checks/test_witness.py` 枚举自适应分裂和删边后的全部小割。检查强度档、重抽见证和最终割误差。程序没有快速查错功能，见[编辑数证明](paper_maxflow_single_chain/witness.md)。

## M121 的复核

用 `tools/run paper_maxflow_single_chain/checks/test_pack.py` 检查[森林分档](paper_maxflow_single_chain/pack.md)、短描述和动态列举，具体计数见[回放记录](tools/tests.txt)。

## M122 与 M123 的复核

~~~bash
tools/run paper_maxflow_single_chain/checks/test_snapshot.py
tools/run paper_maxflow_single_chain/checks/chain_snapshot.py
~~~

第一条覆盖三层非精确表示及漏掉旧根的反例。第二条是额外的长运行，使用 [M117](paper_maxflow_single_chain/blocks.md) 检测器，输出见[独立记录](paper_maxflow_single_chain/evidence/snapshot.txt)。[M123](paper_maxflow_single_chain/streams.md) 的计数递推及 [M122](paper_maxflow_single_chain/snapshot.md) 的冻结价格等式已包含在 Lean 重放中。

## M124 的复核

运行 `tools/run paper_maxflow_single_chain/checks/test_rows.py`，在两层有界端口表之间传递真实样本修改。[整行刷新](paper_maxflow_single_chain/rows.md) 另含提前解散的计费。小参数下有两条轨迹触发了未决条件，汇总见[联调记录](paper_maxflow_single_chain/integration.md)。

## 实际势步与两层抽样

运行 `tools/run paper_maxflow_single_chain/checks/test_sample_step.py` 复核[反例 R](archive_route1/barriers.md)和[受控联调](paper_maxflow_single_chain/integration.md)第 9 节。输出逐项列在[测试记录](tools/tests.txt)。

## M125 的复核

运行 `tools/run paper_maxflow_single_chain/checks/test_bank.py`，以精确分数核对[有限博弈](paper_maxflow_single_chain/bank.md)的单次请求和累计收费。

## M126 的复核

运行 `tools/run paper_maxflow_single_chain/checks/test_local_rooted.py`，检查[单分量激活](paper_maxflow_single_chain/local_roots.md)的小树穷举与五层请求转发。

## 局部重心与整行抽样的零势运行

~~~bash
tools/run paper_maxflow_single_chain/checks/chain_local.py --prefix
tools/run paper_maxflow_single_chain/checks/chain_local.py
~~~

第一条重放[抽样势步](paper_maxflow_single_chain/evidence/local_prefix.txt)，第二条运行到[流割验收](paper_maxflow_single_chain/evidence/local_roots.txt)，可能耗时数分钟。详见[联调说明](paper_maxflow_single_chain/integration.md)第 10 节。

## M127 至 M129 的复核

~~~bash
tools/run paper_maxflow_single_chain/checks/test_pending.py
tools/run paper_maxflow_single_chain/checks/test_two_way.py
tools/run paper_maxflow_single_chain/checks/test_cohorts.py
~~~

依次检查[延迟刷新](paper_maxflow_single_chain/pending.md)的顶点脚本、[双向剪枝](paper_maxflow_single_chain/two_way.md)的负增量和回拉、[固定副本](paper_maxflow_single_chain/cohorts.md)的剪枝后割宽。第三项仅测一个块，初末逐割核对。小参数和理论阈值的区别见各页末尾。

## M130 的复核

~~~bash
tools/run paper_maxflow_single_chain/checks/test_anchors.py
tools/run paper_maxflow_single_chain/checks/test_anchor_sample.py
~~~

第一条在四层森林上核对端口与真实投影，第二条在有待删样本的稠密块上核对拆开副本前后的割值。见[固定锚点](paper_maxflow_single_chain/anchors.md)及[联调说明](paper_maxflow_single_chain/integration.md)第 11 节。

## M131 的复核

运行 [串联三角形](paper_maxflow_single_chain/checks/test_triangles.py) 时使用 tools/run paper_maxflow_single_chain/checks/test_triangles.py。完整预算按叶子重数计算，激活用两类叶子代表。4、8、16 层分别枚举 32、512、131072 种辅助点归属。详见[反例 T](paper_maxflow_single_chain/triangles.md)。

## M132 与 M133 的复核

~~~bash
tools/run paper_maxflow_single_chain/checks/test_pins.py
tools/run paper_maxflow_single_chain/checks/test_cross.py
tools/run paper_maxflow_single_chain/checks/test_triangles.py
~~~

[少根版](paper_maxflow_single_chain/pins.md) 核对 1,000 步，含 940 次永久放出和 473 次相关层重装。[跨边版](paper_maxflow_single_chain/cross.md) 核对 1,152 次最优值与跨边列举，1,112 个正得分测试步中 336 步切开多条辅助树边。最后一条还检查反例 U，在 4、8 层实例中每个分离两端的第一层基本割至少跨过 17、65 条辅助树边。所测为局部机制，未跑全部理论参数。

## M134 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_parallel.py 核对[并联三角形](paper_maxflow_single_chain/parallel.md)的基本割价格、每层收缩和前缀跨边数约束下的最小宽度。四组小图按分支独立枚举和动态规划精确求值。

## M135 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_firsthop.py。用 [M113 的具体程序](paper_maxflow_single_chain/checks/cones.py) 选树，128 轮逐轮验证缩小并联图上的命题。首根、代表叶子与预算取法见[首跳引理](paper_maxflow_single_chain/firsthop.md)。

## M136–137 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_frozen.py。先对固定带符号矩阵穷举 8 点的所有排列和非空前缀，核对 322,560 次三角和界。再对 12 点多重图主动选择样本边删除，退点前核对 40,940 次割，最后在静态误差为零的平行对输入上核对 343 次割。见[退点规则](paper_maxflow_single_chain/frozen.md)。[单次尝试计费](paper_maxflow_single_chain/attempt.md) 的数值命题由上述 Lean 命令统一复核。

## M138 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_cut_graph.py。在 16 个种子上对照[物理合并图](paper_maxflow_single_chain/cut_graph.md)的全割判据与实际森林和末根查询。包括部分重装、两倍以内的末图放大及阈值等号。

## M139 的复核

[时限证明](paper_maxflow_single_chain/proofs/M139_Deadline.lean) 由统一 Lean 命令重放。按[调度说明](paper_maxflow_single_chain/deadline.md)第 1 节独立核对参数指数。小图的早停验收不代表已实现这套有限调度。

## M140 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_fan.py，按[双星反例](paper_maxflow_single_chain/fan.md)第 5 节区分缩小图的显式标根和渐近构造中的自动例外。实际锥形程序和所有整数乘权轮使用同一份图。

## 静态表求解器的长回放

~~~bash
tools/run paper_maxflow_single_chain/checks/chain_frozen.py
tools/run paper_maxflow_single_chain/checks/chain_frozen.py --triangle
~~~

见[联调说明](paper_maxflow_single_chain/integration.md)第 12 节。长回放独立于 test_*.py 清单。

## M141 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_components.py 和 tools/run paper_maxflow_single_chain/checks/test_fan.py。两者分别核对[单分量移动和重叶变体](paper_maxflow_single_chain/components.md)。程序采用人工激活和小参数。

## M142 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_rank.py。对[扩大隔离范围的变体](paper_maxflow_single_chain/rank.md)用差分约束核对边集可行性，另保留一个长环可行的例子。

## M143 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_slack.py。对[未取整势恢复](paper_maxflow_single_chain/slack.md)分别用独立最优对偶势构造输入和实际小图倍率迭代。保留拒绝个例，核对所有返回的原图流值。

## M144–150 的复核

用页首的统一命令从空临时目录编译。核对[跨模块证明](paper_maxflow_single_chain/chain_proof.md)时，先看 M147 的 History 和 leakage，再按 M146、M145、M144 回溯图上前提。M148 的 rows 与 M149 的 freeze 是生成前提的两种构造。M150 的 once 仍显式要求报告与静态错误总账、路径收费和失败覆盖。另可分别运行 checks 下的 test_bank.py、test_snapshot.py、test_rooted.py、test_local_rooted.py、test_cones.py、test_cut_graph.py、test_shift_dual.py 与 test_frozen.py，对照[回放记录](tools/tests.txt)。

## M151 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_moments.py。另用 checks/test_diffusion.py 和 checks/test_grid.py 复查基础扫描、修剪和逐步舍入。[四阶矩证明](paper_maxflow_single_chain/moments.md) 说明三次对数轮数的适用条件。八点短种子测试保留了符号间的高阶相关性。

## M152–153 的复核

运行 tools/run paper_maxflow_single_chain/checks/test_flat.py。核对[单张可删表和精确缓冲](paper_maxflow_single_chain/flat.md)的同批撤销、旧样本编号、输出净差及旧森林代表。另用 checks/test_frozen.py、checks/test_rows.py、checks/test_snapshot.py、checks/test_local_rooted.py 和 checks/test_unit_prune.py 复核复用的模块。两层和完全二部图使用受控样本。

## M154–159 的复核

~~~bash
tools/run paper_maxflow_single_chain/checks/test_boundary.py
tools/run paper_maxflow_single_chain/checks/chain_boundary.py
tools/run paper_maxflow_single_chain/checks/chain_boundary.py --triangle
~~~

[局部程序](paper_maxflow_single_chain/checks/test_boundary.py) 以显式起点势和直接扫描复核每次恢复和异色列举，并与旧 M117 同偏移逐步对照。共 296 步、300 次同名重接，另测左边界改权。后两条是[长回放](paper_maxflow_single_chain/checks/chain_boundary.py)，自动核对第 12 节旧记录中共有的计数，检查代表探测及边界计数恒等式。它们独立于 test_*.py，采用旧 M136 小参数。见[联调第 13 节](paper_maxflow_single_chain/integration.md)。

## M160–161 的复核

~~~bash
tools/run paper_maxflow_single_chain/checks/test_ranked.py
tools/run paper_maxflow_single_chain/checks/test_cones.py
~~~

第一条使用[质量分档](paper_maxflow_single_chain/ranked.md)，第二条复核原版。新规则在 63 族、2,016 轮上检查基本割、逐点树距、更新和全族均值，另做 192 组直接加权检查，其中 42 组的经中心行走计费严格大于基本割计费。额外的等距辐条图让顶层连续扩张 127 和 63 次，第二张图加入 1,024 条平行边，一次跳过 8 个秩单位。还验证每个非空档的面积和每个递归结点的收费。程序列出的五组大位长数值仅按公式比较两套参数，没有实际分配这些图。

用下面的命令复现[两种联调](paper_maxflow_single_chain/integration.md)第 14 节。第一段有受控的失败与删线反馈，第二段换成新读数器从零势取 1,024 个有效步。二者各自初始化。

~~~bash
tools/run paper_maxflow_single_chain/checks/test_ranked_chain.py
~~~

## 静态路径数组和带符号退点

~~~bash
tools/run paper_maxflow_single_chain/checks/test_paths.py
tools/run paper_maxflow_single_chain/checks/test_targets.py
tools/run paper_maxflow_single_chain/checks/chain_paths.py
tools/run paper_maxflow_single_chain/checks/chain_paths.py --triangle
~~~

前两项检查[选割](paper_maxflow_single_chain/paths.md)与[概率事件的确定性推论](paper_maxflow_single_chain/targets.md)。后两项是独立的长回放，使用小参数和显式核对，仍用原 M136 诊断表。取样率测试独立于求解回放。

## 单缓冲的增量投影

运行 tools/run paper_maxflow_single_chain/checks/test_projected.py。先由两层单缓冲程序对照逐批编辑和割值，再在较大图上用 [M170](paper_maxflow_single_chain/flat.md) 的关联表计算投影差分。原测试 tools/run paper_maxflow_single_chain/checks/test_flat.py 独立保留。

## 三层和四层选割

运行 tools/run paper_maxflow_single_chain/checks/test_path_layers.py。检查[多层短前缀](paper_maxflow_single_chain/integration.md)中每条保留边的方向、需求和价格，并在非恒定点势下额外重装后缀。检查器还独立读取两份路径求解长回放的原图证书并核对守恒、容量、等值割和计数等式。

## 从原点势提前取割

~~~bash
tools/run paper_maxflow_single_chain/checks/test_read_cut.py
tools/run paper_maxflow_single_chain/checks/test_read_stage.py
~~~

[取割复核](paper_maxflow_single_chain/read_cut.md) 对比小图枚举值，另在零费用扰动下实际做 M102 势更新。两项都只检查割的读出。完整流的验收另见[联调记录](paper_maxflow_single_chain/integration.md)。

## 点高剪枝、标量分解与末图运输

~~~bash
tools/run paper_maxflow_single_chain/checks/test_heights.py
tools/run paper_maxflow_single_chain/checks/test_scalar.py
tools/run paper_maxflow_single_chain/checks/test_terminal.py
tools/run paper_maxflow_single_chain/checks/test_paired_scalar.py
~~~

前三项分别核对[点高](paper_maxflow_single_chain/heights.md)、[独立检查](paper_maxflow_single_chain/checkpoints.md)和[运输证书](paper_maxflow_single_chain/terminal.md)。第四项用两层平行组检查实际退点及末图满载边界。下列耗时较长的入口单独记录，不计入常规测试脚本数。

~~~bash
tools/run paper_maxflow_single_chain/checks/chain_delta.py
tools/run paper_maxflow_single_chain/checks/chain_delta.py --triangle
tools/run paper_maxflow_single_chain/checks/chain_terminal.py
tools/run paper_maxflow_single_chain/checks/chain_scalar.py
~~~

[第 16–17 节](paper_maxflow_single_chain/integration.md) 说明各入口分别采用的抽样方式、静态划分和末图测试。检查器重新读取原图流割证书并核对关键计数。它不重播中间状态。

## 合并条件与逐批执行记录

运行 tools/run paper_maxflow_single_chain/checks/test_prefix_work.py 检查 [M186–189](paper_maxflow_single_chain/prefix_work.md) 的改缓存、重建和窗口计数。运行 tools/run paper_maxflow_single_chain/checks/test_moments.py 与 tools/run paper_maxflow_single_chain/checks/test_scalar.py 对照 M190–195 的小图分支和精确矩。M196 的参数算术由全量 Lean 重编译检查。测试中的小窗口只核验局部行为。

运行 `tools/run paper_maxflow_single_chain/checks/test_size.py` 检查 [M196](paper_maxflow_single_chain/prefix_work.md) 的整数停机边界、窗口、整除和缓冲。另用 $S=2^b$ 在 $b$ 穿过二次幂时检查 $(q,d,\log_2 J)$。这些算术检查不检验图构造的隐含常数。

运行 `tools/run paper_maxflow_single_chain/checks/test_levels.py` 对照 [M197–200](paper_maxflow_single_chain/sweep_cut.md) 的逐水平等式、割宽、大小、捕获量和降序扫描的返回值。

运行 `tools/run paper_maxflow_single_chain/checks/test_epoch_reset.py` 检查改缓存后立即全读、连续全读和强制从零势重装的分账。阶段切换由测试指定。

运行 `tools/run paper_maxflow_single_chain/checks/test_static_node.py` 对照 [M201–215](paper_maxflow_single_chain/static_node.md) 的精确条件概率、分割优先级、误收路径与多次外端口剪枝。

## 分区、安装与存活森林

~~~bash
tools/run paper_maxflow_single_chain/checks/test_cone_record.py
tools/run paper_maxflow_single_chain/checks/test_layer_record.py
tools/run paper_maxflow_single_chain/checks/test_record_chain.py
~~~

[M216–234](paper_maxflow_single_chain/tree_record.md) 的第一组测试从程序输出的记录复算各锥、停止比较、后序负载和整行费用。第二组在两层精确商图上核验删边、重定根、梯度改动和指定移势。两者都用慢速独立计算作对照。全族整数乘权继续运行 checks/test_ranked.py。

第三组对受控失败和 1,024 步零势前缀中实际新建的每一轮树做同样的记录复核。每段单独清空树族缓存。

## 一棵执行树的核对

运行 `tools/run paper_maxflow_single_chain/checks/test_execution.py`。用精确分数核对 [M235–248](paper_maxflow_single_chain/execution.md) 的逐层费用和扰动隔离，再对两层程序逐次验证硬币位置、整族均值与恢复费用。M249–253 的分布等式由全库 Lean 重放检查，图上分支另见 `tools/run paper_maxflow_single_chain/checks/test_static_node.py`。

运行 `tools/run paper_maxflow_single_chain/checks/test_unit_gap.py`。对 320 个有向图按二次幂范围扰动，检查 [M143 的单位换流版](paper_maxflow_single_chain/slack.md) 的散度、费用分离、原费用符号和最终流割。此处用独立增广法给出参考势，不运行动态阶段。

另运行 `tools/run paper_maxflow_single_chain/checks/chain_gap.py` 对照 [第 19 节长回放](paper_maxflow_single_chain/integration.md) 与 [原始输出](paper_maxflow_single_chain/evidence/gap_single.txt)。该脚本独立于 `test_*.py` 清单，`validate.py` 会另行检查已记录的流割等值与分支计数。

运行 `tools/run paper_maxflow_single_chain/checks/test_table_log.py` 核对 [M263–278](paper_maxflow_single_chain/table_work.md) 对应的跨层传递、点高剪枝、同批取消与缓冲刷新。容量 200 时出现一次预期拒绝，详见第 7 节。

运行 `tools/run paper_maxflow_single_chain/checks/test_packing.py` 核对 [M279–280](paper_maxflow_single_chain/table_work.md) 第 8 节。检查 165 组对数规模、825 个窗口取整边界、353 次非全保留的取样率和 30,183 个档位。规模与历史为合成输入。

## 重新执行并比对

[重放脚本](tools/recheck.py) 对六项数值测试启用 NumPy 并设 `OPENBLAS_NUM_THREADS=1`，其余仍用 `-BS`。脚本依次执行现行测试，并与 [Python 输出](tools/tests.txt) 逐行比较。可用多个进程。加 full 选项还执行[第 20 节](paper_maxflow_single_chain/integration.md)完整倍率回放，耗时明显更长。程序只读记录。只执行 validate.py 会核对清单、文档引用、声明名及保存的流割证书，不会重新运行这些求解器。参考环境为 Python 3.8，随机序列和集合遍历顺序随版本而变。

~~~bash
python3 -B tools/recheck.py --jobs 6
python3 -B tools/recheck.py --jobs 6 --full
tools/run paper_maxflow_single_chain/checks/chain_last.py
tools/run paper_maxflow_single_chain/checks/chain_last.py --triangle
~~~

研究分支另用 [高权图实验](research_polylog_maxflow/checks/test_light_core.py) 检查有向转运、闭集、提前恢复、稠密例和第 9 节的反向归约。单独复现可运行 `tools/run research_polylog_maxflow/checks/test_light_core.py`。详见[静态判别](research_polylog_maxflow/light.md)。

运行 `tools/run research_polylog_maxflow/checks/test_coarse_recovery.py` 检验[第 10 节](research_polylog_maxflow/light.md)用原供需和较小最大流恢复的路径。近似势由慢算法生成，此项不测试求势时间。

运行 `tools/run research_polylog_maxflow/checks/test_direct_recovery.py` 复核[原图势归约](research_polylog_maxflow/direct.md)，含并列平行路和大小检查。

运行 `tools/run research_polylog_maxflow/checks/test_price_repair.py` 和 `tools/run research_polylog_maxflow/checks/test_recursive_price.py` 核查[价格修复](research_polylog_maxflow/price_repair.md)及[批量移势](research_polylog_maxflow/price_batch.md)。前者在子图上调用独立增广法，后者只用自身解子图。另可运行 `tools/run research_polylog_maxflow/checks/price_stress.py` 对照[压力记录](research_polylog_maxflow/evidence/price_stress.txt)，它未纳入默认回归。

运行 `tools/run research_polylog_maxflow/checks/test_price_guards.py` 检查[旧规则限制](research_polylog_maxflow/price_barrier.md)的确定性条件和[新半径更新](research_polylog_maxflow/price_radius.md)。运行 `tools/run research_polylog_maxflow/checks/test_price_radius.py` 穷举小图的有界势步和流割结果。控制费用未用于估计下界的概率。

运行 `tools/run research_polylog_maxflow/checks/test_multi_price.py` 核对[多源多汇更新](research_polylog_maxflow/multi_price.md)的全弧证书、半整数取整、逐轮失衡和流割结果。

运行 `tools/run research_polylog_maxflow/checks/test_price_series.py` 复核[串并联消元](research_polylog_maxflow/price_series.md)及[加宽出口、交叉弧](research_polylog_maxflow/wide_guards.md)的受控图族。

运行 `tools/run research_polylog_maxflow/checks/test_cut_factors.py` 核查[边界割表](research_polylog_maxflow/cut_factors.md)的需求拆分、同块重复交换和原图最大流最小割。

运行 `tools/run research_polylog_maxflow/checks/test_cut_batches.py` 核查[批量端口交换](research_polylog_maxflow/cut_batches.md)的共享瓶颈、半值子流和逐批整数舍入。

运行 `tools/run research_polylog_maxflow/checks/test_cut_obstruction.py` 在有限图上核查[收缩限制](research_polylog_maxflow/cut_obstruction.md)中的支撑计数。

运行 `tools/run research_polylog_maxflow/checks/test_scale_merge.py` 核对[合并与容量缩放](research_polylog_maxflow/scale_merge.md)的子流提取、枚举割和跨界修复，以及[随机平分的限制](research_polylog_maxflow/scale_limits.md)。最后一行对四种规模各打乱六次点序和边序。每次还独立检查不限长度的阻断能否一次完成。工作量列只计块规模乘阶段数。

运行 `tools/run research_polylog_maxflow/checks/test_reversal.py` 检查[按批次撤流](research_polylog_maxflow/reversal.md)的残量分摊、距离增长、指定流量、阶段截断和枚举割。对照逐弧撤销，另核对 36 种高度的首次撤流距离与多块下界。

运行 `tools/run research_polylog_maxflow/checks/test_local_reversal.py` 核对[跨阶段维护](research_polylog_maxflow/local_reversal.md)。2,500 次独立反向阻断检查之外，四组各 1,200 次随机测试逐轮重算字典序最短距离。完整列举版还核对所有紧弧和原版逐轮结果。最后对照共享入口上的紧弧数、按需取弧数和堆操作计数。

运行 `tools/run research_polylog_maxflow/checks/test_shore.py` 核对[端点收缩](research_polylog_maxflow/shore.md)的 1,350 次枚举割对照与共享出口图族。输出的收缩后阶段数和点标号改写次数只计余图求解，预处理、恢复与验收另计。

运行 `tools/run research_polylog_maxflow/checks/test_budget_shore.py` 核对[阈值和独立限流](research_polylog_maxflow/budget_shore.md)。2,000 次枚举割对照中有 400 次同时穷举候选点集和预算，独立重算分量。另有非整除的分流、实际超量截断、宽整数容量及新旧收缩对照。

运行 `tools/run research_polylog_maxflow/checks/test_budget_fill.py` 检查[总量舍入](research_polylog_maxflow/budget_examples.md)和残量修复的 1,200 次枚举割对照。测试分别统计无需增广、实际增广和缺口超出预算后转入其他算法的次数。

运行 `tools/run research_polylog_maxflow/checks/test_hall_split.py` 检查[按列合并](research_polylog_maxflow/hall_split.md)。1,200 个矩形分配问题穷举列集，2,000 张有向图穷举源汇割并逐叶核对计费，其中 40 张把容量左移 100 位。另对照[三条链共享出口和起点交换](research_polylog_maxflow/hall_limits.md)。输出的扫描量只计最短路例程，数组给出配对图的根修复轮数。最后一行检查成对右点图族的 603 个点序，含三组达到下界的顺序。

运行 `tools/run research_polylog_maxflow/checks/test_pivot.py` 检查[绕行分割](research_polylog_maxflow/pivot.md)及[四组实例](research_polylog_maxflow/pivot_examples.md)。4,200 张有向图对照枚举割，其中前 1,200 张另用按列分配联合求解。统计包含多点分割、部分修复和超预算转到直接求解的情形。实例输出区分根扫描次数、局部阶段数和按子图大小加权的工作量。

运行 `tools/run note_random_flow_path/checks/test_random_curve.py` 检查[随机分段二次路径](note_random_flow_path/random_curve.md)。28 张有理数精确求解的小图与一个单位立方体逐段核对驻点、守恒，最终与枚举割比较。`recross` 为总切换次数扣除各坐标阈值序号的净变化绝对值，离开再返回一次计二。

可选运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run note_random_flow_path/checks/curve_grid.py`，需要 NumPy。[记录](note_random_flow_path/evidence/curve_grid.txt)含单点源汇和整面源汇两种三维网格。最后一列是参数值，浮点求解在整数流割证书通过时提前退出，事件计数不作严格回归要求。

运行 `tools/run note_random_flow_path/checks/test_curve_locality.py` 核对[多步传播界](note_random_flow_path/curve_locality.md)，覆盖 120 个有理数算例、720 步局部改权和 120 次离开邻域再返回。运行 `tools/run note_random_flow_path/checks/test_curve_tail.py` 核对[小影响同向累积](note_random_flow_path/curve_tail.md)，这是浮点诊断。可选运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run note_random_flow_path/checks/curve_influence.py` 重做重复分层的[网格测试](note_random_flow_path/evidence/curve_influence.txt)，需要 NumPy。`off` 是退出激活的次数，`pairs_1e-3` 是加权相对影响至少千分之一的配对数，`jump` 是时间加权速度跳变范数之和，`relative` 和 `weighted` 分别为未加权及按接收边加权的相对影响之和。能量只积分到最后一次切换。

运行 `tools/run paper_box_sdd_qp/checks/test_barrier_reduce.py` 检查[静态消元](paper_box_sdd_qp/barrier_reduce.md)，以及 `tools/run paper_box_sdd_qp/checks/test_barrier_chain.py` 检查[顺次选择下界](paper_box_sdd_qp/barrier_chain.md)。两个程序都是浮点诊断。可选用 NumPy 运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run paper_box_sdd_qp/checks/barrier_grid.py` 复算[批量选择网格](paper_box_sdd_qp/evidence/barrier_grid.txt)。`steps` 是参数采样点数，`trials` 包括每个采样点的首次试算及重试，`sum_selected` 为各次试算前集合大小之和，`false_positive` 统计已入选但本段终点移动低于检测线的边次。程序用稠密求解并在流割验收成功后提前停止。

运行 `tools/run paper_box_sdd_qp/checks/test_barrier_screen.py` 检查[共端点筛选](paper_box_sdd_qp/barrier_screen.md)。它用回代求解串联例，按同一步长比较原选择规则，另在混合方向图上按预设势逐尺度检查覆盖。运行 `tools/run paper_box_sdd_qp/checks/test_barrier_lift.py` 检查[有符号双份图和路径下界](paper_box_sdd_qp/barrier_lift.md)，末列为逆矩阵总和除以两倍未正则化逆矩阵迹。两者均为浮点诊断，不执行完整递归。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_ports.py`，以有理数检查[删除和收缩](research_polylog_maxflow/barrier_ports.md)及[双侧杠杆筛选](research_polylog_maxflow/barrier_leverage.md)的代数界。另有两项可选 NumPy 诊断。
* `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/barrier_envelope.py` 对照[网格记录](research_polylog_maxflow/evidence/barrier_envelope.txt)。从第二个参数点开始，`accepted` 为区间通过步数，`split` 为其中使用异常坐标集的步数，`fallback` 是不通过步数，`actual_far`、`selected`、`extra` 分别为实测远坐标、入选坐标及多选坐标的累计次数。只在已通过步上检查漏选。
* `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/barrier_ports.py` 对照[合并响应记录](research_polylog_maxflow/evidence/barrier_ports.txt)，含随机系统、两组同向平行边和[定向网格](research_polylog_maxflow/barrier_grid_gap.md)。`box`、`split` 和 `fallback` 分别表示原判断的直接通过、分组后通过与未通过。最后四行用稠密线性代数验证定向网格的小规模数据。浮点程序不验证概率、总成本或一般图的统一覆盖。

运行 `tools/run paper_box_sdd_qp/checks/test_barrier_retries.py` 核对[温和更换](paper_box_sdd_qp/barrier_retries.md)的三次连续越界和标量不等式。可选用 NumPy 运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run paper_box_sdd_qp/checks/barrier_retries.py` 重放[串联和网格记录](paper_box_sdd_qp/evidence/barrier_retries.txt)。`nonzero` 只统计前一轮平方和高于 $10^{-8}$ 的温和更换。`max_mild_ratio` 是这些更换后与更换前平方和之比的最大值。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_damping.py` 核对[阻尼路径](research_polylog_maxflow/barrier_damping.md)与[图表示](research_polylog_maxflow/barrier_diagonal.md)。五种参数各 20 个有理数实例，反推右端，精确比较对角项变换、图求逆公式、物理驻点、能量和速度界。测试没有执行完整的递归调度。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_coupling.py` 对照[两条链的耦合缩放](research_polylog_maxflow/barrier_coupling.md)。两种轮数均只计加入负载的批次，不含最终认证。`probes` 是第二种图搜索时的试算数。按相同路径合并计算，原图的变量数仍按展开计。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_root_chain.py` 复算[根目标上的长链](research_polylog_maxflow/barrier_root_chain.md)。用有理数核对旧点的局部方程和参数，浮点回代检查新点。每批取四次试算的最大新增前缀，末列为最终归一化末端势向下取整。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_voltage.py` 以有理数核对[顶点残差谱判据](research_polylog_maxflow/barrier_voltage.md)、带符号偶环和根长链筛选。可选用 NumPy 运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/barrier_voltage.py` 重放[浮点网格对照](research_polylog_maxflow/evidence/barrier_voltage.txt)。`passed` 为存在通过尺度的步数，`selected` 合并接地与谱判据，`spectral_only_vs_decrement` 统计谱判据安全而同一预测处单个牛顿误差界未认证的边次。最后一列为相对导数尺度超过程序浮点容差的势差偏差步数。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_centered.py` 检查[中心化判据](research_polylog_maxflow/barrier_centered.md)的加权图不等式、路由能量和逐边电阻界。另有二分图和长环的精确试探向量计算。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_patches.py` 核对[跨块电流](research_polylog_maxflow/barrier_patches.md)的投影、收缩、自环和分层。32 个有理数图的 520 种限制均直接计算矩阵，另测三组带权环。`increased diagonals` 计存在至少一条边对角元增大的限制数。

运行 `tools/run research_polylog_maxflow/checks/test_barrier_boundary.py` 核对[真实终点的重试界](paper_box_sdd_qp/barrier_true_tail.md)和[边界净注入](research_polylog_maxflow/barrier_boundary.md)。另以整数缩放检查两角向均匀分布的流。可选用 NumPy 运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/barrier_patch_grid.py` 重放[三维网格记录](research_polylog_maxflow/evidence/barrier_patch_grid.txt)。`rank` 是分块投影差的秩，`mixed_squares` 计跨块单位方格，最后一列计贪心取出的边不相交方格。

运行 `tools/run paper_box_sdd_qp/checks/test_barrier_true_tail.py`，在[串联下界](paper_box_sdd_qp/barrier_chain.md)上浮点重放每轮选边，独立对照[真实尾部势](paper_box_sdd_qp/barrier_true_tail.md)。末列计更换后仍有遗漏真实远边的轮数。

运行 `tools/run paper_box_sdd_qp/checks/test_barrier_fast_chain.py` 核对[非线性链](paper_box_sdd_qp/barrier_fast_chain.md)。前两项统计链长参数和更换批次，后两项为最大单批推进距离和末轮末弧增量电流向下取整。末轮另用 45 位十进制算术检查源端残差异号。

运行 `tools/run paper_box_sdd_qp/checks/test_barrier_primal.py` 复核[原变量全局筛选](paper_box_sdd_qp/barrier_primal.md)。检查有符号双层消元、梯形图方格及聚合叶路径。末列为真实解末端归一化位移向下取整。

运行 `tools/run research_polylog_maxflow/checks/test_walk_pack.py` 复核[共享游走电路](research_polylog_maxflow/walk_pack.md)。用整数价格与份数检查库存、重复用边、前缀开销以及残量图上的舍入。小图的真实缺口逐批用枚举割独立计算。

运行 `tools/run research_polylog_maxflow/checks/test_walk_trees.py` 检查[按价补充游走](research_polylog_maxflow/walk_trees.md)的两种门槛、三段串联重建和整面供需网格。`face grid` 各列为边长、删边种子（零为完整图）、整数流值、整数增广批次、总建电路次数。

运行 `tools/run research_polylog_maxflow/checks/test_walk_labels.py` 复核[在线增广](research_polylog_maxflow/walk_labels.md)。依次检查持久路径、分层可达性、逐次通知、枚举割、平行通道、三维网格和稀疏无环下界。网格给出整个整数求解的阶段数，其他两组只计第一批分数增广。

运行 `tools/run research_polylog_maxflow/checks/test_walk_gap.py` 对照[单阈值归约](research_polylog_maxflow/walk_gap.md)。逐次核对延迟和真实价格，枚举全部割检查分数流近似比，测试使用全图最短路提供路径。

运行 `tools/run research_polylog_maxflow/checks/test_walk_slots.py` 复核[跨层容量共享](research_polylog_maxflow/walk_slots.md)。350 个含重边和自环的小图样本用枚举割验收。整面供需网格给出边长、删边种子、整数最大流值和各批接受的预算。最后三行比较连接弧优先和出口优先时首次接受的预算。

运行 `tools/run research_polylog_maxflow/checks/test_walk_height.py` 复核[单标号更新](research_polylog_maxflow/walk_height.md)。500 张小图枚举割，另核对单点更新、启用全图重算、缩小的高价快照和统一初价重放。`face grid` 给出边长、删边种子、流值、整数批数、全程过期刷新次数、单次试验中一条弧的最大刷新次数和全程额外重算次数。

运行 `tools/run research_polylog_maxflow/checks/test_walk_regions.py` 检查[局部重算](research_polylog_maxflow/walk_regions.md)。前两组分别用普通初价和出口分组初价，第三组按价格和外部标号独立切分时间。`branches` 统计缩小高价快照的支路数、弧数、总刷新、计数事件、旧版本刷新、重算体积和根重算次数。`face grid` 统计网格边长、删边种子、整数流值、整数批数、总刷新、重算体积和根重算次数。

运行 `tools/run research_polylog_maxflow/checks/test_walk_waves.py` 核对[连续出口下界](research_polylog_maxflow/walk_waves.md)的常数与缩小试验。`waves` 依次记录列数、是否打乱区域顺序、弧数、推送量、未用行数、强制改写下界、实测上升数、计数事件和重算体积。

运行 `tools/run research_polylog_maxflow/checks/test_walk_meet.py` 核对[成对起点](research_polylog_maxflow/walk_meet.md)。测试投影重复、撤流、随机枚举割和最短路审计。`middle face` 与 `auto gates` 在实例参数后列弧数、整数最大流、整数批数、全部猜测中截断距离严格上升的点次与加权体积。

运行 `tools/run research_polylog_maxflow/checks/test_curve_batches.py` 核对[整段筛选](research_polylog_maxflow/curve_batches.md)的有理数投影和两种补偿。另用 NumPy 运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_batches.py` 重放[整面供需实验](research_polylog_maxflow/evidence/curve_batches.txt)。末三列为单个通过区间的最大切换数、通过区间的候选总数和包括失败父节点的候选总数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_batch_bits.py` 核对[端点重置](research_polylog_maxflow/curve_batch_bits.md)。在保留左端符号的干扰下，72 个二进端点逐个与枚举激活集比较。

运行 `tools/run research_polylog_maxflow/checks/test_curve_time.py` 核对[时间聚合](research_polylog_maxflow/curve_time.md)中的局部逆、投影交换和前缀计费。另用 NumPy 运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_time.py` 重放[漏项实验](research_polylog_maxflow/evidence/curve_time.txt)，运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_promote.py` 重放[空集扩充与倍增实验](research_polylog_maxflow/evidence/curve_promote.txt)。三者分别是有理数公式检查、给定真实切换支撑的诊断和自主决定加入哪些坐标的稠密实现。

运行 `tools/run research_polylog_maxflow/checks/test_curve_guard.py` 核对[首次越界查询](research_polylog_maxflow/curve_guard.md)的局部列扩充与读数复用，运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_guard.py` 重放[网格诊断](research_polylog_maxflow/evidence/curve_guard.txt)。`support` 计所有监测加入，`decoded` 是分桶后需要精确核对的编号数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_ranges.py` 核对[动态平方和归约](research_polylog_maxflow/curve_ranges.md)的端点差、刷新与区间搜索。运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_range_grid.py` 对照[整面供需网格](research_polylog_maxflow/evidence/curve_range_grid.txt)。`difference_checks` 计有过状态更新且单独核对端点差的内部节点，`stale` 计退出节点时未刷新的坐标次。

运行 `tools/run note_random_flow_path/checks/test_curve_online.py` 复核[通用在线接口的限制](note_random_flow_path/curve_online.md)。检查固定负载、一次性曲率增加、不同输出弧、布尔乘积和两种查询精度的分离。

运行 `tools/run research_polylog_maxflow/checks/test_curve_anchor.py` 核对[局部二次近似](research_polylog_maxflow/curve_anchor.md)的单点更新、最优值增长和高次幂漂移。运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_anchor_grid.py` 对照[网格检查](research_polylog_maxflow/evidence/curve_anchor_grid.txt)。`nonmax` 为选中非最大偏移的次数，最后一列是刷新前最大归一化偏移与试验半径之比。

运行 `tools/run research_polylog_maxflow/checks/test_curve_chords.py` 检查[两端差](research_polylog_maxflow/curve_chords.md)第 4 节的短区间。在同一时刻人工扰动展开点，用 100 位十进制重解所有刷新，报告端点对总数和达到门槛的对数比变化数。另运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_chord_grid.py` 对照[二进合并检查](research_polylog_maxflow/evidence/curve_chord_grid.txt)，最后两列为直接舍入偏移差的非零数和总条目数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_packets.py` 检查[列抽样](research_polylog_maxflow/curve_packets.md)的加权游走期望、二阶矩、两端投影和五项级数。运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_packet_grid.py` 重放[周期网格实验](research_polylog_maxflow/evidence/curve_packet_grid.txt)。最后两列为稀疏报告数和补零后的最大误差，独立的盒内线性解只用于验收。

运行 `tools/run research_polylog_maxflow/checks/test_curve_duplex.py` 核对[双向抽样](research_polylog_maxflow/curve_duplex.md)。用有理数计算两端真差、路径均值和二阶矩，另以随机估计选择下一轮改写位置。末两列为向右端和向左端抽取的级数样本数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_pair.py` 检查[流量和对偶梯度](research_polylog_maxflow/curve_pair.md)的时钟、单列动作与重复输入的二进计费。运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_pair_grid.py` 重放[稠密诊断](research_polylog_maxflow/evidence/curve_pair_grid.txt)。`sum_sq` 是各轮逐弧修改次数平方的总和，`max_scale` 比较同一轮内每条弧的曲率平方根与轮初值，取两个方向倍率的最大值。

运行 `tools/run research_polylog_maxflow/checks/test_curve_pair_restore.py` 复核[两侧修复](research_polylog_maxflow/curve_pair.md)的整数分子和边界，运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_pair_restore.py` 重放[连续多轮验收](research_polylog_maxflow/evidence/curve_pair_restore.txt)。末三列为 M64 割更新次数、包含重试的求解次数、树上处理非零残差的轮数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_ladder.py` 检查[轮内尺度反例](research_polylog_maxflow/curve_ladder.md)的单位网格嵌入、相邻面复制、交叉点和参数不等式。末三行只用整数核对大规模参数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_stream.py` 检查[单向读数校准](research_polylog_maxflow/curve_stream.md)。输出八次自适应重放的样本总数、截断次数、流量与梯度重读次数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_frame.py` 检查[可行方向下降](research_polylog_maxflow/curve_frame.md)的单步和六组基。运行 `tools/run research_polylog_maxflow/checks/curve_frame_grid.py` 对照[双支路连续试验](research_polylog_maxflow/evidence/curve_frame_grid.txt)，后两列为接受的下降步数和验收的流割值。

运行 `tools/run research_polylog_maxflow/checks/test_curve_separator.py` 核对[边界能量](research_polylog_maxflow/curve_separator.md)的持久化表和全部二进区间。末三列为访问的结点数、剪枝次数和返回的叶子数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_skew.py` 核对[基本环和基本割](research_polylog_maxflow/curve_skew.md)的静态选树、质量平衡及下降量。运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_skew_grid.py` 对照[整面供需连续试验](research_polylog_maxflow/evidence/curve_skew_grid.txt)。使用浮点回溯和启发式重建，最后一列为已验收的流割值。

运行 `tools/run research_polylog_maxflow/checks/test_curve_draw.py` 逐项检查[直接抽样](research_polylog_maxflow/curve_draw.md)的条件期望和单边换树。运行 `tools/run research_polylog_maxflow/checks/test_curve_draw_barrier.py` 核对[分档反例](research_polylog_maxflow/curve_draw_barrier.md)的两侧根、路径及大参数不等式。运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_draw_grid.py` 对照[无回溯连续试验](research_polylog_maxflow/evidence/curve_draw_grid.txt)。最后三列为最大残差、定期抽查的权重比最大值及整数流割值。

运行 `tools/run research_polylog_maxflow/checks/test_curve_draw_rails.py` 核对[双轨道下界](research_polylog_maxflow/curve_draw_rails.md)。前三行按缩小长度逐边构造两面网格并删除指定横档测最短绕路，末四行用精确分数检查证明参数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_split.py` 核对[成对换基](research_polylog_maxflow/curve_split.md)的有理恒等式、分流与代价。运行 `OPENBLAS_NUM_THREADS=1 PYFLAGS=-Bu tools/run research_polylog_maxflow/checks/curve_split_grid.py` 对照[整面网格记录](research_polylog_maxflow/evidence/curve_split_grid.txt)。

运行 `tools/run research_polylog_maxflow/checks/test_curve_split_rails.py` 检查[双通道下界](research_polylog_maxflow/curve_split_rails.md)的几何、净流差和常数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_boxes.py` 核对[随机网格路由](research_polylog_maxflow/curve_boxes.md)的正反查询、两种端面连接、守恒与交叉项。

运行 `tools/run research_polylog_maxflow/checks/test_curve_aspect.py` 核对[按方向分层](research_polylog_maxflow/curve_aspect.md)的代表原像、稀有事件、转置行和净流守恒。

运行 `tools/run research_polylog_maxflow/checks/test_curve_axes.py` 核对[三轴独立尺度](research_polylog_maxflow/curve_axes.md)的层概率、原像个数、两种补偿因子、守恒及转置行。

运行 `tools/run research_polylog_maxflow/checks/test_curve_axes_cut.py` 核对[同轴分离](research_polylog_maxflow/curve_axes.md)的完整网格、源割、内部参考环流和计数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_slices.py` 检查[一维核](research_polylog_maxflow/curve_slices.md)的吸收、耦合、绝对差和抽样质量界。运行 `tools/run research_polylog_maxflow/checks/test_curve_slices_grid.py` 核对有理矩形展开与三维逐段穿越期望，另对取自支撑的具体列验证守恒。

运行 `tools/run research_polylog_maxflow/checks/test_curve_detours.py` 核对[替代路](research_polylog_maxflow/curve_detours.md)的换路、计数器、路径守恒和出现表转置。

运行 `tools/run research_polylog_maxflow/checks/test_curve_catalog.py` 检查[通用抽样表](research_polylog_maxflow/curve_catalog.md)的两次压缩。用上下两个有理矩阵作保守消元，`negative pivot` 是预期的欠采样失败见证。

运行 `tools/run research_polylog_maxflow/checks/test_curve_verify.py` 检查[抽样表验收](research_polylog_maxflow/curve_verify.md)。末五项为完整表的结果，以及分别破坏线性空间、费用阈值、对称性和覆盖后的拒绝阶段。

运行 `tools/run note_cycle_reduction/checks/test_curve_bridge.py` 用整数递推核对[条件方差](note_cycle_reduction/curve_bridge.md)。运行 `tools/run note_cycle_reduction/checks/test_curve_bridge_grid.py` 检查端口打包、闭合游走和全环流空间上的矩阵下界。

运行 `tools/run note_cycle_reduction/checks/test_curve_bridge_reverse.py` 核对[反向提取](note_cycle_reduction/curve_bridge_reverse.md)的边不交性、长度、逐列不等式和总迹收费。

运行 `tools/run research_polylog_maxflow/checks/test_curve_joint.py` 检查[同一输入的双侧投影](research_polylog_maxflow/curve_joint.md)的局部权重、二进合并和未补偿的反例。另运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_joint_grid.py` 做稠密数值对照，需 NumPy。

运行 `tools/run research_polylog_maxflow/checks/test_curve_joint_slow.py` 在一条和两条弱连接上精确计算[慢方向修正](research_polylog_maxflow/curve_joint_slow.md)前后的 Frobenius 误差。

运行 `tools/run research_polylog_maxflow/checks/test_curve_pivot.py` 检查[抽样换档](research_polylog_maxflow/curve_pivot.md)的近似换档、条件期望下降和带覆盖的区间读数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_pivot_blocks.py` 核对[换档列](research_polylog_maxflow/curve_pivot_blocks.md)、边界势差、两级能量剪枝和每个操作前缀。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_pivot_grid.py` 在保留代理的三张接线三维网格上数值重放[双侧换档](research_polylog_maxflow/curve_pivot.md)，需 NumPy。

运行 `tools/run research_polylog_maxflow/checks/test_curve_pivot_sweep.py` 检查[跨换档能量和行和下界](research_polylog_maxflow/curve_pivot_sweep.md)的二次账、带回弧的全投影、网格嵌入和串并联计算。

运行 `tools/run note_single_conductance/checks/test_curve_balance.py` 核对[单套电导](note_single_conductance/curve_balance.md)的物理路由、最坏符号、容量相似变换、电导扰动公式和串联压缩试验。

运行 `tools/run note_single_conductance/checks/test_curve_balance_path.py` 核对[固定权重试算](note_single_conductance/curve_balance_path.md)的投影残差、区间延伸、环流修复和接受拒绝两种情形。另用 `OPENBLAS_NUM_THREADS=1 tools/run note_single_conductance/checks/curve_balance_grid.py` 重放[浮点试验](note_single_conductance/evidence/curve_balance_grid.txt)，需要 NumPy，末端验收整数流割。

运行 `tools/run note_single_conductance/checks/test_curve_balance_ladder.py` 检查[网格急转附例](note_single_conductance/curve_balance_ladder.md)的单元响应、嵌入和权重。

运行 `tools/run research_polylog_maxflow/checks/test_flow_cut_groups.py` 和 `tools/run research_polylog_maxflow/checks/test_flow_cut_lift.py` 可依次重放[原图分组](research_polylog_maxflow/flow_cut_groups.md)与[修正维数](research_polylog_maxflow/flow_cut_lift.md)的[检查记录](research_polylog_maxflow/evidence/flow_cut_groups.txt)。小图用有理数消元，对照穷举分组、独立守恒投影和残量搜索。随机网格最后一列表示指定源割总量的最小能量还原能否通过盒约束。程序未实现有限精度椭球法。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/test_flow_box_angle.py` 重放[有向盒投影](research_polylog_maxflow/flow_box_angle.md)的[数值记录](research_polylog_maxflow/evidence/flow_box_angle.txt)。需要 NumPy。小图穷举最小割，网格另用独立残量搜索对照。只用浮点数诊断中间角度和小维优化，结果用原图整数流割验收。记录中的 stop 指当前参数下不再继续试探。

依次运行 `tools/run paper_order_scan/checks/test_flow_order.py` 和 `OPENBLAS_NUM_THREADS=1 tools/run paper_order_scan/checks/test_flow_order_comparison.py` 重放[整串有向割](paper_order_scan/flow_order.md)和[双轨例](paper_order_scan/flow_order_strip.md)的[记录](paper_order_scan/evidence/flow_order.txt)。前者用有理数核对前缀不等式、对偶界、内积下降、格距误差和按已知最优势构造的最近流。后者用 NumPy 提议电流次序和运行原选势差算法。比较中的目标值由独立程序或构造给出，只验可行性，未假设获得一般图的选序保证。

[带费用的前缀扫描](paper_order_scan/flow_order_cost.md)的[检查记录](paper_order_scan/evidence/flow_order_cost.txt)依次运行以下三项。第一项核对区间覆盖与有初始费用的盒修正。第二项对已知可行目标验收整数流，使用 NumPy 生成次序与备选步。第三项只在至多四个点的图上穷举排序，另穷举整数流复核费用。

```sh
tools/run paper_order_scan/checks/test_flow_order_cost.py
OPENBLAS_NUM_THREADS=1 tools/run paper_order_scan/checks/test_flow_order_predict.py
tools/run paper_order_scan/checks/test_flow_order_mincost.py
```

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_order_scan/checks/test_flow_order_search.py` 重放[未知目标值的二分](paper_order_scan/evidence/flow_order_search.txt)。只保留点势次序，按实际发现的割收紧上界。不使用对照算法输入最优值，若迭代未决则停止并记录。

依次运行 `tools/run paper_order_scan/checks/test_flow_order_share.py` 和 `tools/run paper_order_scan/checks/flow_order_bridge.py` 重放[割间费用分摊](paper_order_scan/flow_order_share.md)的[检查记录](paper_order_scan/evidence/flow_order_share.txt)。逐行展开对照 650 组区间，在 400 张混合费用图上核对最优点势、随机方向和免费跳层弧，另对 180 组交叉割检查分摊、忽略入割流和真实增益之间的不等式。五张三维网格逐点验算电势、共同的前缀可行向量、试送后强制通流的层以及实际点势收益。

运行 `OPENBLAS_NUM_THREADS=1 tools/run note_far_field_lower_bound/checks/curve_far_run.py` 重放[批量重建](note_far_field_lower_bound/curve_far_batch.md)的[记录](note_far_field_lower_bound/evidence/curve_far.txt)。稠密对照检查剪枝后投影、旧加项下传、历史版本和位移，另测按颜色探测和电导插值。运行 `OPENBLAS_NUM_THREADS=1 tools/run note_far_field_lower_bound/checks/curve_far_ground.py` 复核[统一接地与移除](note_far_field_lower_bound/curve_far_ground.md)，含不连通图。两项均需 NumPy，均未实现全部快速数据结构。

运行 `tools/run research_dynamic_shortcuts/checks/curve_credit_cover.py` 核对[分裂额度](research_dynamic_shortcuts/curve_credit_cover.md)的[记录](research_dynamic_shortcuts/evidence/curve_credit_cover.txt)。测试抽象嵌套集合上的额度更新，以及高分支树路编号的精确拼接。未连跑全动态距离与推流。

运行 `tools/run research_dynamic_shortcuts/checks/curve_batch_mask.py` 核对[批内封边](research_dynamic_shortcuts/curve_batch_mask.md)的[三维网格记录](research_dynamic_shortcuts/evidence/curve_batch_mask.txt)。给定小侧和建树顺序，核对临时封边、永久删除和连通分组。没有模拟远对触发和整套时间区间。

运行 `tools/run research_dynamic_shortcuts/checks/curve_tier_hops.py` 核对[分档半径](research_dynamic_shortcuts/curve_tier_hops.md)的[三维网格记录](research_dynamic_shortcuts/evidence/curve_tier_hops.txt)。给定相互隔开的终端块，在三种单位边细分下分别统计实际走法、压缩编号和断边撤回。未连跑外层窗口、分档搜索或精确流。

依次运行 `tools/run research_dynamic_shortcuts/checks/curve_path_carve.py` 和 `tools/run research_dynamic_shortcuts/checks/curve_path_birth.py`，核对[长路片段](research_dynamic_shortcuts/curve_path_carve.md)的[相交分组记录](research_dynamic_shortcuts/evidence/curve_path_carve.txt)和[延迟副本记录](research_dynamic_shortcuts/evidence/curve_path_birth.txt)。标记与首次相交按位置扫描，后者用 Dijkstra 树作同根路径，均未实现快速路径查询。

依次运行 `tools/run research_dynamic_shortcuts/checks/curve_voltage.py` 和 `tools/run research_dynamic_shortcuts/checks/curve_voltage_tour.py` 核对[循环层归约](research_dynamic_shortcuts/curve_voltage.md)的[动态查询记录](research_dynamic_shortcuts/evidence/curve_voltage.txt)和[欧拉区间推流记录](research_dynamic_shortcuts/evidence/curve_voltage_tour.txt)。前者重算捷径并用隐式 BFS 查层号差，后者逐步扫描树路与欧拉区间。两者都未调用外部森林算法。

运行 `tools/run paper_maxflow_cycle_table/checks/curve_sample_retire.py` 核对[按长度抽样与换版清账](paper_maxflow_cycle_table/curve_sample_retire.md)的[精确计数记录](paper_maxflow_cycle_table/evidence/curve_sample_retire.txt)。检查带号下推、重孩子倍增、每个整数秩及重复槽。另运行 `tools/run paper_maxflow_cycle_table/checks/curve_retire_flow.py` 核对[网格整数恢复](paper_maxflow_cycle_table/evidence/curve_retire_flow.txt)，使用枚举环、浮点价格和试探步长。

依次运行 `tools/run research_dynamic_shortcuts/checks/curve_fragment_forest.py` 和 `tools/run research_dynamic_shortcuts/checks/curve_fragment_terminals.py`，核对[断片代表与预留链](research_dynamic_shortcuts/curve_fragment_forest.md)的[整球及接头记录](research_dynamic_shortcuts/evidence/curve_fragment_forest.txt)和[动态终端记录](research_dynamic_shortcuts/evidence/curve_fragment_terminals.txt)。整球检查只展开一层切段和直接子森林。另运行 `tools/run research_dynamic_shortcuts/checks/curve_fragment_layers.py` 核对[五层分区记录](research_dynamic_shortcuts/evidence/curve_fragment_layers.txt)，分别用精确距离闭包和各层基本环切段，检查每份指定副本唯一、从球心查整球和虚边逐步展开。

运行 `tools/run research_dynamic_shortcuts/checks/curve_terminal_subgraph.py` 核对[小终端集短路子图](research_dynamic_shortcuts/curve_terminal_subgraph.md)的[动态网格记录](research_dynamic_shortcuts/evidence/curve_terminal_subgraph.txt)，含两种低阈值反例。单档精确分量替代分档覆盖。另运行 `tools/run research_dynamic_shortcuts/checks/curve_terminal_replay.py` 检查[已知删除历史时的两遍回放](research_dynamic_shortcuts/evidence/curve_terminal_replay.txt)。

运行 `tools/run research_dynamic_shortcuts/checks/curve_decremental_trees.py` 检查[断片接线](research_dynamic_shortcuts/curve_decremental_trees.md)的[梯形图记录](research_dynamic_shortcuts/evidence/curve_decremental_trees.txt)。前一类保留完整连通分量覆盖，后一类强制分裂以核验历史路径。

运行 `tools/run research_dynamic_shortcuts/checks/curve_forest_rope.py` 复核[欧拉区间树路](research_dynamic_shortcuts/curve_forest_rope.md)的[动态记录](research_dynamic_shortcuts/evidence/curve_forest_rope.txt)。显式运行两层 AVL，核对精确树路与编号，不测外部覆盖和完整最大流。另运行 `tools/run research_dynamic_shortcuts/checks/curve_rope_flow.py` 检查[共享子路和空步的推流计数](research_dynamic_shortcuts/evidence/curve_rope_flow.txt)。

运行 `tools/run research_dynamic_shortcuts/checks/curve_time_steiner.py` 核对[全动态带权捷径](research_dynamic_shortcuts/curve_time_steiner.md)的[网格记录](research_dynamic_shortcuts/evidence/curve_time_steiner.txt)。单档单分区，另有强制分裂的计数测试，未接入后续环表。

运行 `tools/run research_dynamic_shortcuts/checks/curve_bucket_cover.py` 复核[分档覆盖](research_dynamic_shortcuts/curve_bucket_cover.md)的[单份分区记录](research_dynamic_shortcuts/evidence/curve_bucket_cover.txt)。以逐次拉开的点列检查同色复用、交错枚举和后到点保护，另用放宽的壳权重比例触发降级。

运行 `tools/run research_dynamic_shortcuts/checks/curve_timed_router.py` 检查[在线立方体连接](research_dynamic_shortcuts/curve_timed_router.md)的[精确二进计算](research_dynamic_shortcuts/evidence/curve_timed_router.txt)，逐步与枚举中点的均值核对，另测集中更新同一端点。

运行 `tools/run research_dynamic_shortcuts/checks/curve_timed_fill.py` 重放[跨时间填充](research_dynamic_shortcuts/curve_timed_fill.md)的[网格快照](research_dynamic_shortcuts/evidence/curve_timed_fill.txt)。显式注入标记，每个时刻重建比较连接，不用这些快照估计全程改写量。

运行 `tools/run paper_static_cycle_family/checks/curve_nested_online.py` 复核[在线分区和两类标记](paper_static_cycle_family/curve_nested_online.md)的[小图记录](paper_static_cycle_family/evidence/curve_nested_online.txt)。使用精确短路作替代，检查路径失效、旧路保留、分区覆盖和整系数分解。另测人为降低阈值后标记到达底层的情形。

运行 `tools/run paper_static_cycle_family/checks/curve_weighted_partition.py` 复核[确定性带权分区](paper_static_cycle_family/curve_nested_online.md)的[扫描量记录](paper_static_cycle_family/evidence/curve_weighted_partition.txt)。在三维网格、两条路径和星图上核对 11 个尺度。

运行 `tools/run paper_static_cycle_family/checks/curve_linear_fill.py` 复核[带权线性分解](paper_static_cycle_family/curve_linear_fill.md)的[有理数记录](paper_static_cycle_family/evidence/curve_linear_fill.txt)。用小图全体球和实际最短路代替稀疏覆盖及虚边，检查跨尺度等式、列费用、投影幂等和简单环还原。

运行 `tools/run paper_static_cycle_family/checks/curve_nested_cubes.py` 复核[嵌套填充](paper_static_cycle_family/curve_nested_cubes.md)的[整数记录](paper_static_cycle_family/evidence/curve_nested_cubes.txt)。在 46 边梯形图上分别用理论阈值和压力阈值建表，另在多组指定嵌套集合上核对展开坐标。未测大图运行时间。

运行 `tools/run paper_static_cycle_family/checks/curve_permutation.py` 复核[排列构造](paper_static_cycle_family/curve_permutation.md)的[记录](paper_static_cycle_family/evidence/curve_permutation.txt)。遍历一至六位的比特次序，另测 36 个可逆仿射映射。小规模换基直接枚举子空间。三张三维网格取起点所在分量，检查两棵树的边负载和基本环投影。

运行 `tools/run paper_static_cycle_family/checks/curve_short_local.py` 复核[局部归约](paper_static_cycle_family/curve_short_local.md)的[记录](paper_static_cycle_family/evidence/curve_short_local.txt)。用实际需要的点对和闭走检查随机覆盖，用普通 BFS 基本环表检查系数与端口展开，没有实现低重用量的局部建表。

运行 `tools/run paper_maxflow_cycle_table/checks/curve_cut_product.py` 复核[切段反例](paper_maxflow_cycle_table/curve_cut_product.md)的[记录](paper_maxflow_cycle_table/evidence/curve_cut_product.txt)。核对八层三维格点嵌入、全部核心简单环及前三层树覆盖。

运行 `tools/run paper_maxflow_cycle_table/checks/curve_broken_cycles.py` 复核[切段压缩](paper_maxflow_cycle_table/curve_broken_cycles.md)的[小图记录](paper_maxflow_cycle_table/evidence/curve_broken_cycles.txt)。核对删边的精确抵消、端口平衡及费用。

运行 `tools/run paper_maxflow_cycle_table/checks/curve_cycle_flow.py` 复核[精确流候选](paper_maxflow_cycle_table/curve_cycle_flow.md)的[分项记录](paper_maxflow_cycle_table/evidence/curve_cycle_flow.txt)。分别测试整数拼接计数器和使用枚举环、浮点真梯度及回溯步长的目标判断。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_maxflow_cycle_table/checks/curve_cube_cycles.py` 复核[立方体分解](paper_maxflow_cycle_table/curve_cube_cycles.md)的[记录](paper_maxflow_cycle_table/evidence/curve_cube_cycles.txt)，检查端口平衡、逐位填充、谱界及根路回填。

运行 `tools/run paper_maxflow_cycle_table/checks/curve_all_cycles.py` 复核[固定见证](paper_maxflow_cycle_table/curve_all_cycles.md)的[记录](paper_maxflow_cycle_table/evidence/curve_all_cycles.txt)，用小图基本环族枚举检查全部简单环与梯度比值。

运行 `tools/run paper_maxflow_cycle_table/checks/curve_cycle_chain.py` 复核[单次抽链](paper_maxflow_cycle_table/curve_cycle_chain.md)的[网格记录](paper_maxflow_cycle_table/evidence/curve_cycle_chain.txt)。用整数环流和有理数比值验证逐层分解、边不交压缩与稀疏梯度更新。未实现渐近建表算法。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_maxflow_cycle_table/checks/curve_cycle_buckets.py` 复核[块内递归找路](paper_maxflow_cycle_table/curve_cycle_chain.md)的[分桶记录](paper_maxflow_cycle_table/evidence/curve_cycle_buckets.txt)。浮点计算逐步条件负载，检查递归展开后的端点。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_transport/checks/curve_sparse_cycle_query.py` 复核[稀疏需求的短环更新](paper_resistance_transport/curve_sparse_cycle_query.md)的[记录](paper_resistance_transport/evidence/curve_sparse_cycle_query.txt)。分别测试隐式闭走的单支下降、随机抽边和确定性选边。用枚举环与稠密真电流作参照，未实现外部动态图结构。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_inverse_frame/checks/curve_single_paths.py` 重放[单图全谱捷径](paper_inverse_frame/curve_single_paths.md)的[检查](paper_inverse_frame/evidence/curve_single_paths.txt)。包含两档手调门槛，一档触发多次涨价，另一档使总价越界。运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_transport/checks/curve_exact_support.py` 重放[精确稀疏送流](paper_resistance_transport/curve_exact_support.md)的[检查](paper_resistance_transport/evidence/curve_exact_support.txt)，包括短环舍入、稀疏测试及误差抽查。两项均使用稠密小图，未实现近线性预处理或多点查询。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_schur_trees.py` 复核[共用 Schur 补选浅树](research_polylog_maxflow/curve_schur_trees.md)的[记录](research_polylog_maxflow/evidence/curve_schur_trees.txt)。程序以精确稠密 Schur 补检查选边、点对电阻定价、全方向谱上界和割点拼接，未实现快速近似器和全部分组。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_price_paths.py` 复核[按测试势选捷径](research_polylog_maxflow/curve_price_paths.md)的[小图记录](research_polylog_maxflow/evidence/curve_price_paths.txt)。直接枚举小图点对和精确度量，检查每层代表、接线半径、最终跳数及测试势代价，未实现快速建表或极小极大分布。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_transport/checks/curve_fixed_transport.py` 复核[固定图线性送流](paper_resistance_transport/curve_fixed_transport.md)的[数值记录](paper_resistance_transport/evidence/curve_fixed_transport.txt)。用显式小图与人工分块核对跨块误差、两种收缩率、全方向能量、点对运输费和截断势差。未运行快速稀疏化和扩展分解。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_transport/checks/curve_transport_sample.py` 复核[按需求配平](paper_resistance_transport/curve_transport_sample.md)的[记录](paper_resistance_transport/evidence/curve_transport_sample.txt)。在小图上直接验证保边际换边的谱界、合并散度、组内费用及抽样二阶矩，未运行快速有向消元。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_basis/checks/curve_star_rows.py` 复核[入口加权消元](paper_resistance_basis/curve_star_rows.md)与[支撑和能量](paper_resistance_basis/curve_star_tail.md)的[小图记录](paper_resistance_basis/evidence/curve_star_rows.txt)。用满足两侧方差界的稠密扰动测试抽样链，核对分档和漏点下界。未运行完整快速预处理器。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_basis/checks/curve_sparse_pivots.py` 复核[逐列压缩](paper_resistance_basis/curve_sparse_pivots.md)和[终端流](paper_terminal_operator/curve_sparse_lift.md)的[小图记录](paper_resistance_basis/evidence/curve_sparse_pivots.txt)。核对外端点耦合、投影误差、整组流和剩余需求能量，未实现快速建表或完整选行。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_resistance_paths.py` 复核[有效电阻捷径图](research_polylog_maxflow/curve_resistance_paths.md)的[小图记录](research_polylog_maxflow/evidence/curve_resistance_paths.txt)。使用稠密矩阵、示例参数和真距离的子问题，未实现快速近似 Schur 补。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_basis/checks/curve_resistance_basis.py` 复核[有效电阻运输与正交基](paper_resistance_basis/curve_resistance_basis.md)的[小图记录](paper_resistance_basis/evidence/curve_resistance_basis.txt)。使用 NumPy 稠密求解核对增量恒等式、嵌套修补、全部点对及换基界。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_terminal_operator/checks/curve_common_rows.py` 复核[共同选行](paper_terminal_operator/curve_common_rows.md)与[终端 Schur 逆电路](paper_terminal_operator/curve_terminal_circuit.md)的[小图记录](paper_terminal_operator/evidence/curve_common_rows.txt)。使用 NumPy 的稠密矩阵核对局部损失、支撑并集、全空间谱误差和并联支路的选行限制，未实现快速预处理。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_resistance_basis/checks/curve_reverse_landmarks.py` 复核[反向访问分解](paper_resistance_basis/curve_reverse_landmarks.md)、[一般终端势](paper_terminal_operator/curve_harmonic_read.md)及[新增边](paper_terminal_operator/curve_harmonic_rewire.md)的[小图记录](paper_resistance_basis/evidence/curve_reverse_landmarks.txt)。使用 NumPy 的稠密消元、势表和已知误差内的扰动。未运行快速拟合程序，也未实测渐近复杂度。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_terminal_operator/checks/curve_terminal_particles.py` 复核[终端分流电路](paper_terminal_operator/curve_terminal_particles.md)和[事后接线](paper_terminal_operator/curve_particle_rewire.md)的[小图记录](paper_terminal_operator/evidence/curve_terminal_particles.txt)。使用 NumPy，检查条件二阶矩、整组终端的相对谱误差、混合前后的树例及小图约束迭代。各层用稠密 Schur 补和微扰。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_terminal_operator/checks/curve_cross_transfer.py` 复核[跨图转换](paper_terminal_operator/curve_cross_transfer.md)、[在线需求](research_polylog_maxflow/curve_cross_energy.md)和[终端重接](paper_terminal_operator/curve_terminal_rewire.md)的[小图记录](paper_terminal_operator/evidence/curve_cross_transfer.txt)。使用 NumPy，通过稠密逆和正交换基检查外推误差、环流泄漏、相消、输入抽样矩和跨面割。另在断连和跨面重接时，向三张表注入扰动并运行终端约束迭代。没有实现快速稀疏建表。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_demand_sample.py` 复核[点需求抽样](research_polylog_maxflow/curve_demand_sample.md)的[二阶矩记录](research_polylog_maxflow/evidence/curve_demand_sample.txt)。使用 NumPy，枚举小图抽样律，电势表以扰动能量代替，最后一步用稠密投影。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_oblique.py` 复核[森林分布](research_polylog_maxflow/curve_portal_balance.md)和[递归斜投影](research_polylog_maxflow/curve_oblique.md)的[分项记录](research_polylog_maxflow/evidence/curve_oblique.txt)。需要 NumPy。小图以连通分量代替扩张分解，用稠密矩阵检查散度和误差传递。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_terminal_operator/checks/curve_signed_mass.py` 检查[稀疏列归一化](paper_terminal_operator/curve_signed_mass.md)和[改边投影](research_polylog_maxflow/curve_signed_block.md)，见[记录](paper_terminal_operator/evidence/curve_signed_mass.txt)。需要 NumPy。用已知边际的测试耦合和直接求逆的投影做分项检查，未实现完整建表。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_terminal_operator/checks/curve_signed_fit.py` 复核[有向消元](research_polylog_maxflow/curve_feedback.md)和[带符号拟合](paper_terminal_operator/curve_signed_fit.md)的[小图结果](paper_terminal_operator/evidence/curve_signed_fit.txt)。使用 NumPy。程序直接计算稠密逆核和矩阵指数，测试局部圆周抽样，未实现全局二分图稀疏化。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_forest_cycle.py` 重放[森林环流能量](research_polylog_maxflow/curve_forest_cycle.md)的[小图检查](research_polylog_maxflow/evidence/curve_forest_cycle.txt)。需要 NumPy。坐标检查用缩短的折线，电流比较保留实际总电阻。另测组间为星和超立方体的两种情形。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_transport.py` 核对[跨版本传递](research_polylog_maxflow/curve_transport.md)与[历史记录](research_polylog_maxflow/evidence/curve_transport.txt)，运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_expander_cancel.py` 核对[稀疏点势](research_polylog_maxflow/curve_expander_cancel.md)与[梯度抵消记录](research_polylog_maxflow/evidence/curve_expander_cancel.txt)。均需 NumPy，分项测试不代表整套历史数据结构。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_read_grid.py` 重放[三维测量图](research_polylog_maxflow/curve_read_grid.md)与[树上能量抽样](research_polylog_maxflow/curve_tree_energy.md)的[分项检查](research_polylog_maxflow/evidence/curve_read_grid.txt)。需要 NumPy。坐标测试缩短竖线，电流测试保留其真实总电阻。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_greedy_read.py` 重放[贪心修正](research_polylog_maxflow/curve_greedy_read.md)的[区间、抽样和方向选择检查](research_polylog_maxflow/evidence/curve_greedy_read.txt)。需要 NumPy。自适应部分以有界扰动代替抽样，三层转移另验。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_product_inverse.py` 重放[乘积图有理展开与正交基](research_polylog_maxflow/curve_product_inverse.md)和[批量失效](research_polylog_maxflow/curve_product_failures.md)的[分项检查](research_polylog_maxflow/evidence/curve_product_inverse.txt)。需要 NumPy。第 7 节说明各项测试采用的独立输入和稠密参照。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_graph_recovery/checks/curve_hidden_graph.py` 重放[点对打包与终端图](paper_graph_recovery/evidence/curve_hidden_graph.txt)，运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_graph_recovery/checks/curve_hidden_blocks.py` 重放[完全二分图细分与抽样](paper_graph_recovery/evidence/curve_hidden_blocks.txt)。见[核验范围](paper_graph_recovery/curve_hidden_graph.md)。运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_graph_recovery/checks/curve_hidden_matvec.py` 重放[矩形因子移位](paper_graph_recovery/evidence/curve_hidden_matvec.txt)。以上三项需要 NumPy。

运行 `tools/run research_polylog_maxflow/checks/curve_soft_scale.py` 重放[容量参考两点图](research_polylog_maxflow/evidence/curve_soft_scale.txt)。使用标准库，核验范围见[原抽样规则的限制](research_polylog_maxflow/curve_soft_scale.md)。

运行 `tools/run research_polylog_maxflow/checks/curve_soft_turns.py` 重放[错开急转的标量检查](research_polylog_maxflow/evidence/curve_soft_turns.txt)。使用标准库，核验范围见[错开急转第 5 节](research_polylog_maxflow/curve_soft_turns.md)。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_soft_balance.py` 重放[混合残差与树修正](research_polylog_maxflow/evidence/curve_soft_balance.txt)。运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_soft_ports.py` 重放[分离例外条件](research_polylog_maxflow/evidence/curve_soft_ports.txt)。两者需要 NumPy，核验范围见[混合残差第 8 节](research_polylog_maxflow/curve_soft_balance.md)和[分离例外约束第 7 节](research_polylog_maxflow/curve_soft_ports.md)。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_frame_bands.py` 重放[跨档校正](research_polylog_maxflow/evidence/curve_frame_bands.txt)。需要 NumPy，核验范围见[跨档一次校正第 6 节](research_polylog_maxflow/curve_frame_bands.md)。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_frame_lifts.py` 重放[两批改权的网格检查](research_polylog_maxflow/evidence/curve_frame_lifts.txt)。需要 NumPy，核验范围见[局部环流和点势第 5 节](research_polylog_maxflow/curve_frame_lifts.md)。

运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_product_frame.py` 重放[乘积图环流和成对选列](research_polylog_maxflow/evidence/curve_product_frame.txt)。运行 `OPENBLAS_NUM_THREADS=1 tools/run research_polylog_maxflow/checks/curve_frame_mix.py` 重放[两坐标反例与动态组合](research_polylog_maxflow/evidence/curve_frame_mix.txt)。两项均需 NumPy。核验范围见[乘积图第 7 节](research_polylog_maxflow/curve_product_frame.md)及[动态组合第 6 节](research_polylog_maxflow/curve_frame_mix.md)。

运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_inverse_frame/checks/curve_harmonic_records.py` 重放[随机调和基](paper_inverse_frame/evidence/curve_harmonic_records.txt)。运行 `OPENBLAS_NUM_THREADS=1 tools/run paper_inverse_frame/checks/curve_resolvent_frame.py` 重放[稀疏逆因子](paper_inverse_frame/evidence/curve_resolvent_frame.txt)。前者核对排序矩、归一化、队列更新及三维网格最低频率方向。后者枚举保留历史，核对分桶、局部边界误差与梯度空间全谱。详见[核验范围](paper_inverse_frame/curve_resolvent_frame.md)。两项均需 NumPy。

运行 `OPENBLAS_NUM_THREADS=1 tools/run note_far_field_lower_bound/checks/curve_far_ports.py` 重放[测量边编码与动态抽样的检查](note_far_field_lower_bound/evidence/curve_far_ports.txt)。需要 NumPy。串联竖线先精确合并电阻，再用接地拉普拉斯解核对编码。另用 QR 对照三条公共边的消元，枚举小电路的路径分布。未实现快速数据结构和有限位抽样。

运行 `tools/run paper_tree_repair/checks/curve_tree_repair.py` 重放[单批修树的检查记录](paper_tree_repair/evidence/curve_tree_repair.txt)。在缺边立方网格上显式构建商图与树段，用整数逐项核对基本割负载上界、断点代价和最终伸展。程序使用分量对抽样和静态 M113。另运行 `tools/run paper_tree_repair/checks/curve_tree_sketch.py` 重放最后一行。分别核对原始边编号恢复和逐割投影。两项均未实现在线选弧和完整快速数据结构。

运行 `tools/run research_polylog_maxflow/checks/flow_march_run.py` 重放[入弧预算](research_polylog_maxflow/flow_march.md)的[数值与整数证书](research_polylog_maxflow/evidence/flow_march.txt)。检查线性费用、整数二次折点、反向误差、给定预算比例时的最大流验收和逐点乘权轨迹的维数下界。最后一项先用浮点数寻找右逆，再用整数验收，选到的子集可能因浮点环境而异。另运行 `tools/run research_polylog_maxflow/checks/flow_march_orders.py` 复查线性传播提议次序的实验。

[投影分组](note_single_conductance/curve_balance_fold.md)、[线性势](note_single_conductance/curve_balance_ray.md)和[路径稳定性](note_single_conductance/curve_balance_stability.md)的[复核记录](note_single_conductance/evidence/curve_balance_round4.txt)可按以下顺序重放。后三项需要 NumPy。第一项是有理数小图算法，后续使用浮点比较的部分没有做严格向外舍入。

```bash
tools/run note_single_conductance/checks/test_curve_balance_fold.py
OPENBLAS_NUM_THREADS=1 tools/run note_single_conductance/checks/test_curve_balance_group_error.py
OPENBLAS_NUM_THREADS=1 tools/run note_single_conductance/checks/test_curve_balance_ray.py
OPENBLAS_NUM_THREADS=1 tools/run note_single_conductance/checks/test_curve_balance_stability.py
```

运行 `tools/run research_polylog_maxflow/checks/test_curve_forest_pack.py` 检查[独立端点图的两条新边闭环](research_polylog_maxflow/curve_forest_pack.md)，含树枝复用限制、独立端点和网格拉回。

运行 `tools/run research_polylog_maxflow/checks/test_curve_prefix_pack.py` 检查[逐步公开端点](research_polylog_maxflow/curve_prefix_pack.md)的非等分计费、后缀独立性、长短路径权重、取整与边不交拆环，并在三张接线三维网格上检查拉回后的守恒。

运行 `tools/run research_polylog_maxflow/checks/test_curve_correlated.py` 检查[联合配对](research_polylog_maxflow/curve_correlated.md)的后缀分布、同步选择、盲配对对照与原边验收。较大的实验用 `tools/run research_polylog_maxflow/checks/curve_correlated_stress.py` 生成[压力记录](research_polylog_maxflow/evidence/curve_correlated_stress.txt)，会存约七百多万个两段对象。

运行 `tools/run research_polylog_maxflow/checks/test_curve_lookahead.py` 检查[提前读取窗口](research_polylog_maxflow/curve_lookahead.md)的计费、条件概率和共享记录。

运行 `tools/run research_polylog_maxflow/checks/test_curve_layered.py` 核对[分层闭环](research_polylog_maxflow/curve_layered.md)的连续共享段计数、二阶矩、唯一半程、原边拆环以及网格拉回。另可用 `tools/run research_polylog_maxflow/checks/curve_layered_stress.py` 重放[十万标签试验](research_polylog_maxflow/evidence/curve_layered_stress.txt)。

运行 `tools/run research_polylog_maxflow/checks/test_curve_dialogue.py` 检查[批量交互](research_polylog_maxflow/curve_layered_dialogue.md)的等值嵌入、矩形恒等式和按输入分组的权重。矩阵实验用 Frobenius 范数上界做有限检查，未机证谱估计。

运行 `tools/run research_polylog_maxflow/checks/test_curve_sieve.py` 检查[全图共享路径表](research_polylog_maxflow/curve_sieve.md)的整数表宽、共享段权重、候选清单和网格拉回。最大一组含 2,097,152 条边，需要存储各层的显式路径记录。

运行 `tools/run research_polylog_maxflow/checks/test_curve_requests.py` 核对[指定点对路由](research_polylog_maxflow/curve_requests.md)的非等宽层、候选筛选、冲突撤回和网格净注入。包含满置换、预选原边闭环、稀疏需求和两组失败退出，有限规模用单独给定的参数。

运行 `tools/run research_polylog_maxflow/checks/test_curve_replay.py` 检查[隐藏终点的消息界](research_polylog_maxflow/curve_replay.md)中只凭入选槽的终点重放扫描，并枚举自适应选表时可覆盖的终点向量。

运行 `tools/run research_polylog_maxflow/checks/test_curve_block_stream.py` 检查[分组找环](research_polylog_maxflow/curve_block_stream.md)的开放区间和闭迹计数、分岔增量、贪心平方和、与完整表的逐编号对照、超限退出和网格拉回。

运行 `tools/run research_polylog_maxflow/checks/test_curve_chrono.py` 检查[前缀森林](research_polylog_maxflow/curve_chrono.md)的时间戳分裂、前缀快照和逐环收费。测试另构造两种强制十层分裂，并保留第一端排序和冗余边。

运行 `tools/run research_polylog_maxflow/checks/test_curve_predict.py` 检查[自适应选择起点](research_polylog_maxflow/curve_predict.md)的逐时刻预测与持续保留条件。包括所有可能下一终点的广搜比较、两次主动接续、恢复旧边的越界例子及网格验收。

运行 `tools/run research_polylog_maxflow/checks/test_curve_router.py` 检查[在线选路](research_polylog_maxflow/curve_router.md)的中转条件和、延迟记账、建表失败、网格净注入、删除原边和新弦闭环。网格最大一组存有 794624 条抽象边及其游走。

运行 `tools/run research_polylog_maxflow/checks/test_curve_overlay.py` 核对[平均出度为二的随机层](research_polylog_maxflow/curve_overlay.md)的游走建表、实际原边共用、删圈前后的在线路由、独立端点图原边覆盖和超限退出。

运行 `tools/run research_polylog_maxflow/checks/test_curve_palette.py` 检查[公共着色与顶点集合](research_polylog_maxflow/curve_palette.md)的二元方程修正、子表解码、末层命中、唯一匹配剥除、网格拉回和独立端点图完整清单对照。

运行 `tools/run research_polylog_maxflow/checks/test_curve_signal.py` 检查[带噪提示和原图探针](research_polylog_maxflow/curve_signal.md)的短窗口、完整闭迹对照、网格拉回和独立或共享探针。运行 `tools/run research_polylog_maxflow/checks/test_curve_probes.py` 检查[单边改动](research_polylog_maxflow/curve_probes.md)的原像数、路径矩、独占终点、联合交换及格点概率小例。

运行 `tools/run research_polylog_maxflow/checks/test_curve_hessian.py` 核对[标量恢复](research_polylog_maxflow/curve_hessian.md)的路径清单、网格拉回、全部混合导数向量积、次数选择、重复变量和二进有理常数。两层两点穷举 256 张图，行列式均方为 $81/64$。

运行 `tools/run research_polylog_maxflow/checks/test_curve_endpoint_rank.py` 核对[端点秩下界](research_polylog_maxflow/curve_endpoint_rank.md)的两组条件矩、路径系数、行列式修剪、列缩放和保留列的二次型。测试用精确整数或分数，只检验有限实例。

运行 `tools/run research_polylog_maxflow/checks/test_curve_interval.py` 核对[区间高阶矩](research_polylog_maxflow/curve_interval_norm.md)的图形重建、逐行积分、[匹配后的区间系数](research_polylog_maxflow/curve_interval_rank.md)、[稀疏标记](research_polylog_maxflow/curve_marks.md)的定向误报、延长筛选、网格拉回和独立端点验收。标记生成用到已知闭迹，解码时不传入该清单。

运行 `tools/run research_polylog_maxflow/checks/test_curve_stagger.py` 检查[无提示交替标记](research_polylog_maxflow/curve_stagger.md)的完整编号清单、补层、共享掩码、预算取整、端口网格拉回和独立端点结果。运行 `tools/run research_polylog_maxflow/checks/test_curve_feature.py` 用精确分数检查[有符号局部特征](research_polylog_maxflow/curve_feature.md)的投影、阈值积分、近似残差及不相接项的计费。

运行 `tools/run research_polylog_maxflow/checks/test_curve_switch.py` 检查[联合建表](research_polylog_maxflow/curve_switch.md)的所有开关设置、两半配对、网格拉回、实际使用编号及[稀疏开关](research_polylog_maxflow/curve_switch_tree.md)的树切分、联合重位置、抽稀二阶矩和逆向集合大小。

运行 `tools/run research_polylog_maxflow/checks/test_curve_corridor.py` 检查[有向路径打包](research_polylog_maxflow/curve_corridor.md)的整数参数、共享位置计数、候选枚举、跨批替换、原边还原和网格拉回。小例用手选参数，包含因弦数不足而返回空的网格。

运行 `tools/run research_polylog_maxflow/checks/test_curve_chord_switch.py` 检查[随机弦接续](research_polylog_maxflow/curve_chord_switch.md)的二元零空间公式、正增量事件、即时重放、分段询问、随机盒子、分组枚举及原图简单环逐边还原。

运行 `tools/run research_polylog_maxflow/checks/test_curve_ring_batch.py` 核对[批量缩短旧环](research_polylog_maxflow/curve_ring_batch.md)的生成树压缩、跨环计数、间隙还原、零长间隙和路径构造补边。有限图用手选参数，不把一次缩短当作可重复的覆盖保证。

运行 `tools/run research_polylog_maxflow/checks/test_curve_circle_walk.py` 复核[圆周上的分批游走](research_polylog_maxflow/curve_circle_walk.md)的缺口计费、候选多重集、清理和预算、栈上取长环、旧环缩短和独立端点图逐边还原。小例采用手选参数，另验渐近参数的整数等式。

运行 `tools/run research_polylog_maxflow/checks/test_curve_fold.py` 核对[共享游走表](research_polylog_maxflow/curve_fold.md)的置换矩与配对交换、正则性、固定点、逐槽引用重数、变留点比例的均分、完整游走分段计费、带符号和绝对用量、自适应置换及圆周上的点不交环。程序按有方向的匹配端口统计，抽样后再展开盒内区间。

运行 `tools/run research_polylog_maxflow/checks/test_curve_seam.py` 核对[跨记录提取短环](research_polylog_maxflow/curve_seam.md)的原路抵消、窗口支撑、森林分隔与两段重接、有限条件概率，以及从独立端点输入到真实原边的还原。

运行 `tools/run research_polylog_maxflow/checks/test_curve_suffix.py` 检查[端点未公开部分](research_polylog_maxflow/curve_suffix.md)的加权森林分隔、第二端相遇概率、组内替换、整组抽稀、偏移消息、两次配对和指定点对连树。手选参数包括一次求路失败，成功结果在原边编号上验收。

运行 `tools/run research_polylog_maxflow/checks/test_curve_monochrome.py` 复核[同色连树](research_polylog_maxflow/curve_monochrome.md)的整数配额、末层相遇、四端计费、真实路径、各虚拟位置的负载和独立端点图上的原边还原。小样本包含一次零步游走导致的配额失败。

运行 `tools/run research_polylog_maxflow/checks/test_curve_reuse.py` 检查[同色路径共用中间图](research_polylog_maxflow/curve_reuse.md)的重叠计数、按组与逐路搜索、私有坐标独立性、超限和两遍重放。手工输入分别验收全色供货和部分供货下的原边简单环。

运行 `tools/run research_polylog_maxflow/checks/test_curve_midpoint_bits.py` 检查[末层的隐藏位](research_polylog_maxflow/curve_midpoint_bits.md)的右半程重叠、末编号互异、清单编码和按隐藏字查询的索引。运行 `tools/run research_polylog_maxflow/checks/test_curve_color_routes.py` 比较[平衡请求](research_polylog_maxflow/curve_color_routes.md)的两种路径表，检查在线改路、长序列中的批次替换、截断失败以及原始有向边上的简单环。

运行 `tools/run research_polylog_maxflow/checks/test_curve_frontier.py` 检查[半程负载](research_polylog_maxflow/curve_frontier.md)的一层高阶矩、双向逐层计数及无截断列表。运行 `tools/run research_polylog_maxflow/checks/test_curve_separated.py` 核对[两侧计算](research_polylog_maxflow/curve_separated.md)的八次单位根、四阶换接、方差、隐藏字直和及按实际键动态合并。

运行 `tools/run research_polylog_maxflow/checks/test_curve_edge_load.py` 检查[内部边负载](research_polylog_maxflow/curve_edge_load.md)的逐层记录数、拼接新位、单编号增量替换与极大打包。每次改动后全量重建对照。

运行 `tools/run research_polylog_maxflow/checks/test_curve_one_bit.py` 检查[中间编号预测](research_polylog_maxflow/curve_one_bit.md)的有限密度和重抽期望、圆周重叠、分桶查询、可见路径恢复与真实简单环。慢速预测器按首编号单独传播计数，解码器看不到完整候选表。

运行 `tools/run research_polylog_maxflow/checks/test_curve_open_spectrum.py` 核对[开放区间近似](research_polylog_maxflow/curve_open_spectrum.md)的 Gram 递推和两端计数，以及[分批预测](research_polylog_maxflow/curve_bit_batches.md)的私有列、交互似然、逐编号得分和等值重标。

运行 `tools/run research_polylog_maxflow/checks/test_curve_many_switches.py` 检查[多层开关联合建表](research_polylog_maxflow/curve_many_switches.md)的分段舍入、圆周重叠、各版本候选清单和拆环。另强制切换到布尔矩阵保底算法，核对极大打包。

运行 `tools/run research_polylog_maxflow/checks/test_curve_row_weight.py` 核对[终点重复检测](research_polylog_maxflow/curve_row_weight.md)的二元行重、普通重复检测、末层二次型和六位随机指纹。重抽后只按原图编号验收边不交简单环。

运行 `tools/run research_polylog_maxflow/checks/test_curve_slot_probes.py` 检查[末层双向探测](research_polylog_maxflow/curve_slot_probes.md)的状态接续、配偶交换、差图奇偶性和联合仿射读数。另把重建结果接入终点重复检测解码器，逐原始边验收。

运行 `tools/run research_polylog_maxflow/checks/test_curve_pair_index.py` 核对[共享前缀的配对索引](research_polylog_maxflow/curve_pair_index.md)的两侧切点、逆向查祖先、全量枚举、多版本查询、行重和同序贪心。另按整数检查带误报重叠键表的计数不等式。
