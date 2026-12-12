# 复核现行库

[研究入口](README.md) · [现行索引](index.md) · [声明与公理](evidence/axioms.tsv)

在本目录运行。依赖 Python 3 标准库、Lean 4.15.0 和带 Mathlib v4.15.0 的 Lake 项目。命令中的环境和项目路径对应当前工作区，可替换为其他同版本项目。

~~~bash
set -eu
source ../../lean_accel/env.sh
RUN=$(mktemp -d)
python3 -B checks/lean.py ../../lean_accel/bench > "$RUN/axioms.tsv"
diff -u evidence/axioms.tsv "$RUN/axioms.tsv"
python3 -B checks/validate.py
~~~

[Lean 检查器](checks/lean.py) 只读取 proofs 下的独立源文件，在每个文件末尾追加公开声明的公理查询，检查编译结果、警告、占位符和公理依赖。本版从历史材料中选取 73 条主定理，另有 5 条修订定理、M49 至 M108 的 219 条定理及 16 条公开辅助引理，共 313 条公开声明。一条私有引理随文件编译。允许的公理为 propext、Classical.choice、Quot.sound。

[一致性检查](checks/validate.py) 核对现行模块清单、索引行号、文档链接和公理记录。它不能取代 Lean 重放。修改经过审阅的声明后，可用以下命令生成索引。

~~~bash
python3 -B checks/index.py
~~~

纸笔推导的范围由[子定理](lemmas.md)和[受限反例](barriers.md)说明。实验退出码、历史标题和旧定理名均不作为证明依据。现行证明、索引与检查工具可在没有历史目录的副本中独立使用。

## 整数失衡与路径段

~~~bash
python3 -B checks/test_deficit.py
python3 -B checks/test_segments.py
~~~

[失衡测试](checks/test_deficit.py) 用慢速增广构造带噪声的候选，核对 890 个最大流与枚举割、160 个多点供需实例、1,600 次舍入。[路径段测试](checks/test_segments.py) 检查交叉撤流、64 条长路的 16 个阶段、350 个已知见证和 30 次带最终割验证的完整运行。两套测试均使用确定的随机种子。显式路径参考代码未实现动态树阻断和日志重放，测试仅用于检查数值及图上行为。

## 两种弧长与动态树

~~~bash
python3 -B checks/test_reference.py
~~~

[M51 与 M52 测试](checks/test_reference.py) 对照并联路、交叉长路、单位捷径、等容量共享入口和增加上游分支后的实例。另检查 5,000 个随机阻断问题、长公共前缀、600 个带比较流的实例和 120 个 M49 完整求解与枚举割。运行时开启断言。M51 使用[动态树阻断](checks/blocking.py)，M52 在[同一求解器](checks/reference.py)上实现线段二分。多候选方案后续在 M54 中实现。随机测试和阶段日志均不能验证一般渐近界。

## 多层与预算复用

~~~bash
python3 -B checks/test_layers.py
~~~

[复核脚本](checks/test_layers.py) 直接按点集重算每条分离行，检查 180 次椭球中心切的样本包含关系、12 组少数大误差、100 组双向净额恒等式。另以 120 个小图枚举最小割，覆盖平行弧、自环、不连通图及多种预算，并测试长路、交叉与错误预算触发增大猜测的行为。小图上若行数上界达到点数，求解器会完整运行 M51。多维拟合部分另有触发实际分离与切割的用例。测试无法替代最坏情形分析。

## 无模板投影

~~~bash
python3 -B checks/test_project.py
~~~

[投影测试](checks/test_project.py) 检查输入预算、投影方式、保留流量与否、是否全弧更新的组合。平行连接路对照包含 9 轮和 2 轮的回归检查。固定种子另跑 5,000 个随机图，带见证时逐轮检查误差下降，所有 flow 与 cut 分别核对流值、守恒、容量或割值。open 为未决。轮数记录不能用作复杂度证明。

## 串联与并行守恒

~~~bash
python3 -B checks/test_serial.py
~~~

[回归脚本](checks/test_serial.py) 检查延迟二环和串联图，另测 2,000 个随机图的极大环流、一般盒点能量不等式和投影输出。内点修正打开时累计势可越过源汇区间，有专门的割阈值检查。

## 固定割与误差合并

~~~bash
python3 -B checks/test_averaging.py
python3 -B checks/test_cut_sweep.py
~~~

[合并测试](checks/test_averaging.py) 检查 1,000 组历史和 5 个硬截断实例。[固定割测试](checks/test_cut_sweep.py) 包含三点失败回放、延迟读取对照、350 个固定割问题、100 组树形历史、千点链和串联实例。质量 1 仅适用于有相应证明的族，通用生成树试探失败可以返回 open。

## 倒数响应、固定阶段和单锚弧

~~~bash
python3 -B checks/test_balance.py
python3 -B checks/test_contract.py
python3 -B checks/test_transport.py
~~~

[倒数测试](checks/test_balance.py) 包括定时器、两种修复、100 个精确图的枚举割和强制回退。指定种子的 100 个小图共调用内层 588 次，502 次返回弱候选，86 次给出割，未触发回退。另一个专门的用例强制回退。[截断增长测试](checks/test_contract.py) 与[单锚弧测试](checks/test_transport.py) 分别覆盖三组完整轨迹和 30 个短轨迹。后者还小规模接入 M49。回放仅用于验证程序和局部不变量，精确输出、回退和条件复杂度分开评价。

一并重跑所有 Python 测试可执行以下命令。

~~~bash
set -eu
for casefile in checks/test_*.py; do python3 -B "$casefile"; done
python3 -B checks/validate.py
~~~

M71 的指定精度检查在同一个 [test_transport.py](checks/test_transport.py) 的 high_precision 中，使用 $P=64L$。各脚本的本轮输出保存在[回放记录](evidence/tests.txt)，不作为定理证明。含选树对照的 47 个脚本均用系统 Python 3.8 加 -BS 完整重放。

运行 python3 -B checks/test_tail.py 可用分组算术检查[反例 J](barriers.md)，无需实际分配数千万条重复弧。

## M72 与静态接口

~~~bash
python3 -B checks/test_badcut.py
python3 -B checks/test_family.py
~~~

[排序和历史](checks/test_badcut.py) 逐阈值核对面积和最小加权割，并回放三点轨迹。[静态测试](checks/test_family.py) 将树形动态规划与内部标签全枚举比较，另查分量和非嵌套输入。使用系统 Python 3。这两个脚本不调用论文的随机化构造。

## M73 的参数

运行 python3 -B checks/test_masked.py 可检查[指数尺度](checks/test_masked.py)、预算递推和标量屏障。脚本不展开巨大图，不能替代[真实轨迹的推导](masked.md)。

## M74–75 的局部修复

运行 python3 -B checks/test_local.py 检查[局部图](checks/kernel.py)和[倒数更新](checks/local.py)。240 次小图逐割核对，120 次给定初势的局部运行检查计时器、割提升、斜率与缓存，另有三点完整回放和超出类大小限制时停止的用例。给定初势不用于断言 M66 从零开始的势上界。

## M76–77 的收缩和区间时钟

运行 python3 -B checks/test_hot.py 可重放[商图测试](checks/test_hot.py)。对照 240 组小图、70 个指定初势，包含实际联合更新、完整三点运行和一万条平行边的聚合。

## M78 的商图复用

运行 python3 -B checks/test_reuse_hot.py 核对[二级时钟](checks/test_reuse_hot.py)与直接扫描的到期集合，另含商图替换和整体回放。M77 的回放也用非空段对枚举器重新检查。

## M79 的筛选

运行 python3 -B checks/test_closure.py，逐边重算[省略行的影响](checks/test_closure.py)，并核对实际更新、商图重建和直接停止。

## M80 的分量

运行 python3 -B checks/test_groups.py，检查[分量证书](checks/test_groups.py)的反复合并拆分、影响计费和完整内层。

## M81–M82 的成对中路

运行 python3 -B checks/test_crossing.py 可核对[参数界和缩小规模的整数回放](checks/test_crossing.py)。保留平行弧的重数，用每种弧一次计算求出总宽度与平方和。脚本按指定次序直接重读，不包含完整延迟通知和外层。实际大参数是纸笔分析。

## M83 的森林证书

运行 python3 -B checks/test_treecheck.py，核对[树路径增量](checks/test_treecheck.py)与 7,200 次完整重算，并检查 70 条指定初势的阶段轨迹。通过次数属于样本统计。

## M84–85 的隐式割

运行 python3 -B checks/test_circuit.py。对[动态表](checks/circuit.py)做 2,400 次逐步全割枚举、50 次从零开始的完整求解、一次弱候选检查和一个 4,097 条跨割弧的单步样本。枚举轨迹另用了人工步幅测试下传顺序，不用于估计 M66 的步数。

## M86–87 的局部换表

运行 python3 -B checks/test_proxy.py，核对[前缀和辅助图](checks/test_proxy.py)。包含 10,000 次单值变化与排序全算、768 次与全割枚举比较、30 条指定初势的实际阶段及一个从零出发的完整几何合并样本。

## M88 的稠密支撑

运行 python3 -B checks/test_dense.py，检查[参数余量与对称类回放](checks/test_dense.py)。只回放缩小整数参数下的首阶段，第二阶段下界由停止条件推出。

## M89–90 的标签

运行 python3 -B checks/test_absorb.py 以及 python3 -B checks/test_promote.py，分别核对[最小整数标签](checks/test_absorb.py)和[动态标记](checks/test_promote.py)。前者含整数解枚举、稠密层次与指定初势，后者含 3,000 次变化、商图和原图割枚举、84 条指定初势轨迹与一个完整内层。测试中的商图试探质量不充当理论保证。

## M91 的终端分批

运行 python3 -B checks/test_batches.py，检查[合并与历史标签](checks/test_batches.py)。人工加入 64 批只检验结构与势差移交。另有 13 个点的实际二批轨迹和 110 条指定初势轨迹，过期证书单独计数。

## M92 的补充复核

运行 python3 -B checks/test_reserve.py，对照[诱导森林](checks/test_reserve.py)与 240 次全子集搜索，使用 M91 的 110 条同种子轨迹检查过期分类。只将对照脚本中显式给定的相同步幅精度用于两版比较。

## M93–95 的方向冲突

运行 python3 -B checks/test_redistribute.py、python3 -B checks/test_conflicts.py、python3 -B checks/test_signed.py。依次检查七点过期样本、整图流与全割枚举、分量更新与整图流。人工行状态和指定初势阶段均不用于推断零势轨迹的最坏代价。

## M96 的时间戳

运行 python3 -BS checks/test_stamped.py。对照[放宽与紧约束](checks/test_stamped.py)的整图可行性，分别计人工序列和指定初势阶段的复用。

## M97 的有序分裂

运行 python3 -BS checks/test_ordered.py，核对[四层分块与端点改名](checks/test_ordered.py)。底层只合并平行边，未实现文献中的随机数据结构。

## M98–107 单链候选的子测试

- [M98](checks/test_relay.py) 检查删线补偿与每个起点的区间误差。
- [M99](checks/test_butterfly.py) 和[整数剪枝](checks/test_unit_prune.py) 分别检查槽网络与高度不变量。
- [M100](checks/test_escalation.py) 枚举小规模自适应博弈及升级硬币。
- [M101](checks/test_tight_tree.py) 用慢速最短增广和原图全割枚举核对恢复。 [M102](checks/test_shift_dual.py) 以全割枚举核对对偶迭代。
- [M103](checks/test_rooted.py) 重算真实根和保留边侧。[M104](checks/test_single_chain.py) 回放三层森林和精确商图的 1,680 次查询，未同时运行 M97–100 的全部结构。

- [两层时钟](checks/test_chain_relay.py) 检查 720 次随机势步，含 11,140 次删线，权重档固定。按真实原弧量核对区间上界。
- [M106](checks/test_diffusion.py) 在 49 个小图上使用显式矩阵和放宽的扫描参数，直接核验方差和原图割条件，另测一次带外部端口的修剪。没有跑理论轮数。
- [M107](checks/test_bfs_tree.py) 对 25 个树族做 294 轮整数乘权，按基本割与树路分别计算伸展。另用长路径检查分档幸存数。小图用的是专门的测试参数。

- [单层求解器](checks/test_chain_solver.py) 保留一次无证书返回，用独立增广求得的最优值诊断差距。两种取树方法的结果分开记录。耗时可达数分钟。
- [反例 N](checks/test_tree_shortcuts.py) 枚举三角形的六种顺序。在路径加匹配图中删除贡献最大的 $r$ 项，比较剩余总变差和原图总变差。

均用 python3 -BS 加对应脚本路径运行。

## M108 的有限自适应博弈

开头的 Lean 重放包含 [M108](proofs/M108_Game.lean) 的 7 条定理。可从 `escape` 回溯到 `adaptive` 和 `cascade_bound`，分别核对初始预算、整段运行和单次升级。模型与图算法的对应关系见[有限博弈证明](game.md)。
