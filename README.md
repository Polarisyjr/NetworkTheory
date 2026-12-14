# NetworkTheory · 整理后的分支 `clean`

精确网络流（主要是整数容量有向最大流）的研究仓库。本分支把原来平铺的 route1 仓库和 `TCS_Network/` 下的其他目录按"能写成什么"重新分了目录。它在 2026-12-13 从 `research/low-slack` 分出，目前合并到该分支的提交 `7a23742`，另含从该分支工作目录取的三份未提交文件快照（2026-12-13 的 `d6bca58`、2026-12-14 的 `a1f2788` 和 `e88fbb2`，合计 286 个新文件，都是作者在写的稿子）。笔记和代码的内容没有改动，只改了位置、相对链接和复核工具的路径。

**哪些结果值得写成论文、先做哪个，见[潜力评估](POTENTIAL.md)。**

## 目录

目录名的前缀表示这一组材料是什么，后半段是主题：

- `paper_`　上限是一篇完整论文的候选。
- `note_`　上限是一篇短文的候选。
- `research_`　目标仍开放的研究笔记。
- `archive_`　历史材料，后面的模块还会引用。

前缀说的是上限，不是现状：每个候选离成文还差什么，写在它自己的说明和[潜力评估](POTENTIAL.md)里。

| 目录 | 内容 | 核对到哪一步 | 评估编号 |
|---|---|---|:---:|
| [paper_maxflow_single_chain](paper_maxflow_single_chain/README.md) | 单链对偶割最大流，M97–M282，$m\exp(O(\sqrt{\log m\log\log m}))$ | 逐行核对一轮，没有发现错误；未经专家审阅 | 1 |
| [paper_maxflow_cycle_table](paper_maxflow_cycle_table/README.md) | 静态环表加切段递归：自适应全动态比值环，由此得到指数 $3/4$ 的最大流；数据结构比已发表的简单 | 两篇读过全文，一条引理重推过 | 16 |
| [paper_static_cycle_family](paper_static_cycle_family/README.md) | 静态多对数环族与线性环流投影：每条边出现多对数次、所有环流多对数倍分解的确定性环表 | 一篇读过大部分，其余只读定理或摘要；待文献对照 | 17 |
| [paper_inverse_frame](paper_inverse_frame/README.md) | 拉普拉斯逆的逐行稀疏因子；由它得到的电阻捷径图 | 因子读过主线，捷径图只读了定理 | 5 |
| [paper_resistance_basis](paper_resistance_basis/README.md) | 反向访问分解：能量与电阻运输费的公共正交坐标、稀疏消元列 | 主稿读过全文，其余只看摘要 | 13 |
| [paper_graph_recovery](paper_graph_recovery/README.md) | 从逆因子或黑盒乘法恢复显式图、任选终端的粗终端图 | 读过主线 | 12 |
| [paper_terminal_operator](paper_terminal_operator/README.md) | 事后任选终端的 $1\pm\epsilon$ Schur 逆算子、终端间重接后的查询 | 主稿读过全文；依赖前三个目录 | 14 |
| [paper_resistance_transport](paper_resistance_transport/README.md) | 固定稀疏图上同时控制能量和运输费的送流、稀疏精确流、大电流查询 | 只读了定理陈述 | 15 |
| [paper_predicted_maxflow](paper_predicted_maxflow/README.md) | 带预测的精确最大流，M49–M55（原称 ICML B） | 核心定理 M51 逐行核对；缺实验 | 3 |
| [paper_box_sdd_qp](paper_box_sdd_qp/README.md) | 盒约束、可缩放对角占优二次规划的近线性算术算法（原称 ICML A） | 筛选和限制两节逐行核对，递归读过主线 | 4 |
| [paper_order_scan](paper_order_scan/README.md) | 按点序一次扫描的对偶步（Block-OrderShare）及基准程序 | 理论读过主线；实验效果未定 | 11 |
| [paper_tree_repair](paper_tree_repair/README.md) | 改写一批边后只换少量树边 | 读过主线 | 6 |
| [note_single_conductance](note_single_conductance/README.md) | 单套电导的电流路由有对数竞争比；固定权重的短中心路径 | 两个主定理逐行核对；待彻底查重 | 2、8 |
| [note_cycle_reduction](note_cycle_reduction/README.md) | 一般图短环分解与随机图短环打包的互推 | 读过主线 | 7 |
| [note_random_flow_path](note_random_flow_path/README.md) | 随机分段二次流路径：折点计数、影响界、条件下界 | 主定理和归约逐行核对 | 9 |
| [note_far_field_lower_bound](note_far_field_lower_bound/README.md) | 分层低秩表示在电阻网络上的下界 | 两篇读过主线，三篇没读 | 10 |
| [research_polylog_maxflow](research_polylog_maxflow/README.md) | 面向 $O(m\,\mathrm{polylog}\,n)$ 精确最大流的研究笔记（"圣杯"目录）：条件结果、受限模型里的上下界 | 目标开放 | — |
| [research_dynamic_shortcuts](research_dynamic_shortcuts/README.md) | 全动态的捷径、森林覆盖与环表（13 篇）：第 16 条之外的另一条路，结论大多只计改写量 | 只看过摘要；未排名 | — |
| [archive_route1](archive_route1/README.md) | route1 其余材料：M01–M48、M56–M96、子定理表、反例表、弃用材料 | 历史存档 | — |
| [misc](misc/README.md) | 早期报告、classical_revival、clean_sota、m34 实验、另一份论文清单 | **未核对，不保证正确**，已知问题列在该目录的说明里 | — |
| [tools](tools/run) | Lean 重放、链接与索引校验、测试回放、文件移动与同步 | 随布局更新 | — |

根目录另有四份文档：[潜力评估](POTENTIAL.md)、[研究路线图](ROADMAP.md)（上游的 README，按时间给出各条线的综述）、[复核说明](reproduce.md)、[Lean 证明索引](index.md)。

### 每个专题目录里的结构

所有 `paper_`、`note_`、`research_`、`archive_` 目录用同一套结构，没有的部分就不建：

| 路径 | 内容 |
|---|---|
| `README.md` | 命题、文件清单、核对到哪一步、先行工作、怎么复核 |
| `*.md` | 笔记，一篇一个结论，文件名全库唯一 |
| `checks/` | 检查脚本。`test_*.py` 的输出记录在 `tools/tests.txt` 并参与全库回放 |
| `evidence/` | 其余脚本的输出记录 |
| `proofs/` | Lean 证明 |
| `audits/` | 其他代理的审计和独立核对报告，每份一个子目录。其中的结论没有被采信 |
| `bench/` | 基准程序（只有 `paper_order_scan` 有） |

## 怎么运行

每个专题目录下的 `checks/`、`proofs/`、`evidence/` 只放属于该专题的文件。少数脚本会导入另一个目录的模块，所以用下面两种方式之一运行。

~~~bash
# 方式一：在仓库根目录直接跑
tools/run paper_predicted_maxflow/checks/test_reference.py

# 方式二：先设置导入路径，之后可在专题目录里照笔记中的命令运行
source tools/env.sh
cd research_polylog_maxflow && python3 -BS checks/test_random_curve.py
~~~

全库检查在根目录运行。

~~~bash
python3 -B tools/validate.py            # 链接、索引、公理记录、证书
python3 -B tools/recheck.py --jobs 8    # 重跑全部记录在案的测试并逐行比对 tools/tests.txt
python3 -B tools/lean.py <带 Mathlib 的 Lake 项目>   # 重放 262 个 Lean 文件
~~~

## 与研究分支同步

`research/low-slack` 仍在用平铺布局更新。把它的新提交并进来之后，在根目录运行下面的命令：新文件会移进指定目录（默认 `research_polylog_maxflow`），失效的相对链接和根文档里的命令会改到新位置。与某个目录里已有文件同名的新文件会就地替换旧文件，所以上游正式提交快照里的稿子后，照常合并即可。原路线图 README 的改动需要手工并入 `ROADMAP.md`。在目录之间挪文件用 `python3 -B tools/move.py <目标目录> <文件...>`，它会同时改好所有指向这些文件的链接。

~~~bash
git -c merge.directoryRenames=false merge research/low-slack
python3 -B tools/relink.py research_polylog_maxflow
python3 -B tools/validate.py
~~~

## 怎么读这些材料的可信度

- **Lean 证明**覆盖的是各模块里的局部引理（标量不等式、计数、有限博弈等）。图构造、数据结构和运行时间都是纸笔论证。定理条数和测试次数不说明主定理成立。
- **测试**都在很小的图上，只检查正确性和局部恒等式，不检查渐近时间。
- **"已人工复核"**指逐步重推过所列章节，范围写在各目录的说明里，没有列出的部分只是读过或没有看。
- `misc/` 和各目录下的 `audits/` 是其他代理写的报告，其中的结论（尤其是"首次""打破纪录""可投某会议"）没有被采信，引用前需要自己核对。

## 没有收进来的东西

`*.bundle`、缓存和编译产物、`verified_maxflow/lean/core`（与 `paper_maxflow_single_chain/proofs` 重复的快照）、`route1_m97_audit` 里的旧版仓库副本（只保留审计报告）、`clean_sota/routeA_claude/results`（约 20 MB 实验日志）、`route1/` 下的截图。它们仍在原来的 `TCS_Network/` 目录。
