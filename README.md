# NetworkTheory · 整理后的分支 `clean`

精确网络流（主要是整数容量有向最大流）的研究仓库。本分支把原来平铺的 route1 仓库和 `TCS_Network/` 下的其他目录按用途分成七个目录。它在 2026-12-13 从 `research/low-slack` 分出，目前合并到该分支的提交 `7a23742`，另含当天从该分支工作目录取的一份未提交文件快照（提交 `d6bca58`，139 个新文件、6 个改动，都是作者在写的稿子）。笔记和代码的内容没有改动，只改了位置、相对链接和复核工具的路径。

**哪些结果值得写成论文、先做哪个，见[潜力评估](POTENTIAL.md)。**

## 目录

| 目录 | 内容 | 状态 |
|---|---|---|
| [icml_A_box_sdd_qp](icml_A_box_sdd_qp/README.md) | 盒约束、可缩放对角占优二次规划的近线性算术算法 | 论文候选。筛选一节和限制一节已人工复核，其余为纸笔草稿 |
| [icml_B_predicted_maxflow](icml_B_predicted_maxflow/README.md) | 带预测的精确最大流，M49–M55 | 论文候选。M51 核心定理已人工复核，缺实验 |
| [note_random_flow_path](note_random_flow_path/README.md) | 随机分段二次流路径：折点计数、影响界、通用接口的条件下界 | 短文候选。主定理和 OMv 归约已人工复核，不给出更快的算法 |
| [maxflow_single_chain](maxflow_single_chain/README.md) | 单链对偶割最大流，M97–M282，目标界 $m^{1+o(1)}$ | 已做一轮逐条独立核对，没有发现错误；尚未经领域专家审阅，也未发表 |
| [holy_grail_polylog](holy_grail_polylog/README.md) | 面向 $O(m\,\mathrm{polylog}\,n)$ 的研究笔记、条件结果和受限反例；2026-12-13 并入的几组可能单独成文的结果也在这里 | 目标开放。新并入的几组大多只读过主线，见[潜力评估](POTENTIAL.md) |
| [route1_archive](route1_archive/README.md) | route1 其余材料：M01–M48、M56–M96、子定理表、反例表、弃用材料 | 历史存档 |
| [misc](misc/README.md) | 早期报告、classical_revival、clean_sota、m34 实验、另一份论文清单、P3 审计、割分摊基准程序 | **未核对，不保证正确**，已知问题列在该目录的说明里 |
| [tools](tools/run) | Lean 重放、链接与索引校验、测试回放、运行脚本 | 随布局更新 |

全库入口另有四份文档：[潜力评估](POTENTIAL.md)、[研究路线图](ROADMAP.md)（原 README）、[复核说明](reproduce.md)、[Lean 证明索引](index.md)。

## 怎么运行

每个专题目录下的 `checks/`、`proofs/`、`evidence/` 只放属于该专题的文件。少数脚本会导入另一个目录的模块，所以用下面两种方式之一运行。

~~~bash
# 方式一：在仓库根目录直接跑
tools/run icml_B_predicted_maxflow/checks/test_reference.py

# 方式二：先设置导入路径，之后可在专题目录里照笔记中的命令运行
source tools/env.sh
cd holy_grail_polylog && python3 -BS checks/test_random_curve.py
~~~

全库检查在根目录运行。

~~~bash
python3 -B tools/validate.py            # 链接、索引、公理记录、证书
python3 -B tools/recheck.py --jobs 8    # 重跑全部记录在案的测试并逐行比对 tools/tests.txt
python3 -B tools/lean.py <带 Mathlib 的 Lake 项目>   # 重放 262 个 Lean 文件
~~~

## 与研究分支同步

`research/low-slack` 仍在用平铺布局更新。把它的新提交并进来之后，在根目录运行下面的命令：新文件会移进指定目录（默认圣杯目录），失效的相对链接和根文档里的命令会改到新位置。与某个目录里已有文件同名的新文件会就地替换旧文件，所以上游正式提交快照里的稿子后，照常合并即可。原路线图 README 的改动需要手工并入 `ROADMAP.md`。在目录之间挪文件用 `python3 -B tools/move.py <目标目录> <文件...>`，它会同时改好所有指向这些文件的链接。

~~~bash
git -c merge.directoryRenames=false merge research/low-slack
python3 -B tools/relink.py holy_grail_polylog
python3 -B tools/validate.py
~~~

## 怎么读这些材料的可信度

- **Lean 证明**覆盖的是各模块里的局部引理（标量不等式、计数、有限博弈等）。图构造、数据结构和运行时间都是纸笔论证。定理条数和测试次数不说明主定理成立。
- **测试**都在很小的图上，只检查正确性和局部恒等式，不检查渐近时间。
- **"已人工复核"**指逐步重推过所列章节，范围写在各目录的说明里，没有列出的部分只是读过或没有看。
- `misc/` 和各目录下的 `audit/`、`audits/` 是其他代理写的报告，其中的结论（尤其是"首次""打破纪录""可投某会议"）没有被采信，引用前需要自己核对。

## 没有收进来的东西

`*.bundle`、缓存和编译产物、`verified_maxflow/lean/core`（与 `maxflow_single_chain/proofs` 重复的快照）、`route1_m97_audit` 里的旧版仓库副本（只保留审计报告）、`clean_sota/routeA_claude/results`（约 20 MB 实验日志）、`route1/` 下的截图。它们仍在原来的 `TCS_Network/` 目录。
