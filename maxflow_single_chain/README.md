# 单链对偶割最大流（M97–M282）

[仓库入口](../README.md) · [路线图](../ROADMAP.md) · [Lean 索引](../index.md)

**声称的结果。** 多项式有界整数容量的有向最大流，期望和高概率时间 $O(n)+m\exp(O(\sqrt{\log m\log\log m}))$，见 [deadline.md](deadline.md)（M139）和 [attempt.md](attempt.md)（M137）。**纸笔论证仍待独立复核，本目录不能当作已证定理引用。** 作为对照，目前文献中最好的显式界是 van den Brand 等人（FOCS 2024，arXiv 2407.10830）的随机 $m\,e^{O((\log m)^{3/4}\log\log m)}$。

## 从哪里读

- [end_to_end.md](end_to_end.md)　固定版本的端到端审查稿，建议从这里开始。
- [attempt.md](attempt.md) · [deadline.md](deadline.md)　单次尝试的总账（M137）和有限时限与尾界（M139）。
- [chain_proof.md](chain_proof.md)　M144–M150 的跨模块证明，末节列出实际图、程序与数学前提之间尚未机证的部分。
- [single_chain.md](single_chain.md) · [streams.md](streams.md) · [windows.md](windows.md)　早期的三个版本（M104、M123、M114）。
- [integration.md](integration.md)　小规模联调记录。
- 证明顺序表和各模块的一句话说明在[路线图](../ROADMAP.md)的"单链对偶割算法"一节。

主要组件：整数恢复与对偶阶段（[tight_tree.md](tight_tree.md)、[shift_dual.md](shift_dual.md)、[recovery.md](recovery.md)），选树与森林（[cones.md](cones.md)、[ranked.md](ranked.md)、[rooted.md](rooted.md)、[local_roots.md](local_roots.md)、[paths.md](paths.md)、[tree_record.md](tree_record.md)），静态分解与冻结样本（[diffusion.md](diffusion.md)、[moments.md](moments.md)、[frozen.md](frozen.md)、[targets.md](targets.md)、[static_node.md](static_node.md)、[unit_prune.md](unit_prune.md)、[heights.md](heights.md)），读数（[blocks.md](blocks.md)、[boundary.md](boundary.md)、[relay.md](relay.md)），跨层与计费（[snapshot.md](snapshot.md)、[bank.md](bank.md)、[flat.md](flat.md)、[table_work.md](table_work.md)、[prefix_work.md](prefix_work.md)、[execution.md](execution.md)），以及针对选割参数的反例（[triangles.md](triangles.md)、[parallel.md](parallel.md)、[fan.md](fan.md)、[components.md](components.md)）。

## 状态（2026-12-13）

- 账本层面查得很严：下面的 Lean 文件和测试回放可以基本排除计费算术上的错误。从算法到账本的对应（程序的真实历史是否满足账本的前提）是纸笔论证，作者以外只有下面这一轮部分核读。
- **2026-12-13 的独立核读**，对象是 [end_to_end.md](end_to_end.md) 全文，没有发现错误。
  - 逐步重推过：第 2 节的截断对数切线界和单步增益 $\Delta Q\ge1/(32J^2)$；[frozen.md](frozen.md) 的任意退点顺序不等式 (2)–(4)，以及为什么保留已删边的旧样本仍对所有割成立；第 5 节的失败不等式 $J\langle g,x\rangle\le7W+3M$ 及其与 $J\ge24(1+2P)^l$ 的代数；每步只有一条保留森林边的势差改变，所以漂移至多 $m/(8J)$；第 7 节的隔离、扫描 $2s_e<1$ 取树和恢复流非负；第 2 节的远阶段不等式 $\langle g,x\rangle\ge W/2$；[execution.md](execution.md) 第 1 节的升级恒等式 $U_{c::s}=(1-p)V_{c,s}+pRU_s+2p^2q_s\mu_s$ 和由它得到的上鞅。博弈势 $B$ 不含 $W$，$D_s$ 只在失败当时的 $W$ 下取值，所以见证尺度随时间变化不影响越界概率的界（见 [bank.md](bank.md) 第 2 节）。
  - 在设计层面核对过、未逐行验证：[local_roots.md](local_roots.md) 的激活规则（每段切最小边，所以无根侧真宽至多 $2u_e$，梯度和可由两个安装子树和相减）；[boundary.md](boundary.md) 的变化弧检测（只标每个分量的代表色，同桶的保证与随机偏移无关，偏移在块结束后才抽）。
  - 第 6 节的表账只在设计层面核对：下一层的规模预算、每次外删引起的退回量 $\Delta k_0\le L|R|$、缓冲满额才全建，这几条与 [table_work.md](table_work.md) 的陈述一致，没有逐条验证。
  - 没有看：静态扩展分解（[static_node.md](static_node.md)、[sweep_cut.md](sweep_cut.md)）、剪枝（[heights.md](heights.md)）、选树族的矩界（[cones.md](cones.md)、[ranked.md](ranked.md)）、动态连通性的接入，以及从具体程序到执行记录的逐步对应（[execution.md](execution.md) 第 7 节列的四项）。
- **成文建议。** 静态扩展分解、剪枝和低拥塞树族都是已有文献里的标准工具，这里各自重写了一版。论文里改为引用现成定理，新证明就只剩对偶势步与层次的接口、激活与冻结割、带退点的自适应稀疏表、单链升级博弈和变化弧检测这几项，篇幅和审稿负担都会小很多。
- `proofs/` 下 186 个 Lean 文件机证的是抽象引理（有限博弈、换线账目、矩界、计费递推等）。图构造、动态数据结构、程序与证明中历史的对应、总时间界都是纸笔论证。
- `evidence/` 里的流割证书来自两点图和三点图的完整回放。
- 最需要独立核对的环节：单次静态样本对整个自适应删除过程有效（M136、M165–M169）、选割参数不随层数连乘（M125、M126、M130）、数据结构能按各项单价生成证明里用到的记录（M263–M276）。

## audits 目录

- [audits/verified_maxflow/AUDIT_REPORT.md](audits/verified_maxflow/AUDIT_REPORT.md)　另一个代理的端到端核验：四个桥接 Lean 模块和一个独立 Python 求解器。它的 Lean 主定理把整棵执行树的合法性（`DataStructureRealization` 中的 `Valid`）作为假设；30 个测试实例最多 16 个点。原报告引用的 `lean/core` 是 `proofs/` 的只读快照，没有重复收入。
- [audits/AUDIT_M97_M111.md](audits/AUDIT_M97_M111.md)　早期对 M97–M112 的审计报告，文中的相对链接指向当时的平铺布局，在这里不可点击。

两份报告的"通过"结论都没有被独立确认。
