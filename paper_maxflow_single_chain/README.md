# 单链对偶割最大流（M97–M282）· 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 1 条） · [路线图](../ROADMAP.md) · [Lean 索引](../index.md)

**声称的结果。** 多项式有界整数容量的有向最大流，期望和高概率时间 $O(n)+m\exp(O(\sqrt{\log m\log\log m}))$，见 [deadline.md](deadline.md)（M139）和 [attempt.md](attempt.md)（M137）。**状态：2026-12-13 做过一轮逐条独立核对，约 230 个证明步骤，没有发现错误（见下）。涉及三个模型（署名依仓库所有者的说明，文件里没有记录）：证明由 Astra 撰写，早期的 M97–M112 审计应当也出自 Astra；`verified_maxflow` 的端到端核验由 Neon 完成；2026-12-13 的逐条核对由 Fable 完成。也就是说，独立于作者的核对有 Neon 和 Fable 两轮（见本页末尾的 audits 目录）。结论尚未经领域专家审阅，也未发表，引用时请按"有完整证明、经多轮模型核对、待专家审阅的结果"对待。** 作为对照，目前文献中最好的显式界是 van den Brand 等人（FOCS 2024，arXiv 2407.10830）的随机 $m\,e^{O((\log m)^{3/4}\log\log m)}$。

## 从哪里读

- [end_to_end.md](end_to_end.md)　固定版本的端到端审查稿，建议从这里开始。
- [attempt.md](attempt.md) · [deadline.md](deadline.md)　单次尝试的总账（M137）和有限时限与尾界（M139）。
- [chain_proof.md](chain_proof.md)　M144–M150 的跨模块证明，末节列出实际图、程序与数学前提之间尚未机证的部分。
- [single_chain.md](single_chain.md) · [streams.md](streams.md) · [windows.md](windows.md)　早期的三个版本（M104、M123、M114）。
- [integration.md](integration.md)　小规模联调记录。
- 证明顺序表和各模块的一句话说明在[路线图](../ROADMAP.md)的"单链对偶割算法"一节。

主要组件：整数恢复与对偶阶段（[tight_tree.md](tight_tree.md)、[shift_dual.md](shift_dual.md)、[recovery.md](recovery.md)），选树与森林（[cones.md](cones.md)、[ranked.md](ranked.md)、[rooted.md](rooted.md)、[local_roots.md](local_roots.md)、[paths.md](paths.md)、[tree_record.md](tree_record.md)），静态分解与冻结样本（[diffusion.md](diffusion.md)、[moments.md](moments.md)、[frozen.md](frozen.md)、[targets.md](targets.md)、[static_node.md](static_node.md)、[unit_prune.md](unit_prune.md)、[heights.md](heights.md)），读数（[blocks.md](blocks.md)、[boundary.md](boundary.md)、[relay.md](relay.md)），跨层与计费（[snapshot.md](snapshot.md)、[bank.md](bank.md)、[flat.md](flat.md)、[table_work.md](table_work.md)、[prefix_work.md](prefix_work.md)、[execution.md](execution.md)），以及针对选割参数的反例（[triangles.md](triangles.md)、[parallel.md](parallel.md)、[fan.md](fan.md)、[components.md](components.md)）。

## 状态（2026-12-13）

- 账本层面查得很严：下面的 Lean 文件和测试回放可以基本排除计费算术上的错误。从算法到账本的对应（程序的真实历史是否满足账本的前提）是纸笔论证，下面这一轮核对逐条重推的主要就是这一层；堆、指针表、字长这些实现细节只判断为合理，没有逐项验证。
- **2026-12-13 的独立核对。** 先通读固定版本 [end_to_end.md](end_to_end.md)，再把其余内容分成七个包逐条重推，约 230 个证明步骤，**没有发现错误**。完整记录、各包结论、接口清单和待清理事项见 [audits/independent_check_2026-12-13/REPORT.md](audits/independent_check_2026-12-13/REPORT.md)。要点：
  - 外壳对内部结构的十几条假设（合起来就是 Lean 主定理里的"执行树合法"）除"首错之后的安全性"外都有对应的包确认。
  - 仍然开着的：带退点的稀疏表蕴含的结论比查到的文献强，需要专家过目；从具体程序到抽象记录的对应只有文字论证；几处"充分大"没有显式门槛。
  - 结果是纯渐近的，主分支要到 $\log_2 S\ge14337$ 才启用。
  - 这一轮的八个核对者是同一个模型（Fable）的不同实例，模拟都在很小的规模上。加上此前 Neon 的端到端核验，共同盲点的顾虑减轻了，但仍不能代替领域专家的审阅。
- **成文建议。** 选树族可以改为引用文献；剪枝应保留自己的版本（文献定理对删除次数有上限）；静态扩展分解要么保留，要么引用后加一层验证。需要自己写证明的新内容是：对偶势步与层次的接口、激活与冻结割、带退点的自适应稀疏表、单链升级博弈、变化弧检测。
- `proofs/` 下 186 个 Lean 文件机证的是抽象引理（有限博弈、换线账目、矩界、计费递推等）。图构造、动态数据结构、程序与证明中历史的对应、总时间界都是纸笔论证。
- `evidence/` 里的流割证书来自两点图和三点图的完整回放。
- 最需要独立核对的环节：单次静态样本对整个自适应删除过程有效（M136、M165–M169）、选割参数不随层数连乘（M125、M126、M130）、数据结构能按各项单价生成证明里用到的记录（M263–M276）。

## audits 目录

- [audits/verified_maxflow/AUDIT_REPORT.md](audits/verified_maxflow/AUDIT_REPORT.md)　Neon 完成的端到端核验（署名依仓库所有者的说明，文件本身没有记录）：四个桥接 Lean 模块和一个独立 Python 求解器。它的 Lean 主定理把整棵执行树的合法性（`DataStructureRealization` 中的 `Valid`）作为假设；30 个测试实例最多 16 个点。原报告引用的 `lean/core` 是 `proofs/` 的只读快照，没有重复收入。
- [audits/AUDIT_M97_M111.md](audits/AUDIT_M97_M111.md)　早期对 M97–M112 的审计报告，应当出自作者 Astra 本身（依仓库所有者的说明），所以它是作者的自查，不算独立核对。文中的相对链接指向当时的平铺布局，在这里不可点击。

这两份都早于 2026-12-13 那一轮；第一份是独立于作者的核对，第二份是作者的自查。它们与那一轮在重叠的部分结论一致：转运归约与恢复、对偶势步、有根森林、扩散分解、剪枝、升级博弈都没有发现错误。范围上的区别是：第一份的端到端实例最多 16 个点，第二份针对的是较早的 M97–M112 版本。
