# misc · 未核对的材料

[仓库入口](../README.md)

**这里的内容不保证正确。** 大部分是其他代理在自动循环中写的报告，标题里常有"突破""封死""首次"之类的措辞。下面列出目录和已经查出的问题，没有列出问题的部分只是没有人查过。目录内的文件是原样拷贝，文中的绝对路径和相对链接没有调整。

| 目录 | 内容 | 已知问题 |
|---|---|---|
| `tcs_reports/` | 最早的 Route 1 报告 00–40、对应的 `verify_*.py`、`lean_proofs/`、`route1/`、`route2/` | 26 号报告称任何稠密 $\ell_\infty$ 信赖域内点法都不行，不成立：同样信赖域的长步路径跟踪在它的反例上只需 $O(\log r)$ 步。有界松弛的阶段（11–14、20 号）不能收敛到最优，测试目标是人为的内点。27 号的 AsymBoxQuad 是有向残量流的重述。31、34 号的有界树宽算法在树宽依赖上不如 Dong 与 Ye（ESA 2024，arXiv 2308.14727）的 $\widetilde O(m\sqrt\tau)$。Lean 文件多为把关键步骤当假设的标量引理 |
| `classical_revival/` | "经典方法复兴"的六轮探索和两份手稿 | `paper_beta_alpha_4_5` 声称把指数从 7/8 降到 4/5 并刷新纪录。arXiv 2407.10830（FOCS 2024）已有随机 3/4、确定性 5/6，手稿的对比表漏了它。`paper_alpha_strongly_poly` 只覆盖容量分离或费用按字典序分离的特例，其中 $n^{3.9357}$ 依赖快速矩阵乘法，一般情形的 Orlin 界没有被改进 |
| `clean_sota/` | "更干净的几乎线性算法"探索，含 `track_A_clean_ipm`、`track_B_dag_no_ipm`、`routeA_claude` | Track A 的出发点是对 CKLPGS22 的误读：单棵树在自适应内点法下的存活定理原文已有。这条线后来被原作者组的后续工作取代（arXiv 2311.18295、2407.10830、2609.23852）。`routeA_claude/theory/` 是逐条对照原文写的核对笔记，相对可靠，其中 06 号是窄邻域 $\ell_\infty$ 中心路径跟踪的 $\Omega(m^{1/3-\epsilon})$ 下界证明 |
| `m34_asym_experiment/` | 单侧 AsymBoxQuad 的有向内层实验 | 目录自己的说明写明 M34 整体仍开放，没有做文献首创性判断 |
| `portfolio/` | 另一个代理在 2026-12-13 写的论文清单（P1–P8）原文 | 多处说法偏强："零证明风险""首个端到端机器验证""已跑赢主流求解器""旗舰"。逐条的不同判断见[潜力评估](../POTENTIAL.md)最后一节 |

原先放在这里的 P3 审计和割分摊基准程序已挪到各自的专题目录：`paper_inverse_frame/audits/p3_resolvent_audit` 和 `paper_order_scan/bench`。

没有收入：`clean_sota/routeA_claude/results`（实验日志）、`route1/` 下的截图、一个编译出的 `.so` 文件。
