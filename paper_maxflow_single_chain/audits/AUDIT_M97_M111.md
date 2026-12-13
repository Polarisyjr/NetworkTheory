# M97–M112 单链对偶割算法：独立红队审计与文献新意核查

[路线图](README.md) · [单链合并稿](single_chain.md) · [统一参数 M110](closure.md) · [时钟深度 M111](clock_depth.md) · [联调记录](integration.md)

本报告位于独立备用目录 `route1_m97_audit`，**未改动原仓库 `route1_cleanrepo`**。审计涵盖三项工作：（1）对 2024–2026 五篇核心关联文献做真实性与新意边界核查；（2）对 M97–M112 全链路做逐模块红队数学查错与接缝修补；（3）在备用目录独立重放 Lean 4.15.0（M97–M112 共 16 个文件）与 Python 验证套件。

## 1　总判定

- **数学一致性**：在把目标从 $O(m\,\mathrm{polylog}\,n)$ 放宽到 $m^{1+o(1)}$ 后，基础版 $m\exp(O((\log m)^{3/4}(\log\log m)^{1/4}))$ 的核心证明链条（M97–M111）**逻辑自洽、无致命循环论证**。六个最容易出硬伤的跨模块衔接点经逐项验算全部站住。
- **Lean 机证范围**：M97–M112 共 16 个 Lean 文件全部通过零警告、零 `sorry`、仅用标准公理的独立重放（连同全库共 92 个模块、333 条公开声明）。其中 [M108](proofs/M108_Game.lean)（自适应升级博弈）、[M109](proofs/M109_Ledger.lean)（可换线电路欠量与总工作）、[M110](proofs/M110_Closure.lean)（有限割基与多层失败传递）、[M111](proofs/M111_ClockDepth.lean)（加性时钟深度）覆盖了核心抽象结构；图构造、索引维护与渐近时间界仍为纸笔证明。
- **投稿定位**：
  - **最对口顶会**：**STOC / FOCS / SODA**（核心卖点是“无外部动态黑盒、完全自洽的单链自适应 $j$-tree 对偶割 $m^{1+o(1)}$ 精确最大流”）。
  - **若投 ICML / NeurIPS**：应走纯 Theory / Optimization 赛道；但从风险收益比看，**稳妥冲 ICML 的第一张牌仍是 [M51–M55](layers.md)**（Learning-Augmented Exact Max Flow），M97–M111 应作为单独的高规格理论论文打磨。

## 2　2024–2026 关联文献核查与新意边界

经外部文献检索，正文引用的五篇 2024–2026 关键论文均真实存在。下表界定它们与 M97–M111 的实质差异：

| 文献 | 核心方法与结果 | M97–M111 借鉴的部分 | M97–M111 的真实增量与边界 |
|---|---|---|---|
| van den Brand et al. (FOCS 2024, arXiv:2407.10830) | 对偶最小比率割框架解递减最小费用流与转运，底层依赖动态扩展图层次结构 | [M101](tight_tree.md) 转运与紧树恢复、[M102](shift_dual.md) 移位对偶势 | 不使用动态扩展图层次维护树割稀疏器，改用单链森林与局部稀疏化 |
| Meierhans, Probst Gutenberg & Saranurak (SODA, arXiv:2504.00544) | 最坏情况多对数更新时间的扩展图剪枝与自适应动态割稀疏器 | [M97](ordered.md) 讨论的外部动态割稀疏器接口参考 | [M99](butterfly.md) + [M106](diffusion.md) + [单位剪枝](unit_prune.md) 只用摊还整数推流与扩散分解，不依赖最坏情况剪枝黑盒 |
| Goranci, Henzinger, Kiss, Momeni & Zöcklein (SODA 2026, arXiv:2601.09139) | 动态分层 $j$-tree 分解，在**非自适应对手**下支持 $O(n^\epsilon)$ 割查询 | [M103](rooted.md) 固定树删最小边森林骨架；强参数版 [M105](optimized.md) 静态树族 | 核心增量：用 [M108](game.md) 单链升级硬币博弈 + [M103](rooted.md) 重心物理根锚定将单链森林提升至**完全自适应对手**；基础版用 [M107](bfs_tree.md) 完全替代静态树族黑盒 |
| Li & Wice (Aug 2026, arXiv:2608.17384) | *Maximum Flow Without the Outer IPM*，去掉外层 IPM，仍依赖动态最小比率割数据结构 | 早期 M49/M66 路线背景 | M97–M111 回到移位对偶势但**不调用动态最小比率割黑盒**，而是把单链选树、有序分裂与可换线时钟全部展开 |
| Kyng, Meierhans, Probst Gutenberg & Sulser (Sep 2026, arXiv:2609.23852) | 直接从动态距离预言机提取原始最小比率环 | 路线对照（原始 vs 对偶） | 对偶路径，完全不使用动态距离预言机 |

**新意结论**：M97–M111 在渐近复杂度上**追平** $m^{1+o(1)}$（未突破至 $O(m\,\mathrm{polylog}\,n)$），因此不能以“刷新时间界”为卖点，必须以**“首条零外部动态黑盒、完全自洽的自适应单链 $j$-tree 对偶割算法”**（特别是 M108 自适应单链博弈 + M99/M109/M111 超立方体可换线时钟 + M106/M107 初等静态组件）作为主卖点。投稿前仍需对照 Goranci et al. (2026) 与 Li–Wice (2026) 全文，确认无局部技术重叠。

## 3　六大高危衔接点红队复核

| 审查点 | 对应模块 | 复核结论 |
|---|---|---|
| 冻结隐藏量 $H_i$ 与时变 $W(t)$ 的一致性 | [M104](single_chain.md) · [M108](game.md) | **通过**。每次失败在同一时刻 $t_0$ 用同一个 $W(t_0)$ 同时约束失败门槛与自建期望，在势递推中精确抵消；每 $m$ 步重置加物理根不动保证 $U_i(t_1)\le U_i^0+m\le A^i H_i+W(t_1)$ |
| 换阶段势能非负、松弛下界与最终取整 | [M101](tight_tree.md) · [M102](shift_dual.md) | **通过**。正整数扰动费用保证 $Q_\lambda(0)\ge 0$；人工双向星给 $\lvert y_v\rvert\le B+V$ 与 $V\le B^{-16}$；倍增阶段 $E_{2\lambda}\le 100bm$；$T=B^{48}$ 覆盖最大可能割宽 $3B^{34}$ |
| 静态树抽样经重心/LCA 闭合后的期望界 | [M103](rooted.md) · [M107](bfs_tree.md) | **通过**。重心与 LCA 闭合只会额外删除树边，保持 $F_i\subseteq T\setminus S$，仅减小 $V_{F_i}(x)$；后加边两端均为根，不跨保留森林割 $X_e$ |
| 跨层权重膨胀与多字位长 | [M99](butterfly.md) · [M110](closure.md) | **通过**。单点割支配将稳定总容量锁在 $S^{35}$；即便在未验前缀上，权重档数也至多 $O(dL\log S)=O(\log^{7/4}S)$，属固定多对数 |
| M106 扩散分解的矩界、平均质量流出与修剪常数 | [M106](diffusion.md) · [单位剪枝](unit_prune.md) | **通过**。Rademacher 四阶矩给 $\mathbb E Z^2\le 3\Phi^2$；$F=P_{R_k}\cdots P_{R_1}$ 单向流出得 $\lvert\partial_G X\rvert\ge \alpha d\lvert X\rvert$；剪枝后内流抵消得 $M=b\lvert\partial_G R'\rvert$ 与 $w\ge(3\alpha/8)d\lvert X\rvert$ |
| M99/M111 时钟误差放大与删线补偿 | [M98](relay.md) · [M109](ledger.md) · [M111](clock_depth.md) | **通过（已补齐交叉引用）**。M111 将稀疏直接保留门槛抬至 $4hn'$（保证 $\Delta\ge h\ge\ell$），使单层配对网络对时钟预算仅加 $+7$，总深度预算收紧为多对数 |

## 4　在备用目录完成的修补与仍需留意的事项

### 本次已在 `route1_m97_audit` 修补的小接缝
1. **同步 [M111](clock_depth.md) 与 [M110](closure.md)**：在 [closure.md](closure.md#L63) 补充引用 M111 的加性时钟界 $D_{\rm clk}=O((h+1)(1+d(1+L+R)))$，消除原先仅写 $D\le Q^{O(d+1)}$ 的口径割裂。
2. **明确 [M107](bfs_tree.md) 逻辑重数**：在 [bfs_tree.md](bfs_tree.md#L11) 注明按整数重数计费、无需在邻接表中物理展开副本，避免审稿人误判稀疏档的邻接表膨胀。
3. **补齐索引与公理记录**：将复制时已在场的 [M112_Grid.lean](proofs/M112_Grid.lean)（固定网格舍入与扩散重放误差）纳入 [index.py](checks/index.py)、[index.md](index.md) 与 [axioms.tsv](evidence/axioms.tsv)，使 `checks/validate.py` 在备用目录全量通过。

### 正式投稿前仍需完成的 3 项硬工作
1. **优先只投基础版**：基础版（M106 + M107）完全不依赖外部静态低伸展树黑盒，审稿链最短、最自洽；强参数版（M105）可作为推论附后。
2. **收口 M112 网格扩散**：若采用 [M112_Grid.lean](proofs/M112_Grid.lean) 替代 M106 的 $O(\log^5 N_*)$ 精确分母重放，能把多字算术额外因子从 $O(\log^{10} S)$ 大幅压薄，建议把 M112 完整写进正文以减少审稿人对大整数位长的挑剔。
3. **补齐 100% 自洽的单篇论文手稿**：目前证明分散在 15 篇 markdown 笔记中，投稿前需合并为单篇论文并逐行核对所有全局常数（$a_0, a_1, P_0, Q, J, S$）及 M103↔M97↔M99 批内端口改名、自环过滤与超限重建边界。
