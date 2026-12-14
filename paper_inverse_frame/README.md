# 拉普拉斯逆的逐行稀疏因子与电阻捷径图 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 5 条） · [路线图](../ROADMAP.md)

**一句话。** 近线性时间构造矩阵 $B$，每行只有多对数个非零元，使 $\|B^\top b\|^2$ 对**全部**零和需求同时多对数倍近似 $b^\top L^\dagger b$。只读这张表，就能确定性地造出一张"电阻捷径图"：任意两点之间有多对数跳、长度至多多对数倍 $\sqrt{R_{uv}}$ 的路，而整张图的拉普拉斯仍被原图的多对数倍控制。

本目录只依赖静态拉普拉斯求解器，不依赖仓库里其他候选稿。它是 [paper_graph_recovery](../paper_graph_recovery/README.md)、[paper_terminal_operator](../paper_terminal_operator/README.md)、[paper_resistance_transport](../paper_resistance_transport/README.md) 三个目录的底座。

## 文件

- [curve_resolvent_frame.md](curve_resolvent_frame.md)　主定理。多尺度预解式按电势高度分档抽样，存相邻区域局部解之差。第 6 节是有符号对角占优矩阵，第 7 节是平面图对偶的环流表，第 8 节是任选终端后的能量近似（只需读 $B$ 的对应行）。
- [curve_single_paths.md](curve_single_paths.md)　电阻捷径图。给定合格的 $B$ 后构造是确定性的；事后任选 $k$ 个终端也只需 $k\cdot\mathrm{polylog}$ 工作。
- [curve_harmonic_records.md](curve_harmonic_records.md)　动机：随机消元的调和基在因子内部取绝对值后仍有对数谱界；但在三维网格上逐点截断需要 $\Omega(n^{4/3})$ 支撑。

捷径图的三个早期版本（`curve_resistance_paths`、`curve_price_paths`、`curve_schur_trees`，界为次多项式或只控制期望）留在[圣杯目录](../research_polylog_maxflow/README.md)，已被 `curve_single_paths.md` 取代。

## 状态（2026-12-14）

- **读过主线，没有逐行重推**：`curve_resolvent_frame.md` 全文，期望下界、重叠上界、矩阵 Chernoff 放大三步成立。
- **只读了定理陈述**：`curve_single_paths.md` 第 1 节。它是 2026-12-14 凌晨新写的稿子。
- **已知要补的一处**：`curve_resolvent_frame.md` 第 5 节分桶定位漏了一个并合界（两个重项落进同一桶），一句话可补。这是 `audits/` 里那份审计指出的，属实。
- **查重**：
  - 逆因子没有找到同类结果。已有的稀疏近似逆（Peng 与 Spielman，arXiv 1311.3286 等）是多个稀疏矩阵的乘积，展开后每行不稀疏。
  - 捷径图没有查。要对照的是跳集、谱稀疏化与电阻度量上的低直径分解三类文献，看"距离取 $\sqrt{R}$、路短且跳数少、按长度平方倒数计电导时仍有全谱上界"三个条件有没有一起出现过。稿子自己也写明初步检索不足以判断优先权。
- **需要降调的说法**：对事先固定的查询，JL 草图已能给 $1\pm\epsilon$，这里的卖点只有"对全部需求同时成立、允许自适应"；每行支撑约 $\log^8 n$，谈不上实用的预条件器。
- **下一步**：两篇都逐行核对。它们依赖最浅，是后面三个目录的前提，应最先核。

## 复核

~~~bash
PYFLAGS=-Bu tools/run paper_inverse_frame/checks/curve_resolvent_frame.py
PYFLAGS=-Bu tools/run paper_inverse_frame/checks/curve_single_paths.py
~~~

脚本用 NumPy 稠密运算，在几十个点的图上检查恒等式和谱界，输出记录在 `evidence/`。它们不验证渐近时间、有限位误差和高概率界。

## audits 目录

[audits/p3_resolvent_audit/AUDIT_REPORT.md](audits/p3_resolvent_audit/AUDIT_REPORT.md) 是另一个代理在 2026-12-13 做的审计，范围包括本目录的 `curve_resolvent_frame.md` 和现在放在 [paper_graph_recovery](../paper_graph_recovery/README.md) 的三篇，不包括 `curve_single_paths.md`。附[投稿蓝图](audits/p3_resolvent_audit/PAPER_BLUEPRINT.md)、[删边分析](audits/p3_resolvent_audit/DELETION_AND_M1O1_ANALYSIS.md)和两个测试脚本。它的结论是没有致命错误、三处小修，其中分桶并合界一条属实。它的文献对比表漏了 arXiv 1812.06295；"旗舰""100% 严密"和八条附赠推论的价值判断没有被采信。脚本里写的是原机器上的绝对路径。
