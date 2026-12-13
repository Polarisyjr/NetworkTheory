# 拉普拉斯逆的逐行稀疏因子 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 5 条） · [路线图](../ROADMAP.md)

**一句话。** 近线性时间构造矩阵 $B$，每行只有多对数个非零元，使 $\|B^\top b\|^2$ 对**全部**零和需求同时多对数倍近似 $b^\top L^\dagger b$。在此之上有两组延伸：从因子或黑盒乘法恢复显式图，以及把电流投影显式稀疏化到加性谱误差。

## 三块内容

按证明所用的办法分成三块，各自独立，把握依次降低再回升。

**一、逐行稀疏因子。**
- [curve_resolvent_frame.md](curve_resolvent_frame.md)　主定理。多尺度预解式按电势高度分档抽样，存相邻区域局部解之差。第 6 节是有符号对角占优矩阵，第 7 节是平面图对偶的环流表，第 8 节是任选终端后的能量近似（只需读 $B$ 的对应行）。
- [curve_harmonic_records.md](curve_harmonic_records.md)　动机：随机消元的调和基在因子内部取绝对值后仍有对数谱界；但在三维网格上逐点截断需要 $\Omega(n^{4/3})$ 支撑。

**二、恢复显式图。**
- [curve_hidden_graph.md](curve_hidden_graph.md)　给出因子 $B$，用多对数次乘法和近线性额外工作恢复显式的多对数倍谱近似图，不枚举点对。
- [curve_terminal_graph.md](curve_terminal_graph.md)　推论：预处理后任选 $k$ 个终端，$k\cdot\mathrm{polylog}$ 时间输出近似 Schur 补的显式图，支持事后加边。
- [curve_hidden_matvec.md](curve_hidden_matvec.md)　推论：只给逆矩阵的乘法黑盒也能恢复。

**三、加性误差的投影稀疏化。**
- [curve_signed_fit.md](curve_signed_fit.md)　近线性时间构造显式稀疏矩阵 $Z$，使 $\|J-Z\|\le\epsilon$。
- [curve_signed_mass.md](curve_signed_mass.md)　把抽样代价与建表精度分开的加强。

## 状态（2026-12-13）

- **读过主线，没有逐行重推**：全部七篇的主定理和证明步骤。第一块的期望下界、重叠上界、矩阵 Chernoff 放大三步成立。`curve_signed_fit.md` 依赖的 `curve_feedback.md` 第 4–5 节（在圣杯目录）没读。
- **已知要补的一处**：`curve_resolvent_frame.md` 第 5 节分桶定位漏了一个并合界（两个重项落进同一桶），一句话可补。这是 `audits/` 里那份审计指出的，属实。
- **把握**：第一块中；第二块中偏低，`curve_hidden_graph.md` 是最复杂的一篇，近似倍数是 $\log$ 的几十次方（外层轮数 $128\kappa p^{61}$）；第三块未单独评估，稿子自己写明存在性可由已有局部化界得到，新的是近线性构造。
- **查重**：
  - 第一块没有找到同类结果。已有的稀疏近似逆（Peng 与 Spielman，arXiv 1311.3286 等）是多个稀疏矩阵的乘积，展开后每行不稀疏。
  - 第二块：多对数次乘法恢复图已有先例（Jambulapati、Shiragur、Sidford，arXiv 1812.06295，约 $n^2$ 时间；另见 arXiv 2310.18265）。新的只是额外工作量降到近线性，代价是多对数倍而非常数倍近似。
- **需要降调的说法**：对事先固定的查询，JL 草图已能给 $1\pm\epsilon$，这里的卖点只有"对全部需求同时成立、允许自适应"；每行支撑约 $\log^8 n$，谈不上实用的预条件器。
- **成文建议**：第一块可以先单独成文。第二块等独立逐行核对完再决定并入还是另写。审计列的八条"附赠推论"不值得单拆，理由见[潜力评估](../POTENTIAL.md)第 5 条。

## 复核

~~~bash
PYFLAGS=-Bu tools/run paper_inverse_frame/checks/curve_resolvent_frame.py
PYFLAGS=-Bu tools/run paper_inverse_frame/checks/curve_hidden_graph.py
PYFLAGS=-Bu tools/run paper_inverse_frame/checks/curve_hidden_matvec.py
~~~

脚本都用 NumPy 稠密运算，在几十个点的图上检查恒等式和谱界，输出记录在 `evidence/`。它们不验证渐近时间、有限位误差和高概率界。

## audits 目录

[audits/p3_resolvent_audit/AUDIT_REPORT.md](audits/p3_resolvent_audit/AUDIT_REPORT.md) 是另一个代理的审计，附[投稿蓝图](audits/p3_resolvent_audit/PAPER_BLUEPRINT.md)、[删边分析](audits/p3_resolvent_audit/DELETION_AND_M1O1_ANALYSIS.md)和两个测试脚本。它的结论是没有致命错误、三处小修，其中分桶并合界一条属实。它的文献对比表漏了 arXiv 1812.06295；"旗舰""100% 严密"和八条附赠推论的价值判断没有被采信。脚本里写的是原机器上的绝对路径。
