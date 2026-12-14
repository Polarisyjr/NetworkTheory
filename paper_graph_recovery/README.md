# 从逆因子或黑盒乘法恢复显式图 · 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 12 条） · [路线图](../ROADMAP.md)

**一句话。** 给出一个矩形矩阵 $B$，已知 $BB^\top$ 在零和输入上与某张未知图的拉普拉斯伪逆相差多对数倍。只用 $B,B^\top$ 的多对数次乘法和近线性额外工作，恢复一张显式的多对数倍谱近似图，不枚举点对。

2026-12-14 从 [paper_inverse_frame](../paper_inverse_frame/README.md) 拆出。拆开的理由是把握不同：这里的证明是整组里最复杂的，近似倍数的指数很大；逆因子那篇不需要它。以后是否合回去，或并入 [paper_terminal_operator](../paper_terminal_operator/README.md)，等独立核对后再定。

## 文件

- [curve_hidden_graph.md](curve_hidden_graph.md)　主定理。候选边用完全二分图隐式表示，随机平移方格只细分不展开，矩阵乘权做打包。
- [curve_terminal_graph.md](curve_terminal_graph.md)　推论：对 [逆因子](../paper_inverse_frame/curve_resolvent_frame.md)取终端行，任选 $k$ 个终端后用 $k\cdot\mathrm{polylog}$ 时间输出近似 Schur 补的显式图，支持事后加边。
- [curve_hidden_matvec.md](curve_hidden_matvec.md)　推论：只给逆矩阵的乘法黑盒也能恢复。

## 状态（2026-12-14）

- **读过主线，没有重推**：三篇全文。
- **把握**：中偏低。`curve_hidden_graph.md` 的外层轮数是 $128\kappa p^{61}$，近似倍数是 $\log$ 的几十次方。
- **查重**：多对数次乘法恢复图已有先例（Jambulapati、Shiragur、Sidford，arXiv 1812.06295，约 $n^2$ 时间；另见 arXiv 2310.18265）。新的只是额外工作量降到近线性，代价是多对数倍而非常数倍近似。
- **谁在用它**：[paper_terminal_operator](../paper_terminal_operator/README.md) 用 `curve_terminal_graph.md` 的粗终端图作预条件和测试输入，在那里近似倍数只影响运行时间。[paper_resistance_transport](../paper_resistance_transport/README.md) 也引用它。
- **下一步**：独立逐行核对 `curve_hidden_graph.md`；把近似倍数的指数压下来。

## 复核

~~~bash
PYFLAGS=-Bu tools/run paper_graph_recovery/checks/curve_hidden_graph.py
PYFLAGS=-Bu tools/run paper_graph_recovery/checks/curve_hidden_matvec.py
~~~

另一个代理对这三篇的审计放在 `paper_inverse_frame/audits/p3_resolvent_audit`，评价见那个目录的说明。
