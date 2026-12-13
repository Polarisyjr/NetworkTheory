# 短环分解与随机图短环打包的互推 · 短文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 7 条） · [路线图](../ROADMAP.md)

**一句话。** 在允许随机化和多对数损失时，下面三件事互相推出：一般图的短环分解（剩 $O(n)$ 条边）、快速混合图上的显式环割表、独立均匀端点的随机图上覆盖逆多对数比例边的短环打包。**三者的近线性算法都还没有。**

## 文件

- [curve_bridge.md](curve_bridge.md)　正向：随机图上的打包给出快速混合图的环割表。关键是固定起终点的游走仍在所有环流方向上保有方差（第 2 节）。
- [curve_bridge_reverse.md](curve_bridge_reverse.md)　反向：从任意显式实环流列，每列至多一次广搜，提取边不交的短环；结合静态扩展图分解得到一般图的短环分解。

相关但留在[圣杯目录](../research_polylog_maxflow/README.md)的：环割表本身的存在性与验收（`curve_catalog`、`curve_verify`）、再归约到一位弱预测（`curve_one_bit`），以及随机图上打包的各种受限模型上下界。静态扩展图分解 M106 在[单链目录](../paper_maxflow_single_chain/diffusion.md)。

## 状态（2026-12-13）

- **读过主线，没有逐行重推**：两篇的全部步骤。条件方差的鞅差论证和逐列广搜的计数都短，没有看出问题。
- **已知时间界**：用 Parter 与 Yogev 的短环分解，正向给出 $m^{1+o(1)}$ 的建表。
- **价值判断**：结论干净，适合八到十页的短文。短环分解近年已被新的稀疏化方法绕开，读者面在变窄。圣杯目录里那一长串受限模型下界不要放进正文。

## 复核

~~~bash
tools/run note_cycle_reduction/checks/test_curve_bridge.py
tools/run note_cycle_reduction/checks/test_curve_bridge_grid.py
tools/run note_cycle_reduction/checks/test_curve_bridge_reverse.py
~~~

小图上的精确检查。打包用重复广搜，没有实现近线性打包。
