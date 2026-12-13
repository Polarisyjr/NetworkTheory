# 按点序一次扫描的对偶步（Block-OrderShare）· 论文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 11 条） · [路线图](../ROADMAP.md)

**一句话。** 对带盒约束的可分二次网络流 $\min\{\tfrac12\|f-a\|^2: Df=b,\ 0\le f\le u\}$ 做对偶上升时，给定任意点序，一次 $O((m+n)\log)$ 扫描同时处理该点序的全部前缀割；给定一个预测方向，同时重选所有层间距，增益不低于沿该方向的精确线搜索。**一般图上怎样找到好点序没有保证，实验效果还没有定论。**

## 文件

- [flow_order.md](flow_order.md)　一次扫描处理一整串前缀割，跨多层的弧不展开；修正的平方代价在该点序最优值的常数倍内，附对偶证书。第 4 节：最好的点序恰好取到到守恒盒的距离，由此得到以"有好点序"为条件的精确最大流。
- [flow_order_cost.md](flow_order_cost.md)　保留整份点势、带初始费用的版本：区间容量覆盖的原对偶算法，按端点数计费。第 6 节：条件下的整数最小费用流。
- [flow_order_share.md](flow_order_share.md)　分摊定理和"不低于精确线搜索"的保证；用试送流暴露有向割；广搜序和电流势序在一族三维网格上第一步只保留 $O(1/m)$ 的例子。
- [flow_order_strip.md](flow_order_strip.md)　受限分离：单位双轨格图上，一次广搜后的前缀扫描就能送满，而另一种投影方法需要 $\Omega(m/\log m)$ 次。
- `bench/`　C++ 和 Python 基准程序及三份结果，见下。

相关但留在[圣杯目录](../research_polylog_maxflow/README.md)的：`flow_box_angle`、`flow_march`、`flow_cut_groups`、`flow_cut_lift`。

## 状态（2026-12-13）

- **读过主线，没有逐行重推**：前三篇的定理和证明。`flow_order_strip.md` 只读了摘要。
- **理论的边界**：
  - "不低于线搜索"是逐步的支配关系，不是更好的收敛率。
  - 收敛率以每轮有质量在 $\rho$ 倍内的点序为条件，而自然的点序可以很差。
  - 因此撑不起纯理论会议论文，适合作为优化方法论文的理论部分。
- **实验现状**（[bench/mvp_results.txt](bench/mvp_results.txt)，7 个实例，至多 1.6 万点，目标相对误差 $10^{-3}$）：

| 对比 | 结果 |
|---|---|
| 同一方向上换掉一维线搜索 | 迭代数减少到 0.41–0.87 倍；每步更贵，7 例中 3 例总耗时更长 |
| 对 SciPy 的 L-BFGS-B | 耗时比 0.6 到 2.7 倍，7 例中 2 例更慢 |
| 对 OSQP | 一例 OSQP 更快（73 ms 对 223 ms） |
| 对 Clarabel | 精度不同（$10^{-3}$ 对 $10^{-10}$），不可比 |

- **下一步**：先补"同一方向生成器 + 一维线搜索"的完整对照（现在缺"活跃集拉普拉斯 + 一维线搜索"一格），再按结果决定是否投入。完整的实验清单和判据见[潜力评估](../POTENTIAL.md)第 11 条。

## 复核

~~~bash
tools/run paper_order_scan/checks/test_flow_order.py
tools/run paper_order_scan/checks/test_flow_order_cost.py
tools/run paper_order_scan/checks/test_flow_order_share.py
tools/run paper_order_scan/checks/test_flow_order_mincost.py
~~~

`test_flow_order_comparison.py`、`test_flow_order_predict.py`、`test_flow_order_search.py` 需要 NumPy，用 `PYFLAGS=-Bu tools/run ...` 运行。

## bench 目录

另一个代理写的基准程序：`mvp_core.cpp`、`order_share_core.cpp`、`order_share_v2.cpp` 是 C++ 核心，`run_*.py` 是驱动脚本，三个 `*_results.txt` 是输出。脚本里写的是原机器上的绝对路径，编译产物没有收入，需要改路径并重新编译才能运行。这些程序没有经过复核，也不在 `tools/validate.py` 的检查范围内。
