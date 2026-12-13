# 分层低秩表示在电阻网络上的下界 · 短文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 10 条） · [路线图](../ROADMAP.md)

**一句话。** 在最大度三的三维格子图上，甚至在固定拓扑、电阻只取两个值的两层网格上，电流矩阵的高精度分层低秩表示需要多项式大小的参数，分区树怎么选都一样。同一族图上，把目标放宽为按输入能量抽样大电流，就能快速查询。

## 文件

- [curve_far_ports.md](curve_far_ports.md)　**下界（主结果）。** 把任意 0/1 矩阵编码进少量测量边之间的响应，再数描述长度：$(l+1)d^2(r+1)=\Omega(a/\log a)$。
- [curve_far_sample.md](curve_far_sample.md)　同一族图上的正结果：树路耦合弱时，改一条边 $\widetilde O(1)$，查询代价随 $\|x\|^2/\epsilon^2$ 增长。
- [curve_far.md](curve_far.md)　远场条件的定义和完整网格上的正结果，下界针对的就是这里的表示。
- [curve_far_batch.md](curve_far_batch.md)　一批改动后只在涉及的空间树上重建。
- [curve_far_ground.md](curve_far_ground.md)　用统一接地省去外部求解器假设，动态电阻查询。

## 状态（2026-12-13）

- **读过主线，没有逐行重推**：`curve_far_ports.md`、`curve_far_sample.md`。
- **没读**：`curve_far.md`、`curve_far_batch.md`、`curve_far_ground.md`。
- **价值判断**：下界的论证初等。正面结果的条件（公式 (1) 的收缩条件）是为同一族图定制的，称为"分离"偏强。
- **成文前要做的对照**：椭圆算子逆的分层低秩逼近在有界对比度下成立，对高对比度系数另有专门分析。这里的例子用了 $128a^3$ 的电阻比，要说明它与那些正结果的关系。这部分文献我没有查。

## 复核

~~~bash
PYFLAGS=-Bu tools/run note_far_field_lower_bound/checks/curve_far_ports.py
PYFLAGS=-Bu tools/run note_far_field_lower_bound/checks/curve_far_run.py
~~~

小图上的数值检查，记录在 `evidence/`。
