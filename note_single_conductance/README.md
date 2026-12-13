# 单套电导的电流路由与固定权重的短中心路径 · 短文候选

[仓库入口](../README.md) · [潜力评估](../POTENTIAL.md)（第 2、8 条） · [路线图](../ROADMAP.md)

**一句话。** 两个存在性定理，都是对权重用 Brouwer 不动点。第一个回答 Goranci、Henzinger、Räcke、Sachdeva、Sricharan（ITCS 2024，arXiv 2303.02491）在引言里提出的问题：是否存在一套非均匀电导，使电流路由对拥塞有多对数竞争比。**两个结果都不给出找权重的算法。**

## 结果

**定理 1（单套电导）。** [curve_balance.md](curve_balance.md)　对任意带正容量的无向图，存在一套与需求无关的电导，使电流路由的最大拥塞竞争比小于 $4\ln n$，电阻乘子总和至多 $4m$。

**定理 2（固定权重的短路径）。** [curve_balance_path.md](curve_balance_path.md)　对任意正整数容量有向图，存在一组全程不变、总量至多两倍弧数的对数障碍权重，使中心路径可分成 $O(P^2)$ 个预定区间，每条弧两侧剩余容量在区间内只变常数倍。附一个可用多对数次静态投影验收的离散版本。

## 其余文件

- [curve_balance_stability.md](curve_balance_stability.md)　比较两套固定权重在每一时刻的中心和速度；用少量投影检验一段候选点势。
- [curve_balance_fold.md](curve_balance_fold.md)　由环流空间和费用定义一个整数 $k$，$k$ 小时给出显式权重和 $O(P\sqrt k)$ 个区间；一般图上 $k$ 可以是线性的。
- [curve_balance_ray.md](curve_balance_ray.md)　精确线性势的充要条件；对单位容量、唯一最优的实例，找这种权重与找最优解可相互归约。
- [curve_balance_ladder.md](curve_balance_ladder.md)　附例：全一权重在真实中心路径上的一次急转。

## 状态（2026-12-13）

- **逐行核对**：`curve_balance.md` 第 1–2 节（矩阵恒等式 $R=V^{-1}JV$、自映射、不动点处的行和、竞争比与行和的等价）；`curve_balance_path.md` 第 1–2 节的能量界和不动点。没有发现错误。
- **读过主线**：`curve_balance_path.md` 第 3–5 节（离散映射、精度、恢复）。
- **没读**：`curve_balance_stability.md`、`curve_balance_fold.md`、`curve_balance_ray.md`、`curve_balance_ladder.md`。
- **外部依赖**：对任意电导都成立的谱界 $\||J|\|_2\le A$。Schild、Rao、Srivastava（arXiv 1708.01632 定理 1.5）对任意加权图给 $O(\log^2 n)$，已发表，只用它也得到 $O(\log^2 n)$ 的存在性。arXiv 2605.24130 定理 1.3 给 $2\log n$，是 2026 年 5 月的预印本。
- **查重**：定向搜索没有找到解决该问题的论文。2605.24130 全文没有提路由；Florescu 等人（arXiv 2406.07252）只处理扩展图。提问已有两年多，投稿前要逐篇看引用 2303.02491 的论文。
- **成文建议**：以定理 1 为主，定理 2 作为同一方法的第二个应用。定理 2 的"短证书"不是卖点，最大流本来就有线性时间可验的证书。

## 复核

~~~bash
tools/run note_single_conductance/checks/test_curve_balance.py
tools/run note_single_conductance/checks/test_curve_balance_path.py
tools/run note_single_conductance/checks/test_curve_balance_fold.py
tools/run note_single_conductance/checks/test_curve_balance_ladder.py
~~~

`test_curve_balance_stability.py`、`test_curve_balance_group_error.py`、`test_curve_balance_ray.py` 和 `curve_balance_grid.py` 需要 NumPy，用 `PYFLAGS=-Bu tools/run ...` 运行。其中 `test_curve_balance_ray.py` 的记录含 $10^{-10}$ 量级的浮点值，换环境不能逐行复现。所有测试都在小图上，不验证存在性证明本身。
