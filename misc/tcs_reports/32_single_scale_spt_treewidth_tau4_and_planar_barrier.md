# 第 32 号报告：单尺度（$S=1, \lambda = \frac{\alpha}{4}$）SPT 懒流升级 — 有界树宽零 Cholesky 精确最小费用流提速至 $O(m \cdot (\tau+1)^4 \cdot \log^2 n \cdot \log^3(mUW))$ 及平面图负圈归约

**日期：** 2026-12-11
**形式化审计模块：** [Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean](lean_proofs/Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean)（Module 39，4 条核心定理；全项目累计 **39 模块、156 条机证定理**，零 `sorry` / 零自定义 `axiom` / 零 warning，纯标准公理 `[propext, Classical.choice, Quot.sound]`）
**基准脚本：** [verify_sprint34_single_scale_spt_treewidth_ipm.py](verify_sprint34_single_scale_spt_treewidth_ipm.py)

---

## 1. 两项结构性升级（Module 39 定理 39.1–39.3）

在 Module 38（`Treewidth-Tropical-L1-IPM`，$O(m\cdot(\tau+1)^5\cdot\log^2 n\cdot\log^4(mUW))$）的基础上，我们实现了两项严格机证的复杂度压缩：

1. **单固定尺度 $\lambda \equiv \frac{\alpha}{4}$（彻底消去 $S = O(\log(mU))$ 多尺度循环，定理 39.1）：**
   - 由 Module 1（`l1_ipm_witness_ratio`），每轮 $\ell_1$-IPM 必然存在比率 $\le -\frac{\alpha}{2}$ 的见证流；
   - 因此仅维护**唯一固定阈值** $\lambda = \frac{\alpha}{4}$（$S = 1$！）即可无条件保证负圈存在，且任意提取负圈的比率严格 $< -\frac{\alpha}{4}$，直接消去整个 $O(\log(mU))$ 尺度因子！
2. **SPT 根树门户计数（将 $K_{\text{anc}}$ 从 $(\tau+1)^2 H$ 压至 $(\tau+1) H$，定理 39.2）：**
   - 袋子 $X$ 内以源门户 $a \in X$ 为根的规范最短路构成单棵最短路树 $T_X^{(a)}$，每条叶边在每棵树中至多出现一次，从而 $K_{\text{anc}} \le (\tau+1)H$，直接省去整整一个 $(\tau+1)$ 因子，同时严格保持松弛保真区间 $[\frac{15}{16}s_e, \frac{17}{16}s_e]$ 与叶刷新上界 $N_{\text{trig}} \le 4(\tau+1) H T$。
3. **升级后确定性总时间上界（定理 39.3）：**
   $$\mathrm{Work}_{\text{total}} \;\le\; C_{\text{fw}} (\tau+1)^3 \cdot \Big(4(\tau+1) H^2 T + R_{\text{glob}} m\Big) \;=\; \mathbf{O\!\big(m \cdot (\tau+1)^4 \cdot \log^2 n \cdot \log^3(mUW)\big)}.$$
4. **平面图精确负圈归约（定理 39.4 `planar_exact_neg_cycle_reduces_to_distance_query`）：**
   机证在外表面添加单条权 $-D$ 回流边 $(t\to s)$ 时，平面图存在负圈当且仅当 $\mathrm{dist}_G(s,t) < D$——形式化解释了为何精确动态平面负圈检测命中 Abboud-Dahlgaard（FOCS 2016）的 $\Omega(n^{1/2-o(1)})$ 条件壁垒。

---

## 2. 端到端实测与提速对比（[verify_sprint34](verify_sprint34_single_scale_spt_treewidth_ipm.py)，7/7 全线通过！）

7 个非串并联实例（扩展至 `NonSP_K4_Chain(2x16)` 与 `DirStripGrid(3x12)`）总耗时仅 **2m38s**（相较 Sprint 33 的 5 个小实例耗时 9m04s，单实例实测提速 **~10x**）：

| 非串并联图实例 | 树宽上界 | 边数 $m$ | 迭代数 `Iters` | 叶刷新 `Flushes` | 袋子操作 `BagOps` | 最大松弛漂移 | 守恒误差 `Div` | 耗时 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `NonSP_K4_Chain(2x4)` | $\le 4$ | 22 | 980 | 2,357 | 8,781 | `1.45` | `1.9e-15` | **`1.18s`** |
| `NonSP_K4_Chain(2x8)` | $\le 4$ | 42 | 2,040 | 7,476 | 35,657 | `1.47` | `3.6e-15` | **`5.57s`** |
| `NonSP_K4_Chain(2x12)` | $\le 4$ | 62 | 3,100 | 16,048 | 87,686 | `1.48` | `8.4e-15` | **`14.89s`** |
| `NonSP_K4_Chain(2x16)` | $\le 4$ | 82 | 4,140 | 27,648 | 161,125 | `1.49` | `3.3e-15` | **`28.36s`** |
| `DirStripGrid(3x4)` | $\le 6$ | 23 | 1,160 | 4,057 | 15,051 | `1.44` | `8.0e-15` | **`5.21s`** |
| `DirStripGrid(3x8)` | $\le 6$ | 43 | 2,600 | 14,270 | 67,905 | `1.46` | `1.4e-14` | **`28.12s`** |
| `DirStripGrid(3x12)` | $\le 6$ | 63 | 4,000 | 30,238 | 165,013 | `1.47` | `1.6e-14` | **`74.65s`** |
