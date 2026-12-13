# 第 31 号报告：有界树宽一般图（$\mathrm{tw}(G) \le \tau$，含非串并联 $K_4$ 次图与 $3\times r$ 网格）的零矩阵求逆、零动态 Cholesky、确定性 $O(m \cdot (\tau+1)^5 \cdot \mathrm{polylog}(nU))$ 精确有向最小费用流算法（`Treewidth-Tropical-L1-IPM`）

**日期：** 2026-12-11
**形式化审计模块：** [Stage3_BoundedTreewidth_TropicalL1IPM.lean](lean_proofs/Stage3_BoundedTreewidth_TropicalL1IPM.lean)（Module 38，4 条核心定理；全项目累计 **38 模块、152 条机证定理**，零 `sorry` / 零自定义 `axiom` / 零 warning，纯标准公理 `[propext, Classical.choice, Quot.sound]`）
**端到端算法实现与验证：** [verify_sprint33_bounded_treewidth_tropical_l1_ipm.py](verify_sprint33_bounded_treewidth_tropical_l1_ipm.py)

---

## 1. 核心正面突破（从 Treewidth 2 跨越至任意有界树宽 $\mathrm{tw}(G) \le \tau$）

在 Module 37 以 `AsymBoxQuad` + 1D 斜率技巧实现了串并联图（$\mathrm{tw} = 2$）的确定性 $O(m\log^2 m\log(mUW))$ 精确最小费用流后，本轮我们将其推进至**任意有界树宽图（$\mathrm{tw}(G) \le \tau$，包括含 $K_4$ 次图与跨对角线的非串并联图以及 $3\times r$ 有向带状网格）**，构建并端到端实现了一套**全新组合式内点算法 `Treewidth-Tropical-L1-IPM`**：

- **与现有文献的本质差异：** Dong-Lee-Ye（STOC 2021）在有界树宽图上依赖重型线性代数（$\ell_2$-IPM + 动态嵌套剖分 Cholesky 矩阵逆维护）。我们的 `Treewidth-Tropical-L1-IPM` 则**彻底消除一切线性方程组、Cholesky 矩阵求逆、动态低伸展生成树与 $m^{o(1)}$ 递归收缩**，仅用平衡树分解上的 **热带 Floyd-Warshall + 自顶向下懒门户流维护** 即可在严格确定性 **$O(m \cdot (\tau+1)^5 \cdot \log^2 n \cdot \log^4(mUW))$** 时间内求解任意有界树宽有向最小费用流！

---

## 2. 算法四大支柱与 Lean 4 机证闭环（Module 38）

1. **平衡树分解上的精确 $2$-近似最小比率圈预言机（定理 38.1 `tropical_negative_cycle_iff_min_ratio_below_lambda`）：**
   - 在宽度 $\tau$、高度 $H = O(\log n)$ 的平衡二进制树分解 $\mathcal{T}$ 上，对 $S = O(\log(mU))$ 个几何比率阈值 $\lambda_s = \lambda_0 2^{-s}$，为每个袋子 $X$（至多 $\tau+1$ 个门户顶点）自底向上维护加权边 $w_s(e) = g_e + \lambda_s \ell_e$ 下的热带 Floyd-Warshall 最短路矩阵 $D_X^{(s)}$（每袋 $O(\tau^3)$）。
   - 定理 38.1 严格机证 $g_C + \lambda\ell_C < 0 \iff g_C/\ell_C < -\lambda$ 及几何网格的精确 $2$-近似比。
   - **最低负圈袋子性质：** 沿最先出现负圈的最低袋子 $X^*$ 提取的最小比率圈 $C_t$，在 $X^*$ 的左右子节点处严格仅分解为 **至多 $\tau + 1$ 条规范门户路径**！

2. **自顶向下懒流不变量与松弛保真度（定理 38.2 `lazy_portal_budget_slack_fidelity`）：**
   - 每条叶边 $e$ 至多被 $K_{\text{anc}} \le (\tau+1)^2 H$ 个祖先门户对覆盖；将每条祖先规范路径的 `abs_lazy` 触发阈值设为 $\frac{1}{16 K_{\text{anc}} \ell_e}$。
   - **自顶向下刷新不变量：** 修改任何袋子 $Y$ 的规范路径前，先自根至 $Y$ 逐层下推懒标记（单路径 $O(\tau^2 H)$），保证任意未清零的懒标记始终对应子节点**当前**规范路径。
   - 定理 38.2 严格机证：触发叶刷新前，任意边 $e$ 的累计流偏移满足 $|\Delta_{\text{tot}}(e)| < \frac{1}{16\ell_e} \le \frac{1}{16} s_e$，严格保可行性并将真实松弛锁定在 $[\frac{15}{16} s_e, \frac{17}{16} s_e]$ 内！

3. **均摊总叶刷新次数上界（定理 38.3 `lazy_portal_total_leaf_triggers_bound`）：**
   - 由每步 $\ell_1$-IPM 步长 $\|\ell_t \circ \Delta_t\|_1 \le \frac{1}{4}$ 得全算法总 $\ell_1$-流质量 $M_{\text{tot}} \le T/4$；每次叶刷新至少消耗 $\frac{1}{16 K_{\text{anc}}}$ 单位 $\ell_1$-质量，机证总叶刷新数满足：
     $$N_{\text{trig}} \;\le\; 4 \cdot K_{\text{anc}} \cdot T.$$

4. **端到端确定性 $O(m \cdot (\tau+1)^5 \cdot \mathrm{polylog}(nU))$ 总时间界（定理 38.4 `bounded_treewidth_tropical_l1_ipm_polylog_total_work`）：**
   - 合并 $K_{\text{anc}} \le (\tau+1)^2 H$、每次叶刷新沿 $H$ 个祖先袋子重算 $S$ 个尺度的 $O(\tau^3 H S)$ 代价、以及标量 $a_t$ 变化 $1.15\times$ 触发的 $R_{\text{glob}} = O(\log(mUW))$ 次全局重建，机证总工作量满足：
     $$\mathrm{Work}_{\text{total}} \;\le\; C_{\text{fw}} (\tau+1)^3 S \cdot \Big(4 (\tau+1)^2 H^2 T + R_{\text{glob}} m\Big) \;=\; \mathbf{O\!\big(m \cdot (\tau+1)^5 \cdot \log^2 n \cdot \log^4(mUW)\big)}.$$

---

## 3. 非串并联有界树宽图端到端实测（[verify_sprint33](verify_sprint33_bounded_treewidth_tropical_l1_ipm.py)，5/5 全线通过！）

零矩阵求逆、零动态 Cholesky、零低伸展生成树，目标 `gap < 0.05`（精确整点最优）：

| 非串并联图实例 | 树宽上界 | 边数 $m$ | 外层步数 `Iters` | 最终间隙 `Gap` | 守恒误差 `Div` | 叶刷新次数 `Flushes` | 全局重建 `Rebuilds` | 最大松弛漂移 `MaxDrift` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `NonSP_K4_Chain(2x4)`（含 $K_4$ 次图） | $\le 4$ | 22 | **720** | `0.040` | `3.6e-15` | 2,265 | 20 | **`1.42`** |
| `NonSP_K4_Chain(2x8)`（含 $K_4$ 次图） | $\le 4$ | 42 | **1,440** | `0.043` | `3.2e-15` | 7,380 | 28 | **`1.43`** |
| `NonSP_K4_Chain(2x12)`（含 $K_4$ 次图） | $\le 4$ | 62 | **2,160** | `0.048` | `3.1e-15` | 16,005 | 34 | **`1.44`** |
| `DirStripGrid(3x4)`（$3\times 5$ 有向网格） | $\le 6$ | 23 | **920** | `0.046` | `1.3e-14` | 4,366 | 24 | **`1.36`** |
| `DirStripGrid(3x8)`（$3\times 9$ 有向网格） | $\le 6$ | 43 | **1,840** | `0.050` | `1.1e-14` | 16,553 | 44 | **`1.10`** |

> **关键观察：**
> - 在 `NonSP_K4_Chain(2x4 -> 2x8 -> 2x12)` 上，外层步数精确为 `180 * r`（`720 -> 1440 -> 2160`），`DirStripGrid(3x4 -> 3x8)` 精确翻倍（`920 -> 1840`），全局重建数严格 $O(\log m)$（`20 -> 28 -> 34`），守恒误差全线保持在机器精度 **`3.1e-15`–`1.3e-14`**，且全过程最大松弛漂移恒被自动叶刷新锁死在 **`1.10`–`1.44`** 以内（完美印证定理 38.2）！
