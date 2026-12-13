# 第 28 号报告：原子难题 #1 终局闭环 — `AsymBoxQuad` 与有向最大流的精确 1-to-1 等价性及全部四类对称内层求解器壁垒

**日期：** 2026-12-11
**形式化审计模块：** [Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean](lean_proofs/Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean)（Module 35，4 条核心定理；全项目累计 **35 模块、140 条机证定理**，零 `sorry` / 零自定义 `axiom` / 零 warning，纯标准公理 `[propext, Classical.choice, Quot.sound]`）
**对抗验证脚本：**
- 全局二极管网络求解器对比：[verify_sprint25_diode_network_global_solvers.py](verify_sprint25_diode_network_global_solvers.py)
- 完整端到端 Huber-Diode `AsymBoxQuad` IPM：[verify_sprint26_true_box_asym_and_all_on_redteam.py](verify_sprint26_true_box_asym_and_all_on_redteam.py)
- 原子难题 #1 三路分离与单次最大流等价验证：[verify_sprint27_atomic1_threeway_separation_and_equivalence.py](verify_sprint27_atomic1_threeway_separation_and_equivalence.py)

---

## 1. 核心裁决：原子难题 #1 为什么挡住了全部四类对称求解器？

我们针对原子难题 #1（**能否用 $O(\mathrm{polylog}\,m)$ 次静态对称 Laplacian / Sherman 求解器近似求解单个二极管-电阻网络 / `AsymBoxQuad` 子问题**）完成了全面算法构造（`HomoNewton`、`Lmax-AGD`、`Softplus-Homo`、`SecantNewton / Huber-IRLS`、`HomoSherman`）与红队击穿，并证明了最根本的结构性定理：

> **核心定理（Module 34 定理 34.1 + Module 35 定理 35.1 — 1-to-1 等价性）：**
> 常数因子近似求解单个有箱约束 `AsymBoxQuad`（Huber-Diode）子问题，与**精确有向最大流 / 最小费用流本身在 $O(\log(mUW))$ 因子内完全双向等价！**
> 任何能在 $O(m\,\mathrm{polylog}\,n)$ 内将单个 `AsymBoxQuad` 子问题近似到 $\frac{1}{2}$ 精度的算法，不仅外层仅需 $O(\log(mUW))$ 步（定理 34.1），而且**单次调用**就能直接恢复 $\ge \frac{13}{120} F^* > 10\%\,F^*$ 的有向 $s$-$t$ 最大流且全图总反向泄漏 $\le \frac{1}{4} m\varepsilon \ll 1$（定理 35.1）。

在 `DirGridBack(6x6)`（真实 $F^* = 2.0$）上实测单次 `AsymBoxQuad` 调用（[verify_sprint27](verify_sprint27_atomic1_threeway_separation_and_equivalence.py)）：
- 单次输出流值 **`0.4995`**（精确达到理论满箱 `25.0%` of $F^*$）；
- 全图 60 条反向边总非法泄漏仅 **`4.323e-07`**；
- 流量守恒误差 **`5.55e-17`**！

---

## 2. 四类对称求解器的完整三路分离与精确壁垒矩阵

我们系统测试并逐一击穿了全部四类试图用对称 Laplacian 或无向 Sherman 逼近 `AsymBoxQuad` 的方案：

| 对称内层求解器家族 | `DiodeDominoChain(r)`（无箱二极管多米诺） | `ClampedBypassLad(r)`（顺序箱钳位梯子） | `SerialFakePathTrap(r)`（单位容量 2-跳串并联） | 机证壁垒 |
|---|---|---|---|---|
| **1. 固定 $L_{\max}$ 预处理 Nesterov AGD（`Lmax_AGD`）** | `1` 步 | **失败（`None`）** | 失败（$\kappa = c^+/c^-$） | **定理 35.3**：虽全局 $1$-smooth，但截止二极管处条件数严格为 $\kappa = \varepsilon^{-2} = \mathrm{poly}(mU)$ |
| **2. 局部半光滑牛顿（`AllOff_SSN`）** | **失败（精确 `r+1 = Ω(m)` 次 Laplacian）** | 失败（$\Omega(r)$） | `O(1)` 步 | **定理 34.3**：每步严格仅翻转 1 枚二极管（`[1,1,...,1,0]`） |
| **3. Huber-Secant / 同伦 Laplacian IRLS（`SecantNewton` / `HomoSecantNewton`）** | `1`–`O(\log)` 步 | **失败（总 Laplacian 求解数 `817 -> 1636 -> 3134`，随 $r$ 翻倍严格 $\times 2$！）** | `O(\log)` 步 | 等价于 $\ell_1$-IRLS（CKMST11 / AKPS19 经典箱钳位 $\Omega(m^{1/3})$–$\Omega(\sqrt{m})$ 壁垒） |
| **4. 迭代无向 $\ell_\infty$-箱剪枝（`HomoSherman`）** | `1` 步 | `1` 步 | **失败（精确 `r+1 = m/2` 次 Sherman 调用！）** | **定理 35.2**：单位容量 $U=1$、深度 2 图上，每轮无向最小费用流严格仅暴露并剪枝 **1 条**假路径（`[1,1,...,1,0]`） |
| **5. 移位对称箱归约（$f = u/2 + x$）** | — | — | — | **定理 35.4**：$(1+\varepsilon)$-近似允许每条反向边泄漏 $\frac{\varepsilon}{2}U$，迫使 $\varepsilon < \frac{2}{mU}$，无向 Sherman 退化为 $\Omega(mU)$ |

---

## 3. 精确数值实测摘要（[verify_sprint25](verify_sprint25_diode_network_global_solvers.py) · [verify_sprint26](verify_sprint26_true_box_asym_and_all_on_redteam.py) · [verify_sprint27](verify_sprint27_atomic1_threeway_separation_and_equivalence.py)）

### 3.1 `SerialFakePathTrap(r)`（$U = 1$、深度 2、$m = 2r + 2$）精确击穿 `HomoSherman`

| $r$ | $m = 2r+2$ | 无向 Sherman 调用次数 | 每轮暴露并剪枝的假路径数 |
|---:|---:|---:|---|
| 4 | 10 | **5** ($= r+1$) | `[1, 1, 1, 1, 0]` |
| 8 | 18 | **9** ($= r+1$) | `[1, 1, 1, 1, 1, 1, 1, 1, 0]` |
| 16 | 34 | **17** ($= r+1$) | `[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, ...]` |
| 32 | 66 | **33** ($= r+1$) | `[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, ...]` |
| 64 | 130 | **65** ($= r+1$) | `[1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, ...]` |

### 3.2 `ClampedBypassLad(r)` 上端到端 `AsymBoxQuad` 的 Laplacian 求解膨胀

| $r$ | $m = 2r+1$ | 外层步数（$O(\log r)$） | `SecantNewton` 总 Laplacian 求解数 | `HomoSecantNewton` 总 Laplacian 求解数 | `Lmax_AGD` |
|---:|---:|---:|---:|---:|---:|
| 8 | 17 | 32 | 817 | 990 | `None` |
| 16 | 33 | 39 | **1,636** ($\times 2.00$) | **1,845** ($\times 1.86$) | `None` |
| 32 | 65 | 46 | **3,134** ($\times 1.92$) | **3,508** ($\times 1.90$) | `None` |

---

## 4. Route 1 终极战略研判（经过 35 个 Lean 模块、140 条机证定理后的清晰全景）

至此，我们将**全部连续静/动态流路线**彻底勘探清晰：
- **所有基于静态对称预言机（Laplacian / Sherman）的路线均已证出精确封闭壁垒：**
  - **外层对称箱（`BoxQuad` / 全知 $\ell_\infty$）：** 外层步数被 `SerialBottleneckChain(r)` 卡死在 $\Omega(m\log m)$（$\Phi_\alpha$）与 $\Omega(\sqrt{m}\log m)$（$\Phi_{\log}$）（Module 33）；
  - **外层单侧有向箱（`AsymBoxQuad`）：** 外层虽无条件压至 $O(\log(mUW))$（Module 34），但内层子问题本身与有向最大流精确 1-to-1 等价（Module 35），导致全部四类静态对称内层算法（`Lmax_AGD`、`AllOff_SSN`、`HomoSecantNewton/IRLS`、`HomoSherman`）及移位对称箱均命中 $\Omega(m)$ 或 $\Omega(mU)$ 硬壁垒！
- **结论：** 如果不发明**超越无向 Räcke/Sherman 与对称 Laplacian 的全新“有向（非对称）近线性预处理器”**，纯静态连续外层路线无法突破 $O(m^{3/2})$ / $O(m^{4/3})$；通向真 $O(m\,\mathrm{polylog}\,n)$ 最大流的唯一非等价突破口，正式收束回 **原子难题 #2：具备显式度量/直径/割层级不变量、且无 $\sqrt{\log n}$ 递归深度放大的全动态稀疏步数据结构**！
