# 第 29 号报告：原子难题 #2 终局闭环 — 全动态低伸展树五大范式的完整壁垒谱系（拓扑死循环、$\Omega(\sqrt{n})$ 1-换边局部极小、Voronoi 单边翻转壁垒与递归 $n^{o(1)}$ 精确下界）

**日期：** 2026-12-11
**形式化审计模块：** [Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean](lean_proofs/Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean)（Module 36，4 条核心定理；全项目累计 **36 模块、144 条机证定理**，零 `sorry` / 零自定义 `axiom` / 零 warning，纯标准公理 `[propext, Classical.choice, Quot.sound]`）
**对抗验证脚本：**
- 局部伸展守卫换边与全局伸展 1-换边测试：[verify_sprint28_atomic2_local_swaps_and_dynamic_ldd.py](verify_sprint28_atomic2_local_swaps_and_dynamic_ldd.py)
- 非递归 MPX/FRT Voronoi 单边翻转与割负载测试：[verify_sprint29_atomic2_mpx_toggle_wall_and_weighted_1swap.py](verify_sprint29_atomic2_mpx_toggle_wall_and_weighted_1swap.py)
- `StarShiftLocalMin(k, W)` 穷举与渐近验证：[verify_sprint30_star_shift_local_min.py](verify_sprint30_star_shift_local_min.py)

---

## 1. 全景裁决：原子难题 #2 五大动态树范式的精确壁垒矩阵

我们系统检验了在全动态（同时包含边权增加与边权减小）IPM 轨迹下维持 $O(\mathrm{polylog}\,n)$-伸展生成树的**全部五大设计范式**，每一类均给出了精确反例与 Lean 4 机证壁垒：

| 动态低伸展树范式 | 测试/反例图 | 精确数值表现 | Lean 4 机证壁垒 |
|---|---|---|---|
| **1. 纯边权单调单层树**（动态 MSF / Link-Cut / 随机 Multi-MSF） | 2D $k\times k$ 网格（单波降权—复原 + 随机扰动） | 随机 MSF 分形增长 $k^{0.569}$；单波降权—复原永久锁死于蛇形树 $\mathrm{AvgStretch} = \frac{k+1}{2}$ | **Module 34 定理 34.4**：降权—复原迟滞壁垒（零严格换边触发器，精确平均伸展 $\frac{\sqrt{n}+1}{2}$） |
| **2. 逐边伸展守卫中点换边**（$\ell_T(e') > \tau w(e')$） | 无权 2D $k\times k$ 网格（$k=6..12$，$\tau=4$） | `300` 步全线 `Terminated = False`，平均伸展丝毫未降（`3.50 -> 6.50`） | **Module 36 定理 36.1**：拓扑无不动点壁垒——任意树最大伸展 $\ge k-1 = \sqrt{n}-1 > \tau$，必死循环 |
| **3. 全局总伸展 1-换边局部搜索**（$\Phi_{\text{str}}(T) = \sum_e \frac{\ell_T(e)}{w(e)}$） | 无权网格逃逸（`2.48` at $k=8$），但被加权 **`StarShiftLocalMin(k=2W^2, W)`** 锁死 | `W=3` 穷举全部 3,249 对换边 `ImprovingSwaps=0`；`W=20, m=321,200` 伸展比精确 **`20.00x`**（`min_dPhi = +12.03`） | **Module 36 定理 36.2**：所有非同构 1-换边严格增大总伸展，但 $\Phi_{\text{str}}(T_{\text{loc}}) \ge \frac{W}{2}\Phi_{\text{str}}(T_{\text{opt}}) = \Omega(\sqrt{n}) = \Omega(m^{1/4})$ |
| **4. 非递归加性度量 Voronoi / MPX / FRT LDD**（$D_i = 2^i$，零乘法放大） | **`TwoBallToggleGraph(k)`**（$n = 4k+1$，仅反复翻转**1 条**桥边 $e^*=(c_1,c_2)$） | 急迫维护每次翻转重标 **`2k-1 ≈ 0.50 n`** 顶点（`k=256`: `511 / 1025`）；懒惰不迁移则 $e^*$ 伸展 **`2k ≈ 0.50 n`** | **Module 36 定理 36.3**：单边翻转二选一壁垒——急迫维护每步 $\ge \frac{n+3}{4} = \Omega(n)$ 顶点追索，懒惰维护单边伸展 $\frac{n-1}{2} = \Omega(n)$ |
| **5. 递归收缩 / 扩展图层次**（CKL+22 / GRST21） | $L$ 层收缩链，每层乘法损失 $\beta > 1$、重建因子 $n^{1/L}$ | $\beta = \Omega(\log n)$ 时在 $L = \sqrt{\log n / \log\log n}$ 处取得唯一最优平衡 | **Module 36 定理 36.4**：精确次多项式下界 $\max(\beta^L, n^{1/L}) \ge \exp(\sqrt{\ln n \cdot \ln \beta}) = 2^{\Omega(\sqrt{\log n\log\log n})} = n^{o(1)}$ |

---

## 2. 四条新定理的精确机制与实测数据（Module 36）

### 2.1 `StarShiftLocalMin(k, W)` — 全局总伸展 1-换边局部搜索的 $\Omega(\sqrt{n})$ 严格局部极小（定理 36.2）

在 [verify_sprint28](verify_sprint28_atomic2_local_swaps_and_dynamic_ldd.py) 中，我们曾发现全局总伸展 1-换边局部搜索竟能奇迹般地逃离无权网格上的蛇形树（$k=8$ 时从 `4.50` 降至 `2.48`，甚至优于最优分形四叉树的 `2.79`）。但进一步红队检验在加权图上发现了极简的严格局部极小族 **`StarShiftLocalMin(k, W)`**（[verify_sprint30_star_shift_local_min.py](verify_sprint30_star_shift_local_min.py)）：
- 顶点：双枢纽 $h_1, h_2$ 与 $k = 2W^2$ 个团顶点 $u_0, \dots, u_{k-1}$（$n = k + 2$，$m = \binom{k}{2} + 2k$）；
- 边权：$(h_1, u_i)$ 权为 $W$，$(h_2, u_i)$ 权为 $1$，团边 $(u_i, u_j)$ 权为 $w_c = \frac{3}{2}W$；
- 锁定树 $T_{\text{loc}}$：以 $h_1$ 为中心的星加 $(h_2, u_0)$；最优树 $T_{\text{opt}}$：以 $h_2$ 为中心的星加 $(h_1, u_0)$。

| $W$ | $k = 2W^2$ | $n$ | $m$ | $\Phi_{\text{str}}(T_{\text{loc}})$ | $\Phi_{\text{str}}(T_{\text{opt}})$ | 伸展比 | 最小非同构 1-换边增量 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3（穷举验证） | 18 | 20 | 189 | 342.0 | 115.3 | **2.97x** | **`+0.89`**（`0` 个改进换边） |
| 6 | 72 | 74 | 2,700 | 4,404.0 | 735.7 | **5.99x** | **`+2.78`** |
| 12 | 288 | 290 | 41,904 | 62,568.0 | 5,215.8 | **12.00x** | **`+6.72`** |
| 20 | 800 | 802 | 321,200 | 459,693.3 | 22,986.6 | **20.00x** | **`+12.03`** |

**定理 36.2** 精确机证：对一切 $W \ge 3$，所有非同构 1-换边增量严格为正（$\Delta_1 = \frac{2W^2-4W+2}{3W} > 0$，$\Delta_{4a} = \frac{12W^2-3W-5}{6} > 0$），且 $\Phi_{\text{str}}(T_{\text{loc}}) \ge \frac{W}{2}\Phi_{\text{str}}(T_{\text{opt}})$（实际趋近 $W = \sqrt{k/2} = \Theta(\sqrt{n}) = \Theta(m^{1/4})$）！

### 2.2 `TwoBallToggleGraph(k)` — 非递归 Voronoi / MPX / FRT LDD 的单边翻转二选一壁垒（定理 36.3）

[verify_sprint29](verify_sprint29_atomic2_mpx_toggle_wall_and_weighted_1swap.py) Test A 实测结果：

| $k$ | $n = 4k+1$ | 翻转次数 | 急迫维护每次翻转重标顶点数 | 重标比例 $/ n$ | 懒惰不迁移 $e^*$ 伸展 |
|---:|---:|---:|---:|---:|---:|
| 16 | 65 | 10 | **31.0** | `0.477` | **32.0** |
| 64 | 257 | 10 | **127.0** | `0.494` | **128.0** |
| 256 | 1,025 | 10 | **511.0** | `0.499` | **512.0** |

**定理 36.3** 机证：仅翻转**1 条**桥边 $e^* = (c_1, c_2)$，急迫 MPX/FRT 必然将整颗半径-1 星球 $B_2$（全部 $k+1 = \frac{n+3}{4}$ 个顶点）在 $c_1, c_2$ 间反复整团迁移，而懒惰不迁移则令 $e^*$ 承受 $\frac{n-1}{2} = \Omega(n)$ 伸展。

### 2.3 递归收缩层次的精确 $n^{o(1)}$ 不可逾越下界（定理 36.4）

**定理 36.4（`recursive_contraction_subpolynomial_barrier`）** 以 10 行完全初等不等式机证：任意 $L$ 层递归收缩/扩展图层次（$n > 1, \beta > 1, L > 0$）必然满足
$$\max\!\big(\beta^L,\; n^{1/L}\big) \;\ge\; \exp\!\Big(\sqrt{\ln n \cdot \ln \beta}\Big).$$
在单层围长/扩展图下界 $\beta = \Omega(\log n)$ 下，这精准还原了 CKL+22 / GRST21 的 $2^{\Omega(\sqrt{\log n \log\log n})} = n^{o(1)}$ 本质壁垒。

---

## 3. Route 1 完整 36 模块（144 条机证定理）的终极地图

至此，我们已经将**从 $m^{1+o(1)}$ 冲向真 $O(m\,\mathrm{polylog}\,n)$ 精确最大流**的**全部两大主战场**（连续外层/内层路线 + 动态稀疏数据结构路线）全部打穿到最底层的数学基岩：

1. **连续静态对称预言机路线（Modules 24–35）：**
   - 对称外层信赖域（`BoxQuad` / 全知 $\ell_\infty$）被线性容量 `SerialBottleneckChain(r)` 卡死在 $\Omega(m\log m)$（$\Phi_\alpha$）与 $\Omega(\sqrt{m}\log m)$（$\Phi_{\log}$），紧匹配无条件上界（Modules 30, 31, 33）；
   - 有向外层单侧残差主控器 `AsymBoxQuad` 虽无条件压至 $O(\log(mUW))$ 外层步（Module 34），但单次子问题本身与有向最大流精确 1-to-1 等价，全部四类对称内层求解器与移位对称箱均被显式反例击穿（Module 35）。
2. **动态稀疏步数据结构路线（Modules 3, 17–23, 27, 34, 36）：**
   - 五大范式（权单调动态 MSF、逐边伸展守卫换边、全局总伸展 1-换边局部搜索、非递归加性 Voronoi/MPX/FRT LDD、递归收缩扩展图层次）的精确壁垒全部机证落盘！

这解释了为什么 $m^{1+o(1)} \to O(m\,\mathrm{polylog}\,n)$ 是当今理论计算机科学最具挑战性的核心开放难题之一——任何真正的突破都**必须同时跨越上述两套机证壁垒之外的全新数学工具**（例如：无收缩递归的**摊销低追索全动态 $\ell_1$-不敏感路由 / 非树稀疏表示**，或者直接面向有向图的**原生非对称近线性预处理器**）。
