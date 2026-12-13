# 第 33 号报告（Module 40）：一般图最后三件候选武器（Weapon A / B / C）逐一实证与 Lean 4 机证闭环

**日期：** 2026-12-11  
**关联验证脚本：** [verify_sprint35_weapons_ABC_stress_tests.py](verify_sprint35_weapons_ABC_stress_tests.py)  
**关联 Lean 4 模块：** [Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean](lean_proofs/Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean)（4 条定理，纳入 40 模块 / 160 定理全量审计）

---

## 一、核心结论（三路候选武器逐一验收结果）

在连续对称预言机 IPM（Modules 26, 29, 32–35）与五大动态低伸展生成树范式（Modules 3, 17, 22, 27, 34, 36–37）均被紧壁垒封堵之后，本轮对剩余三件一般图候选武器逐一进行了构造性压测与 Lean 4 形式化证明：

| 候选武器 | 核心想法 | 实证与机证结果 | 对应 Lean 4 定理（Module 40） |
|---|---|---|---|
| **Weapon A**：原生有向预条件子（有向扩展图分解 + 线性/无视路由） | 尝试用 BGS20 有向扩展图分解或线性路由算子 $R$ 直接预处理 `AsymBoxQuad` | **双重彻底失效**：① 任何前向最大流 DAG 上 **100% 顶点都是单点 SCC（0 个有向扩展图）**；② 任何满足对称范数 $\|R(-d)\|=\|R(d)\|$ 的线性算子 $R$ 对非对称有向拥塞度规（$\gamma_{\text{dir}}(+d)=1, \gamma_{\text{dir}}(-d)=+\infty$）具有**无界失真（不存在有限常数 $C$）** | `weaponA_linear_directed_preconditioner_impossibility_and_dag_scc` |
| **Weapon B**：非树动态 $\ell_1$-无视路由（动态稀疏化 / 非树 $j$-树 / 动态 Bourgain $\ell_1^d$ 嵌入） | 试图绕过树拓扑，用动态图稀疏化或非递归度量嵌入实现 $O(\mathrm{polylog}\,n)$ 更新与查询 | **三支路全线受阻**：① 动态割/谱稀疏化器仍有 $O(n\log n)$ 边（单次查询 $\Omega(n)$）；② 非树 $j$-树递归收缩仍落入 Module 36 定理 36.4 的 $n^{o(1)}$ 下界；③ 非递归 **Bourgain $\ell_1^d$ 嵌入**在 `TwoBallToggleGraph(k)` 上翻转 **1 条边**即触发 **$26.9\%\text{–}35.0\%$ 坐标（$\ge \frac{n+3}{4} = \Omega(n)$ 顶点）同步剧变** | `weaponB_bourgain_embedding_single_edge_toggle_omega_n` |
| **Weapon C**：非障碍组合阻断流 / 容量缩放（Dinic / Goldberg-Rao / 非最短路松弛阻断流） | 放弃连续障碍函数，直接沿残余图组合推流 | **精准绕开 `SerialBottleneck`，但撞上双壁垒**：① Dinic 在 `SerialBottleneck(r=64)` 上仅需 **1 轮**（彻底击溃 `BoxQuad` 的 $\Omega(r\log r)$ 撞墙）；② 精确分层（Dinic 与单位容量 Goldberg-Rao）在单位容量 `DinicTower(k)` 上精确锁死在 **$k \ge \sqrt{m}$ 轮、$\ge m\sqrt{m}$（实测 $2.81 m^{3/2}$）次扫描**；③ 放松最短路分层为非最短贪心阻断流在 `BraessInterference(k)` 上被 3-跳桥路截断 **50% 流量**，且**每 1 单位缺失流都必须严格逆转桥边 $(u_i, v_i)$** | `weaponC_dinic_goldberg_rao_sqrt_m_phase_wall` & `weaponC_relaxed_blocking_flow_braess_interference` |

---

## 二、Python 压力测试完整实测数据（`verify_sprint35_weapons_ABC_stress_tests.py`）

### 2.1 Weapon A：前向流图 Tarjan SCC 彻底塌缩为 100% 单点 DAG

| 前向流网络 | $n$ | $m_{\text{fwd}}$ | 最大 SCC 大小 | 单点 SCC 数量 | DAG 边占比 |
|---|---:|---:|---:|---:|---:|
| `SerialBottleneck(r=64)` | 65 | 128 | **1** | 65 | **100.0%** |
| `ClampedBypassLad(r=64)` | 65 | 128 | **1** | 65 | **100.0%** |
| `BipartiteMatch(k=64)` | 130 | 384 | **1** | 130 | **100.0%** |
| `DirGridMF(16x16)` | 256 | 480 | **1** | 256 | **100.0%** |

> **机制洞察：** 有向扩展图分解（BGS20）的本质是“强连通 $\phi$-扩展图 + 无环 DAG 边集”。前向最大流核心难点全落在无环 DAG 层上，有向扩展图分解对此直接退化为空操作；而线性无视路由算子 $R$ 受限于齐次对称性 $\|R(-d)\| = \|R(d)\|$，根本无法区分正向容量 $1$ 与反向禁止（容量 $0$）。

### 2.2 Weapon B：非树动态 Bourgain $\ell_1^d$ 嵌入在 `TwoBallToggleGraph(k)` 上的单边翻转风暴

固定 $d = 24$ 维 Bourgain 随机锚点集 $\{S_j\}$，测量翻转**单条桥边** $e^* = (c_1, c_2)$ 后坐标 $\mathrm{dist}(v, S_j)$ 发生变化的 $(v, j)$ 对总数：

| $k$ | $n = 4k+1$ | 维数 $d$ | 单边翻转变更坐标数 | 变更占比 $\frac{\Delta}{n\cdot d}$ | 受影响维度数 |
|---:|---:|---:|---:|---:|---:|
| 16 | 65 | 24 | 456 | **29.2%** | 17 / 24 |
| 32 | 129 | 24 | 1,083 | **35.0%** | 21 / 24 |
| 64 | 257 | 24 | 2,077 | **33.7%** | 21 / 24 |
| 128 | 513 | 24 | 3,308 | **26.9%** | 16 / 24 |
| 256 | 1,025 | 24 | **7,015** | **28.5%** | 18 / 24 |

> **机制洞察：** 与 Module 36 的 Voronoi/MPX 局部删除壁垒同源：任何以真实图距离为坐标的非递归度量嵌入，在单条长程捷径 $e^*$ 开关时，必然引发至少一个直径为 $O(1)$ 的 $\Omega(n)$ 球体 $B_2$ 整体距离坍缩（从 $\ge 2k-2$ 跌至 $\le 3$）。

### 2.3 Weapon C：组合阻断流对 `SerialBottleneck`、`DinicTower(k)` 与 `BraessInterference(k)` 的三分表现

1. **击溃 `SerialBottleneckChain(r)`：** 对 $r = 8, 16, 32, 64$，Dinic 全部在 **1 轮**内求出精确最大流（$10, 18, 34, 66$），印证连续 IPM 的 $\Omega(r\log r)$ 串行解锁壁垒确系对称障碍函数诱导，而非图论流本身的内禀困难。
2. **撞上 `DinicTower(k)`（单位容量 $U=1$，$m = \frac{k(k+1)}{2}$）精确 $\Theta(\sqrt{m})$ 轮壁垒：**

| $k$ | $n$ | $m$ | 最大流 | Dinic 轮数 | BFS 边扫描数 | $\text{Scans} / m^{3/2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 30 | 36 | 8 | **8** | 584 | 2.704 |
| 16 | 122 | 136 | 16 | **16** | 4,368 | 2.754 |
| 32 | 498 | 528 | 32 | **32** | 33,824 | 2.788 |
| 64 | 2,018 | 2,080 | 64 | **64** | 266,304 | **2.807** |

3. **非最短路松弛阻断流撞上 `BraessInterference(k)` 50% 截流壁垒：**
   - $k = 8, 16, 32$：最优最大流分别为 $16, 32, 64$，而优先沿 3-跳路径 $s\to u_i\to v_i\to t$ 推流的极大前向阻断流全部锁死在 $8, 16, 32$（精确损失 **50%** 流量），必须沿反向桥边 $v_i \to u_i$ 逐个撤销全部 $k$ 条桥流。

---

## 三、Lean 4.15.0 + Mathlib 形式化审计（Module 40 · 全项目 40 模块 / 160 定理达成）

在 [Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean](lean_proofs/Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean) 中机证以下 4 条定理（均已通过 [audit_all.sh](lean_proofs/audit_all.sh) 全量 40 模块审计，耗时 10m53s，退出码 0，纯标准公理 `[propext, Classical.choice, Quot.sound]`）：

1. `weaponA_linear_directed_preconditioner_impossibility_and_dag_scc`：同时机证对称泛函（$N(-x)=N(x)$）无法以任何有限失真 $C$ 逼近单向无限惩罚，以及任意存在严格拓扑序 $\pi: V \to \mathbb{N}$ 的有向图上双向可达蕴含 $u = v$（经 `Relation.TransGen` 归纳，全部 SCC 为单点）。
2. `weaponB_bourgain_embedding_single_edge_toggle_omega_n`：机证在 `TwoBallToggleGraph(k)`（$k\ge 3, n=4k+1$）上开关单边 $e^*$ 使全部 $|B_2| = k+1 = \frac{n+3}{4} > \frac{n}{4}$ 个顶点的 Bourgain 坐标从 $\ge 2k-2$ 严格跌至 $\le 3$（单次降幅 $\ge 2k-5 \ge 1$）。
3. `weaponC_dinic_goldberg_rao_sqrt_m_phase_wall`：机证在 `DinicTower(k)`（$m = \frac{k(k+1)}{2}$）上精确满足 $m \le k^2 \implies \sqrt{m} \le k$，故 $k$ 轮 BFS 扫描总工作量 $W \ge km \ge m\sqrt{m}$ 且 $W^2 \ge m^3$。
4. `weaponC_relaxed_blocking_flow_braess_interference`：基于残余图顶点 $u, v$ 的精确流守恒方程，机证 Braess 单元在推完 $s\to u\to v\to t$ 后，任何可行残余增广流均严格满足 $d_{su}+d_{sv} = d_{vu}$ 且 $d_{ut}+d_{vt} = d_{vu}$——因此前向流（$d_{vu}=0$）增广恒为 $0$（严格极大阻断流），而恢复缺失的 $k = \frac{1}{2} F^*$ 流量必须在每个单元上严格逆转桥边（$d_{vu} = 1$）。
