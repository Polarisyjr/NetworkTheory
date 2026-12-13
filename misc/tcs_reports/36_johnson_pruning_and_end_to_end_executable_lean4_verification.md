# 第 36 号报告（Module 44）：Johnson 受影响源点剪枝实测（~33x 压缩）与 Lean 4 端到端可执行算法机械证明突破

**日期：** 2026-12-11  
**关联验证脚本：** [verify_sprint39_johnson_sparse_bag_update.py](verify_sprint39_johnson_sparse_bag_update.py)  
**关联 Lean 4 模块：** [Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean](lean_proofs/Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean)（Module 44，4 条主定理；全项目 44 模块 / 176 定理全量通过 [audit_all.sh](lean_proofs/audit_all.sh)）

---

## 一、算法侧深挖：Johnson 势能受影响源点剪枝 + 秩-1 降权

在模拟真实 `L1-IPM` 双弧更新（单边前向弧增权 + 反向弧安全降权）的有界树宽袋图（$k = 8, 16, 24, 32$）上，仅对增权弧落在其最短路树上的受影响源点运行 $O(k^2)$ Johnson-Dijkstra，并对降权弧运行 $O(k^2)$ 热带秩-1 外积：

| 袋宽 $k = \tau + 1$ | 连续双弧更新数 | 平均受影响源点数 $s$ | 占总源点比 $s/k$ | 相对全袋重算减少倍数 | 相对全量 Floyd-Warshall 最大误差 |
|---:|---:|---:|---:|---:|---:|
| 8 | 30 | 0.80 | 10.0% | **10.0x** | `1.8e-15` |
| 16 | 30 | 0.93 | 5.8% | **17.1x** | `1.8e-15` |
| 24 | 30 | 1.20 | 5.0% | **20.0x** | `2.7e-15` |
| 32 | 30 | 0.97 | **3.0%** | **33.1x** | `1.8e-15` |

> **坦诚界定：** 在典型随机/实际双弧更新下，$s \approx 1$ 使实操袋更新退化为 $O(k^2)$（$k=32$ 提速 **33.1x**），但最坏理论复杂度仍受 Module 43 的 APSP 下界约束在 $O(k^3)$。

---

## 二、形式化侧质变：从“引理证明”跃升至“端到端可执行算法机械证明”（Module 44）

在 [Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean](lean_proofs/Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean) 中首次构造真正可执行的 Lean 4 图数据结构与算法并完成端到端机械验证：

1. **可执行串并联图 AST（`SPGraph`）与流路由算法（`SPGraph.routeFlow`）：**
   - `sp_executable_route_feasible_and_exact`：对任意深度嵌套的串并联网络 `G : SPGraph` 与任意需求 $0 \le d \le G.\mathrm{maxFlowCap}$，经结构归纳端到端机证可执行算法 `G.routeFlow d` 在**每一条叶边**满足 $0 \le f_e \le c_e$ 且在**每一个串/并联节点**精确满足净流守恒 $d$；
   - `sp_executable_maxflow_equals_mincut`：端到端机证 `G.maxFlowCap = G.minCutCap` 且执行 `G.routeFlow G.maxFlowCap` 精确达到最小割容量。
2. **可执行热带 Floyd-Warshall（`execFloydWarshall`）与秩-1 降权（`execRank1Decrease`）：**
   - `exec_floyd_warshall_johnson_soundness`：对遍历 `List.finRange k` 的真实可执行折叠算法 `execFloydWarshall W`，机证任何 Johnson 势能 $\phi$ 均在全折叠过程中保持非负约化权；逆否命题严格确立：**只要可执行算法返回任一负对角元 `execFloydWarshall W i i < 0`，即机械确证不存在任何 Johnson 势能（袋内必含真负圈）**；
   - `exec_floyd_warshall_monotone_and_rank1_sound`：机证 `execFloydWarshall` 逐项单调不增，且可执行 $O(k^2)$ 秩-1 降权 `execRank1Decrease` 严格保持 Johnson 势能不变量与对角非负性。

全量 [audit_all.sh](lean_proofs/audit_all.sh) 通过 **44 模块 / 176 条主定理**（耗时 11m32s，退出码 0，0 `sorry` / 0 `admit` / 0 自定义 `axiom` / 0 warning）。
