# Route 2 阶段性简报（Stage R2-0 闭环 + Stage R2-1 Sprints 1–2）

**更新日期：** 2026-12-11  
**工作目录：** `/mnt/raid0/Jirong/icml/TCS_Network/route2/`（完全独立于第一条路线）  
**核心蓝图：** [00_ROUTE2_ROADMAP.md](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/00_ROUTE2_ROADMAP.md)（对齐 [ref/Route2_Roadmap.md](file:///mnt/raid0/Jirong/icml/TCS_Network/ref/Route2_Roadmap.md)）  
**最终目标：** 绕开 $\ell_1$-IPM 的 minimum-ratio cycle 动态数据结构，实现一般有向图精确最大流（**Goal 1:** $\tilde{O}(m)$；**Goal 2:** 经 DAG Projection 实现 $m^{1+o(1)}$）。

---

## 一、已完成基础（Stage R2-0：100% 闭环）

1. **外层归约全部 Lean 4 机器验证**（[R2_0_MTPO_Reduction.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs/R2_0_MTPO_Reduction.lean)、[R2_1_Wavefront_And_Poison_Barriers.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs/R2_1_Wavefront_And_Poison_Barriers.lean)）：
   - 共 **2 模块、11 条定理、0 `sorry`、0 警告**，纯标准公理 `[propext, Classical.choice, Quot.sound]`（可运行 `bash route2/lean_proofs/audit_route2.sh` 复核）。
   - 完整形式化了 **MTPO $\to$ $O(\alpha \log(\alpha m))$-近似最大流与确定性割证书（Lemmas 1–4）**、**向下取整 Flow Rounding 残差收敛（$R' \le (1-\frac{1}{2\beta})R$）**，以及 4 条 Stage R2-1 障碍定理。
2. **标准基准与舍入脚手架落地**（[benchmarks.py](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/benchmarks.py)）：
   - 覆盖 B1 (`G_zigzag`)、B2 (`Cascading`)、B3 (`Layered`/`Serial-Diamond`/`Creep`/`Exp-Leak`/`Sym-Nemesis`)、B4 (`Cyclic Residual`)、B5 (`Bipartite Mix`)，全指标记录（查询数、输出路径边数、扫描边数、Rescan 倍数、割/流比）。

---

## 二、Stage R2-1（固定稀疏 DAG 上的自诱导 MTPO）核心发现

我们实现并系统红队了 **10 类局部/单趟组合 MTPO 机制**，结果形成了清晰的对偶障碍地图：

| 机制类别 | 代表实现 | 表现最好的场景 | 被击穿的对抗 DAG 与结论 |
| :--- | :--- | :--- | :--- |
| **单跳标号分桶** | 加法 $\tau$ / 乘法 $(1+\varepsilon)$ | — | Lean 证 `single_hop_label_bucket_barrier`：强制 $\Omega(L/\alpha)=\tilde{\Omega}(\sqrt{n})$ 桶 |
| **多分桶 DFS 指针** | `ptr[u][b]` ($B$ 桶) | — | Lean 证 `budget_bucket_hop_decay_barrier`：每跳丢 1 桶，强制 $B\ge 2L$ |
| **静态稀疏 Shortcut** | 固定 DAG 可达性捷径 | 稠密图（Bernstein et al. 25） | Hesse / Bodwin–Hoppenworth 下界：$O(m)$ 边仍留直径 $\Omega(n^{1/4})$ |
| **懒惰精确后向 DP** | `M2_LazyExactDP` | `G_zigzag` | `B3_creep`（$K=10\to 80$）：Rescan `44 → 247`（精确 $\Theta(\sqrt{n})$） |
| **阈值 DFS / 相阻塞** | `M3A`, `M3B`, `M3B_2Dp`, `Sort`, `M3C` | `G_zigzag` / `Exp-Leak`（仅 `2–6` 相） | `Serial-Diamond`（$W=20\to 160$）：相数 `16 → 150`（**重前缀指针投毒** / Reason-3 剪枝） |
| **单趟拓扑波前 MWU** | `M4_Wave`（前推+回撤） | `Serial-Diamond`（精确 $\log_2 m$: `11→17` 轮） | `B3_serial_exp_leak`（$R=2\to 16$）：轮数 `25 → 117`（**串行块饥饿**，$\Omega(R\log m)$） |
| **双向容量共享波前** | `M4_BiDir`（反向容分+比例推） | `Serial-Diamond` & `Exp-Leak`（`9–17` 轮） | `B3_sym_nemesis`（$R=2\to 16$）：轮数 `26 → 85`（**对称入度稀释**，$\Omega(R\log m)$） |
| **零松弛 Dinic** | `M5_ZeroSlackBlock` | 等长层图 | 错位长度 $L, L+1, \dots, L+F-1$：$\Omega(F)=\Omega(\sqrt{n})$ 相 |

**核心结论：**
- **纯局部/单趟组合 MTPO 路线已基本排清**：DFS 家族缺全局前缀序（死于 `Serial-Diamond` 重前缀投毒），单趟波前家族缺全局多块瓶颈视野（死于串行陷阱饥饿），静态稀疏捷径受限于 $\Omega(n^{1/4})$ 直径下界。

---

## 三、下一步（Stage R2-1 Sprint 3）最尖锐的三个全局突破口

1. **全局多趟平衡 / 加权 Push-Relabel（Track 2A+2C）：** 在组合硬例 `Serial-Diamond + B3_sym_nemesis` 上检验多趟 Sinkhorn/迭代容量平衡或耦合机制，判定无线性系统预处理的组合 Push-Relabel 在稀疏 DAG 上的真实下界。
2. **有向 Cut-Matching / 递归稀疏割（Track 2B，直冲 Goal 2）：** 绕开逐条路径搜索，直接通过有向 cut-matching 或对偶球生长在 DAG 上输出低拥塞流或稀疏割。
3. **粗精度 $1/\mathrm{polylog}$ 有向 $\ell_p$ / Softmax 加速一阶法（Track 2D）：** 放弃 $(1+\varepsilon)$ 精度，实测 $p=\Theta(\log n)$ 盒约束 Mirror-Prox / PDHG 在长路径图上能否绕开 $\Omega(\sqrt{n})$ 条件数墙。

---

*完整技术记录：*
- [01_ROUTE1_AND_REF_RECAP.md](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/01_ROUTE1_AND_REF_RECAP.md)
- [02_R2_0_AND_R2_1_SPRINT1.md](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/02_R2_0_AND_R2_1_SPRINT1.md)
- [03_R2_1_SPRINT2_WAVEFRONT_AND_BARRIERS.md](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/03_R2_1_SPRINT2_WAVEFRONT_AND_BARRIERS.md)
