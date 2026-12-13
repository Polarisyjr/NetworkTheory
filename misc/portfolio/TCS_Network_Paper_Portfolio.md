# TCS_Network / `route1_polylog` 独立研究成果与论文故事全景清单

> **整理时间**：2026-12-13 21:49 UTC  
> **核心原则**：不必死盯着“攻破一般图 $O(m\,\mathrm{polylog}\,n)$ 最大流”或单一会议。把已经证出的核心定理放回其真正所属的学科语境（凸优化、谱图论、容错数据结构、数值线性代数、形式化验证），有实质贡献就先审计固化、挂 arXiv 占坑，再按最契合的会议/期刊分流投稿。

---

## 一、全局总览矩阵（共 8 条独立故事线 + 1 条留档观察）

| 编号 | 故事线（跳出最大流后的定位） | 当前状态 | 贡献类型 | 建议优先级 | 建议投稿 / arXiv 策略 |
| :---: | :--- | :--- | :--- | :---: | :--- |
| **P1** | **盒约束可缩放有符号 SDD 二次规划的真近线性算法** (`sdd_boxqp_audit`) | 🟢 **已过独立红队审计 + 5 组对抗测试 + Lean 核心** | 硬算法 + 凸优化理论 | **T1（立即可投）** | **ICML 2027** (1/22) 或 **FOCS 2027** (4月) / 先挂 **arXiv** (`cs.DS` + `math.OC`) |
| **P2** | **首个 Lean 4 端到端机器验证的 $m\exp(O(\sqrt{\log m\log\log m}))$ 有向最大流** (`verified_maxflow`) | 🟢 **已过独立验证：154 模块 / 672 零 `sorry` 定理 + 30/30 Python 对抗** | 形式化验证 + 图算法 | **T1（立即可投）** | **ITP 2027** (2/15) 或 **POPL / CPP** / 先挂 **arXiv** (`cs.LO` + `cs.DS`) |
| **P3** | **拉普拉斯逆的逐行稀疏因子、抗自适应显式终端 Schur 补图、黑盒逆乘法恢复图** (`p3_resolvent_audit` ← `curve_resolvent_frame` + `curve_hidden_graph` + `curve_terminal_graph` + `curve_hidden_matvec`) | 🟢 **已过独立红队审计（10 处缝隙 0 致命漏洞，3 处小修/加速）+ 4/4 对抗验证全过 + 7 个白捡强推论** | 谱图论基础原语（三连定理 + 7 推论） | **T1（立即可成稿！）** | **FOCS 2027** (4月) / **SODA 2028** / **SPAA 2027** (1/29)；整理完 3 处小修即挂 **arXiv** (`cs.DS`) 占坑 |
| **P4** | **Block-OrderShare：严格强于精确 1D 线搜索的多尺度割分摊优化器** (`flow_order_share` + `flow_order_bench`) | 🟡 **C++17 MVP 已跑赢 Clarabel/OSQP/L-BFGS-B；需补更大规模实验** | 实用优化器 + 理论保证 | **T1（应用主力）** | **ICML 2027** (1/22) 或 **NeurIPS 2027** (5月) / **Math. Prog. Comp.** + 开源代码 + **arXiv** (`math.OC`) |
| **P5** | **$k$-边容错 / 敏感度低伸展生成树预言机（最优 Recourse $\le k$）** (`curve_tree_repair`) | 🟡 **20:25 成型，320 组 3D 网格核对；待红队审计 & 查重** | 容错图数据结构 | **T1–T2（值得立刻审计）** | **ICALP 2027** (2/10) / **FOCS 2027** (4月) / **SODA 2028** / **arXiv** (`cs.DS`) |
| **P6** | **一般线性规划的超短静态权中心路径与低切换同伦理论** (`curve_balance_*` + `random_curve` + `curve_online`) | 🟡 **草稿齐全，待严格复核一般 LP 表述** | 优化/内点法结构理论 | **T2（纯理论优雅稿）** | **COLT 2027** (1/29) / **SOSA 2028** / **ESA Track S** (4月底) / **Math. Prog. / SIOPT** / 先挂 **arXiv** (`math.OC`) |
| **P7** | **分层低秩压缩（$\mathcal{H}$-Matrix）的信息论下界与能量抽样分离** (`curve_far_ports` + `curve_far_sample` + `curve_far_ground`) | 🟡 **反例与正向均已小图核验；待独立复核** | 数值线性代数 / 谱图论分离 | **T2（数值线代/算法专场）** | **ICALP 2027** (2/10) / **ESA 2027** (4月底) / **SIMAX** / **arXiv** (`cs.DS` + `math.NA`) |
| **P8** | **一般图短环分解 $\iff$ 纯随机图短环打包 $\iff$ 1-bit 弱预测的双向归约** (`curve_bridge` + `curve_bridge_reverse` + `curve_one_bit`) | 🟡 **归约完整，待独立复核（建议剥离人为探针下界）** | 谱图论等价归约 | **T2–T3（极简占坑稿）** | **arXiv 短文占坑** (`cs.DS` + `math.CO`)，可选投 **ICALP** (2/10) / **RANDOM** (5月初) / **SOSA** |
| **—** | 小边界分解树上的近线性最大流 (`curve_separator`) | ⚪ 已验证框架自洽，但与有界树宽已有文献重合度高 | 内部验证引理 | **不单发** | 留作内部技术报告即可 |

---

## 二、2027 年初（1–5 月）关键截稿日历速查

* **2027-01-14 / 01-22**：**ICML 2027**（摘要 / 全文，AoE）→ **P1、P4**（可选 P6）
* **2027-01-22 / 01-29**：**SPAA 2027 Cycle 2**（摘要 / 全文，AoE）→ **P3**（并行 SpMV 预条件视角）
* **2027-01-29**：**COLT 2027**（全文，AoE）→ **P6**（纯理论 LP/IPM）或 **P1**
* **2027-02-08 / 02-15**：**ITP 2027**（摘要 / 全文，AoE）→ **P2**（Lean 4 形式化验证最大流）
* **2027-02-10**：**ICALP 2027 Track A**（全文，AoE）→ **P5、P7、P8（纯归约版）、P6**
* **2027-04 上旬** *(预计)*：**FOCS 2027** → **P3、P5**（或 P1）
* **2027-04 下旬** *(预计)*：**ESA 2027**（含 Track A/E/S）→ **P7、P6 (Track S)、P5、P4 (Track E)**
* **2027-05 上旬** *(预计)*：**APPROX/RANDOM 2027** & **NeurIPS 2027** → **P8 (RANDOM)、P4/P3/P6 (NeurIPS)**
* **常年无截稿日**：**arXiv**（优先占坑建立优先权）+ 顶刊 **Math. Prog. / SIOPT / SIMAX / TALG**

---

## 三、逐条深度拆解：主要贡献、可扩故事与投稿策略

### P1. 盒约束可缩放有符号 SDD 二次规划的真近线性算法
* **核心文件**：
  * 独立审计与蓝图：`TCS_Network/sdd_boxqp_audit/{AUDIT_REPORT.md, ICML_PAPER_BLUEPRINT.md, SDDBoxQP_Core.lean, sdd_boxqp_solver.py, run_redteam_audit.py}`
  * 原始推导：`route1_polylog/{barrier_batch.md, barrier_reduce.md, barrier_screen.md, barrier_lift.md, barrier_primal.md}`
* **主要贡献**：
  * 对任意 $k$ 变量、$m_0$ 稀疏的**可缩放有符号 SDD 矩阵** $Q_0$（允许正负混合非对角元与奇异分量）及任意盒约束 $x\in[l,u]$，给出在 $\widetilde{O}((k+m_0)\,\mathrm{poly}(\log k,\log(1/\varepsilon),\log\kappa_{\mathrm{in}}))$ 算术操作内达到 $\varepsilon$-加性精度的求解算法。
  * **彻底消除了三类传统瓶颈**：无 $m^{o(1)}$ 亚多项式因子（优于基于 `CKLPGS22` 参数最小割的归约）、无 $\sqrt{k}$ 外层 IPM 因子、无 $\sqrt{\kappa}$ 一阶条件数因子。
  * 7 处高风险数学缝隙已通过独立红队审查，5 组对抗实验（含 $10^8$ 权比、非对称双覆盖 `ApproxSchur` 噪声）全过。
* **可扩故事**：
  * **不要只讲“网络流里的局部消元子步骤”**！拔高为：**Near-Linear Time for Box-Constrained Signed-SDD Quadratic Programming, Symmetric M-Matrix LCPs, and Discrete Obstacle Problems**。
  * 直接对接三大下游场景：① 对称 M-矩阵 / 有符号 SDD 线性互补问题（LCP）；② 任意图与网格上的离散障碍/接触力学问题（Discrete Obstacle Problem）；③ 图半监督学习、带盒约束的二次平滑与图总变分（Graph TV）子问题。
* **投稿 / arXiv 建议**：
  * **立即可推**：补齐 `AUDIT_REPORT.md` 第 5 节列出的 Word-RAM 位宽整理与最终文献确认后，**优先挂 arXiv (`cs.DS` + `math.OC`)**，主攻 **ICML 2027（1/22）**（已有现成蓝图），若冲纯理论也可投 **FOCS 2027**。

---

### P2. Lean 4 端到端机器验证的 $m\exp(O(\sqrt{\log m\log\log m}))$ 有向精确最大流
* **核心文件**：
  * 独立验证仓：`TCS_Network/verified_maxflow/{AUDIT_REPORT.md, lean/bridge/B01..B04, python/solver_e2e.py}`
  * 原始理论仓：`TCS_Network/route1_cleanrepo/`
* **主要贡献**：
  * 完成了现代亚多项式额外开销（$m\exp(O(\sqrt{\log m\log\log m}))$）有向精确最大流算法的 **Lean 4 端到端形式化证明**：共 **154 个模块、672 条公开定理**，单汇连通 DAG（根为 `B04_MainTheorem`），**0 `sorry`、0 `admit`、0 自定义公理**（仅依赖标准 `[propext, Classical.choice, Quot.sound]`）。
  * 含从零写出的独立对抗 Python 端到端求解器，在 8 类图族 30/30 实例上跑过 327 万步对偶更新与精确 Dinic 对照，并修掉了 2 个真实集成漏洞。
* **可扩故事**：
  * **First Machine-Verified Subpolynomial-Overhead Exact Directed Maximum Flow Algorithm in Lean 4**。
  * 重点突出“**形式化验证 + 对抗端到端实现**如何真正打通现代复杂连续-组合混合算法（对数障碍 + 局部森林 + 扩散稀疏化 + 冻结采样 + 精确整数舍入）的信任鸿沟”，并诚实界定抽象数据结构接口边界（`DataStructureRealization`），这在形式化验证顶会极其受尊重。
* **投稿 / arXiv 建议**：
  * **直接瞄准 ITP 2027（摘要 2/8，全文 2/15）**，时间窗口极佳；同时尽快挂 **arXiv (`cs.LO` + `cs.DS`)** 并开源验证脚本，后续长版可考虑 **JAR / JACM / POPL**。

---

### P3. 拉普拉斯逆的逐行稀疏因子、抗自适应终端 Schur 补图与黑盒逆乘法恢复图（★ 已闭环的旗舰级大故事）
* **核心文件**：
  * 前置下界：`route1_polylog/curve_harmonic_records.md`（随机消元绝对值界 + 3D 网格 $\Omega(n^{4/3})$ 逐点截断下界）
  * 正向压缩（图 $\to$ 逐行稀疏逆因子 $B$）：`route1_polylog/curve_resolvent_frame.md`
  * 反向重建（逆因子 $B$ $\to$ 显式稀疏图）：`route1_polylog/curve_hidden_graph.md`
  * 两条头条级杀手推论：`route1_polylog/curve_terminal_graph.md`（抗自适应万能显式终端 Schur 补图） & `route1_polylog/curve_hidden_matvec.md`（仅靠黑盒 $L^\dagger$ 乘法近线性恢复显式图）
  * 延伸补充：`route1_polylog/{curve_product_frame.md, curve_frame_lifts.md, curve_frame_bands.md}`
* **主要贡献（“下界 + 正向压缩 + 反向重建 + 双杀手推论”四段式闭环）**：
  1. **下界立题（为什么不能用朴素截断）**：`curve_harmonic_records.md` 证明，即使随机消元调和基满足因子内部绝对值谱界，若在 3D 网格上直接把小电势逐点裁零，想保住最平缓的全局正弦方向仍至少需要 $\Omega(n^{4/3})$ 支撑。
  2. **正向压缩（显式逐行稀疏逆因子）**：`curve_resolvent_frame.md` 改用多尺度预解式 $P_t=(I+tL)^{-1}$ 按电势高度 $a_j=2^{-j}$ 分档抽样、存相邻嵌套区域局部解之差（期望里望远镜式相消，误差不连乘）。在 $(m+n)\,\mathrm{poly}(P)$ 时间内构造非负矩阵 $B$，**每个顶点只参与 $K=\mathrm{poly}(P)$ 列**，使 $A=\nabla B$ 同时满足：
     * 全空间双侧谱等价 $K^{-1}J\preceq AA^\top\preceq KJ$（对所有需求 $b$ 同时成立）；
     * **因子内部逐项绝对值谱界** $\|\,|A|\,\|_2^2\le K$（将 2026 年 5 月 `arXiv:2605.24130` 的电流局部化推进到因子内部）；
     * 天然推广到**有符号 SDD 矩阵**（§6）。
  3. **反向重建（不枚举 $\binom{n}{2}$ 点对的近线性图恢复）**：`curve_hidden_graph.md` 利用候选边矩阵 $M_{ij}=(b_i-b_j)(b_i-b_j)^\top$ 的点对几何，用**完全二分图 + 随机平移网格只细分不展开 + 矩阵乘权法（MMWU）**，仅用 $\mathrm{poly}(p,\kappa)$ 次 $B,B^\top$ 乘法与 $(n+d)\,\mathrm{poly}(p,\kappa)$ 额外工作即恢复出显式稀疏 $\mathrm{poly}(p,\kappa)$-谱近似图（突破 `arXiv:2310.18265` 字典恢复的 $\widetilde{O}(n^2)$ 复杂度到近线性 $\widetilde{O}(n)$，以 $\mathrm{polylog}$ 近似比换近线性时间）。
  4. **两条头条杀手推论（合体诞生）**：
     * **抗自适应万能显式终端 Schur 补图预言机**（`curve_terminal_graph.md`）：一次 $\widetilde{O}(m)$ 预处理算出 $B$ 后，对手**看完整个数据结构再自适应任选任意 $k$ 个终端 $T$**，只需切出 $B$ 的 $k$ 行（规模自动降至 $k\,\mathrm{poly}(P)$）再送入反向重建，**仅用 $k\,\mathrm{poly}(P)$ 时间输出一张显式稀疏近似 Schur 补图 $H_T$**（并支持自适应增量加边/加权/缩点/再消元，无逐层连乘误差）。
     * **纯黑盒 $L^\dagger$ 乘法近线性恢复显式图**（`curve_hidden_matvec.md`）：连 $B$ 都不需要，只给黑盒算子 $G\approx_K L^\dagger$ 矩阵向量乘，通过连续移位拉普拉斯 $L_t=L(L+tI)^{-1}$ 与二项式级数逼近 $(FM_tF^\top)^{-1/2}$，用 $\mathrm{poly}(p,K)$ 次黑盒乘法 + $n\,\mathrm{poly}(p,K)$ 额外工作直接恢复整张未知图的显式稀疏近似。
* **为什么应该合为 1 篇旗舰大故事（$1+1 \gg 2$）**：
  * *Universal Adaptive Terminal Sparsifiers and Near-Linear Graph Recovery via Row-Sparse Laplacian Inverse Frames*。
  * 单独讲“逐行稀疏因子 $B$”会被问“抽象矩阵怎么变回真图给下游用”；单独讲“从 $B$ 恢复图”会被问“谁会给你一个 $B$”。**两半合体后，彼此成为对方最不可替代的动机，直接生出“一次预处理、事后任意自适应 $k$ 终端 $\widetilde{O}(k)$ 吐出显式 Schur 补图”的头条定理**，外加 $O(1)$ 深度纯 SpMV 并行预条件器与黑盒图恢复两大卖点。
* **正在推进的延伸方向（21:44–21:48 最新动态）**：
  * 当前终端图已支持任意增量加边/加权，但**暂不支持任意删去大电导边**（可能丢失半正定性）。Codex 刚在 21:44 构造出三点反例说明“仅靠近似终端图 + 被删边精确环投影不足以分辨孤立点”，正在探索“原图回送路由”与“固定维乘积图高精度压缩”以攻克删边扩展（注：即便删边暂未闭环，现有增量/静态完整闭环已足够独立成文）。
* **必须先做的红队审计清单（4 个高风险点）**：
  1. **近似比与轮数常数**：`curve_hidden_graph.md` §4 当前未优化的外层迭代轮数为 $R=128\kappa p^{61}$（纯理论渐近界，需核验是否可压低或明确标为理论界）；
  2. **高精度位宽与黑盒要求**：矩阵指数 $\exp(-X/2)$ Taylor 截断与最小非零距离平方涉及 $e^{-R}$，需 $O(R+p)=\mathrm{poly}(p,\kappa)$ 位精度，要逐行核实 Word-RAM 位宽开销与黑盒 matvec 精度前提无隐蔽指数放大；
  3. **分桶重击者定位耦合**：逐行核对 `curve_resolvent_frame.md` §5 中 $128r$ 分桶、二进位定位、坏表截零与理想过程耦合在 Eq. (6) 条件期望处完全无条件依赖漏洞；
  4. **精确文献查重**：逐条比对 **Jambulapati–Li–Musco–Shiragur–Sidford–Tian (`arXiv:2310.18265`)**、**Gurel-Gurevich–Nachmias–Sachdeva (`arXiv:2605.24130`)** 以及现有 **adaptive vertex sparsifier / dynamic Schur complement** 文献（并明确标出依赖 $\log\kappa$ 为弱多项式）。
* **投稿 / arXiv 建议**：
  * 审计一通过**立刻挂 arXiv (`cs.DS`) 占坑**！会议首选 **FOCS 2027（4月）** 或 **SODA 2028**；若切出并行 SpMV 预条件器角度也可投 **SPAA 2027（1/29）**，补 GPU 预条件实测后甚至可投 **NeurIPS / ICML**。

---

### P4. Block-OrderShare：多尺度割费用分摊优化器
* **核心文件**：
  * 理论：`route1_polylog/{flow_order.md, flow_order_cost.md, flow_order_share.md}`
  * C++17 / Python 实测：`TCS_Network/flow_order_bench/{mvp_core.cpp, run_mvp.py, mvp_results.txt}`
* **主要贡献**：
  * 提出**任意有向割族的精确费用分摊定理**：给任意预测点势方向 $q_0$，把排序后的顶点分成 $H$ 块，用一次 $O((m+n)\log n)$ 扫描**同时优化全部 $H$ 个单调层间距**，数学上严格保证对偶增益 $\ge$ 沿 $q_0$ 的精确 1D 线搜索。
  * 配套给出带容量区间覆盖的 $2+\varepsilon$ 近线性原对偶算法。
  * 单线程 C++17 MVP 在 3D 视觉流（`3D-Vision-Grid-L25`，327 ms vs Clarabel 13.2 s / OSQP 15.1 s / L-BFGS-B 878 ms）与 3D 多尺度流（`3D-MultiScale-1e4`，282 ms vs Clarabel 10.5 s / OSQP 25 s）上已展现明显速度优势。
* **可扩故事**：
  * **Block-OrderShare: Provably Stronger-Than-Exact-1D Multi-Scale Step-Size Search for Separable Quadratic Network Flow and Optimal Transport**。
  * 定位为**可即插即用的连续优化步长算子（Drop-in Multi-Scale Line Search）**，无缝配合 L-BFGS / 预条件 CG / 活跃拉普拉斯牛顿法，面向 3D 计算机视觉流、多尺度网络流、计算最优传输（OT）与图总变分优化。
* **补强方向与投稿 / arXiv 建议**：
  * 优化 `BOS(H32)` 的扫描开销（如自适应 Hybrid 触发频次、缓存排序/稀疏活跃边扫描），补全 2D/3D 大规模 OT 与真实图像分割数据集 benchmark。
  * **主攻 ICML 2027（1/22）** 或 **NeurIPS 2027（5月）**，或者 **Mathematical Programming Computation (MPC)**；直接开源 C++ 库 + 挂 **arXiv (`math.OC` + `cs.LG`)**，应用界关注度会很高。

---

### P5. $k$-边容错 / 敏感度低伸展生成树预言机（最优 Recourse $\le k$）
* **核心文件**：
  * `route1_polylog/curve_tree_repair.md`（配检验脚本 `checks/{curve_tree_repair.py, curve_tree_sketch.py}` 及 `evidence/curve_tree_repair.txt`）
* **主要贡献**：
  * 预处理任意带**独立长度 $l_e$ 与容量 $c_e$** 的连通无向多重图与参考树 $T$（耗时 $\widetilde{O}(m)$）。
  * 给定任意 $k$ 条边的**长度与容量同时任意幅度改写（或失效）**，仅换出**至多 $k$ 条树边（最优 Recourse）**即可使新总伸展满足 $S'(T')\le O((1+P_0)^2)(S_0+B'_X+B_J)$：
    * 非自适应单批查询：$\widetilde{O}(1+k)$ 时间（基于保割森林恢复线性草图）；
    * 自适应单批查询：$\widetilde{O}(1+k^2)$ 时间（基于二维区间树，无需预处理随机数）；
    * 另给出无需预知改边集的自动重边抽取（§6）以及 3D 网格上“仅凭状态安全无法保证附近有好树”的下界（§8）。
* **可扩故事**：
  * **把“单批修树”重新定位为 Fault-Tolerant / Sensitivity Oracle**：*Optimal-Recourse Sensitivity Oracles for Low-Stretch Spanning Trees under Dual Length-Capacity Perturbations*。
  * 在动态最大流里“单批相对固定参考树”是短板，但在 **Fault-Tolerant / Sensitivity Oracle（$k$-边容错预言机）**领域，**静态预处理 + 回答任意 $k$-故障/改权单批查询就是标准核心模型**，最优 $\le k$ 换边数 + 双权重任意改写极具卖点。
* **投稿 / arXiv 建议**：
  * 独立红队审计 AGM 线性草图森林恢复与保割耦合细节，并查重动态/容错 LSST 文献（Forster–Goranci–Henzinger 等）。
  * 挂 **arXiv (`cs.DS`)** 后，可投 **ICALP 2027（2/10）**、**FOCS 2027（4月）** 或 **SODA 2028**。

---

### P6. 一般线性规划的超短静态权中心路径与低切换同伦理论
* **核心文件**：
  * 静态权短路径：`route1_polylog/{curve_balance.md, curve_balance_path.md, curve_balance_stability.md, curve_balance_fold.md, curve_balance_ray.md}`
  * 低切换同伦：`route1_polylog/{random_curve.md, curve_locality.md, curve_online.md}`
* **主要贡献**：
  1. **超短静态权中心路径存在性**：证明对任意有界盒约束 LP（不依赖图结构！），存在一套**全程固定不变**、总量 $\le 2m$ 的对数障碍权重 $w^*$，使整条中心路径只需 **$O(\log^2(mU))$ 次静态牛顿步**（突破标准权重 $\Omega(\sqrt{n})$ 步直觉），且有短有理证书与平方根权重邻域的**全局速度稳定性**；对可折叠结构参数 $k$ 给出显式 $O(\sqrt{k}\log(mU))$ 构造。
  2. **低切换随机分段二次同伦**：用“留一法去相关性”证明随机分段二次障碍下的分段仿射精确路径，**全程总秩 1 切换期望仅 $O(m\log^{3/2}(mU))$ 次**（含重复穿越）。
  3. **追踪硬度边界**：揭示为何超短路径难以直接变快算法——精确线性势等价于解码最优解（`curve_balance_ray`），通用在线越界定位受 OMv 猜想限制（`curve_online`）。
* **可扩故事**：
  * **彻底脱离最大流，升级为一般 LP 内点法与同伦法结构理论**：*Ultra-Short Static-Weight Central Paths and $O(m\,\mathrm{polylog})$-Switching Homotopies for Linear Programming*。
  * 正面回答优化理论的根本问题：“中心路径的几何长度极限究竟是多少？计算困难究竟藏在路径曲率里，还是藏在算权/在线定位里？”
* **投稿 / arXiv 建议**：
  * 先整理为一般盒约束 LP 证明并复核后挂 **arXiv (`math.OC`)**。
  * 会议首选 **COLT 2027（1/29）**、**ICALP 2027（2/10）**、**ESA 2027 Track S（4月底）** 或 **SOSA 2028**；最契合的期刊归宿是 **Mathematical Programming (Series A)** / **SIAM Journal on Optimization (SIOPT)**。

---

### P7. 分层低秩压缩（$\mathcal{H}$-Matrix）的信息论下界与能量抽样分离
* **核心文件**：
  * 主角下界：`route1_polylog/curve_far_ports.md`
  * 正面分离：`route1_polylog/curve_far_sample.md`
  * 完整网格正边界：`route1_polylog/{curve_far.md, curve_far_batch.md, curve_far_ground.md}`
* **主要贡献**：
  1. **硬信息论下界**：即使先看完整张图与所有电阻后再**自适应任选任意分层分区树**，在最大度 3 的 3D 单位网格子图——甚至**固定拓扑的两层网格 + 仅二值电阻**上，高精度远场低秩表示的参数必然满足 $(l+1)d^2(r+1)=\Omega(a/\log a)$（直接编码任意 $a\times a$ 二进制矩阵）。
  2. **正面分离**：在**完全同一族打爆一切分层低秩树的图上**，一旦把目标从高精度算子压缩放宽为按输入能量 $\|x\|_2^2/\epsilon^2$ 抽样大电流，即可做到 $\widetilde{O}(m)$ 预处理与 $\widetilde{O}(1)$ 任意单边改权（公共强耦合边用谱在 $[4/5,1]$ 的小矩阵消元）。
  3. **完整网格对照正例**：当限制在完整 3D 规则网格且电导比始终为 polylog 时，远场低秩压缩有效，给出 $m\,\mathrm{polylog}\,n$ 预处理 + 摊还 $\mathrm{polylog}\,n$ 改权 + $\mathrm{polylog}\,n$ 高精度有效电阻查询。
* **可扩故事**：
  * **把反例扶正为主角，讲一个数值线性代数与图算法的分离故事**：*Information-Theoretic Limits of Hierarchical Low-Rank ($\mathcal{H}$-Matrix) Compression for Electrical Networks — and Separation via Energy-Based Sampling*。
  * 解释为什么科学计算广泛使用的 $\mathcal{H}$-matrix/FMM 在光滑均匀网格上极强，却在离散异质电阻网络上遭遇不可绕过的信息论天花板，以及何时应切换为随机能量抽样。
* **投稿 / arXiv 建议**：
  * **不建议硬投 ICML**（易吃 out-of-scope）。复核后挂 **arXiv (`cs.DS` + `math.NA`)**，会议瞄准 **ICALP 2027（2/10）**、**ESA 2027（4月底）** 或 **SODA 2028**；顶刊最对口 **SIAM Journal on Matrix Analysis and Applications (SIMAX)**。

---

### P8. 一般图短环分解 $\iff$ 纯随机图短环打包的双向等价归约
* **核心文件**：
  * 核心双向归约：`route1_polylog/{curve_bridge.md, curve_bridge_reverse.md}`
  * 弱预测延伸：`route1_polylog/curve_one_bit.md`
* **主要贡献**：
  * 建立了谱图论知名难题的**最坏情况 $\iff$ 纯随机图等价闭环**：在近线性随机化与 polylog 损失下，① 一般任意无向图的短环分解（剩 $O(n)$ 边） $\iff$ ② 快速混合图的近线性显式环割表 $\iff$ ③ 纯 Erdős–Rényi 随机图 $G(2s, 2s\log^2 s)$ 上只覆盖 $1/\mathrm{polylog}$ 比例边的短环打包。
  * 两个方向均非平凡：正向用条件随机游走桥的 Doob 鞅差分解证明固定起终点仍保全部环流方向方差；反向从任意带符号实环流列通过每列至多一次 BFS 贪心提取边不交简单短环。
  * 附带 `curve_one_bit` 用 Efron–Stein 噪声重抽平滑算子将特定分层闭迹打包进一步归约到 1-bit 弱预测器。
* **可扩故事与剪裁建议**：
  * *General Short Cycle Decomposition Reduces to Random-Graph Cycle Packing*。
  * **重要剪裁建议**：**不要**把方向 A 后期那一大堆自创受限探针模型下界（`curve_forest_pack`、`curve_pair_index`、`curve_slot_span` 等）硬塞进正文，以免审稿人质疑模型人为；保持为 8–10 页极简干净的等价归约论文。
* **投稿 / arXiv 建议**：
  * **性价比最高策略：复核完直接挂 arXiv (`cs.DS` + `math.CO`) 占坑**（未来只要社区有人攻破随机图打包或证出硬度，这篇就是必引归约）。会议顺手可投 **ICALP 2027（2/10）**、**RANDOM 2027（5月初）** 或 **SOSA 2028**。

---

## 四、推荐的近期推进节奏（避免精力分散）

1. **立刻收尾 & 挂 arXiv + 投 1–2 月顶会（零证明风险，已验证）**：
   * **P1 (`sdd_boxqp_audit`)** → 补位宽写作，挂 arXiv，冲 **ICML 2027 (1/22)**；
   * **P2 (`verified_maxflow`)** → 写论文，挂 arXiv，冲 **ITP 2027 (2/15)**；
   * **P4 (`Block-OrderShare`)** → 压扫描耗时 + 扩 OT/3D 实验，开源 + 挂 arXiv，冲 **ICML 2027 (1/22)**（来不及则转 **NeurIPS 2027**）。
2. **立刻启动独立红队审计 & 文献查重（最高回报）**：
   * **第一优先：P3**（`curve_resolvent_frame` + `curve_hidden_graph` + `curve_terminal_graph` + `curve_hidden_matvec`）——一旦审计与查重过关，立刻挂 arXiv，主冲 **FOCS 2027 (4月)**；
   * **第二优先：P5**（`curve_tree_repair`）——过审即挂 arXiv，冲 **ICALP 2027 (2/10)** 或 **FOCS 2027**。
3. **整理成干净短文挂 arXiv 占坑，再随缘分流会议/期刊**：
   * **P6**（一般 LP 超短路径）→ 挂 arXiv，投 **COLT (1/29) / Math. Prog. / SIOPT**；
   * **P7**（$\mathcal{H}$-matrix 分离）→ 挂 arXiv，投 **ICALP (2/10) / SIMAX**；
   * **P8**（短环分解纯归约版）→ 挂 arXiv 占坑，顺手投 **RANDOM / SOSA**。
