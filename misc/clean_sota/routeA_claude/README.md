# routeA_claude

与 `track_A_clean_ipm/` 同级的独立工作区。原目录的文件**只复制、不移动、不修改**；复制时间和校验和见 `imported/PROVENANCE.txt`（原目录仍有其他会话在写，复制件是 2026-12-11 17:48 UTC 的快照）。

## 目标

不再"逐个替换 CKLPGS22 的部件"，改为回答一个可证伪的问题：

> 在真实 ℓ₁-IPM 轨迹上，oblivious 的低伸展树 min-ratio cycle 结构**是否、在哪里、以什么机制**被自适应性打破？

如果 oblivious 结构在自适应轨迹上也能保持质量，或者损坏只来自少数可识别的边，就有希望把自适应问题归约到 oblivious 问题，从而得到干净的 m^{1+o(1)} 算法。这是路径 A 里唯一真正有杠杆的方向（见审查结论）。

## 目录

| 路径 | 内容 |
|---|---|
| `lab/core.py` | 实例、精确 LP（全局最小比环、最优流）、随机低伸展生成树（AKPW 式多尺度 + MPX 指数位移聚类）、树上精确环运算、一层 VT-BRT、CKLPGS22 型势函数 |
| `lab/selftest.py` | 精确性自测：基本环的梯度与长度、VT-BRT 第一层提升无损且等于 LP 最优、|E(G_B)| ≤ 5|B| |
| `lab/run.py` | 主实验：同一数据结构分别由"自适应"（用自己的环走）和"oblivious 对照"（用全局最优环走）驱动 |
| `theory/01_single_tree_adaptive_survival.md` | 单棵 oblivious 树在自适应 IPM 下的存活定理（引理 A 伸展增长自限、引理 B、W♭ 收紧、剩余缺口） |
| `theory/02_trees_only_fails_on_dense_cuts.md` | 否定证据：只用树 + 缓冲区无法在稠密割上控制切边代价（哑铃图实验 `results/bell/`），必须有带冗余路线的 spanner 层 |
| `theory/03_sparsify_without_cs21.md` | CKLPGS22 §5 的 `Sparsify` 可以用静态随机化 expander 路由（Ghaffari–Li 2018）替换 CS21 的 `DS_ExpPath`；证明只需改断言 5.15；待核实项见其 §5 |
| `theory/04_sparsify_note_full.md` | 03 的完整证明稿；2026-12-11 已逐条复核（第 9 节），GL18 的缺口属实、修补正确，并补充了第 4.5 节把 γ_c 降到 ψ⁻²·2^{O(√log n)} |
| `theory/05_route1_central_path_linf.md`、`theory/06_amplifier_lower_bound_proof.md` | 路径 1：窄 ℓ∞ 中心路径跟随在最小费用流上需 Ω(m^{1/3−ε}) 步（放大器串联），加权障碍也逃不掉 |
| `theory/07_box_potential_reduction.md` | 从解析中心出发的对称盒子步势函数下降法：所有实例每步间隙约 ×3/4 |
| `theory/08_wide_slc_open_problem.md` | 文献定位（DMNV TRW-IPM）；宽邻域 SLC 与盒子步复杂度对所有 LP 都是 Θ(log)（已证），所以难度全在步预言机上 |
| `theory/09_clean_sota_literature_status.md` | 文献现状：CKLPGS22 的分支树链与重建博弈已被 2311.18295、2407.10830、2609.23852 绕开；单链化不再推进 |
| `theory/10_frontier_dependency_map.md` | 前沿两条路线（对偶 2407.10830、原始 2609.23852+KMPG24）的依赖图、未证明的接缝、指数粗估与切入点排序 |
| `theory/11_D1_theorem48_check.md` | D1 结论：2407.10830 定理 4.8 几乎肯定成立（PS24 的剪枝切边相对被剪体积是 ϕ-稀疏的，按簇重启 + 较小一侧计数即可补全），只是论证没写出来，不是真漏洞 |
| `theory/12_D2_sqrtlog_plan.md` | D2 路线：对偶 IPM + GHKMZ26 动态 j-tree + CKLPGS22 式处理自适应，目标 m·2^{O(√log m)} 最小费用流；三个关键点与否证顺序 |
| `route1/` | 上述 05–08 的小核对脚本（`oracle_line.py` 核对 08 的引理 A、B） |
| `lab/check_theory.py` | 在真实自适应轨迹上逐步核对上述引理（结果 `results/check_theory.txt`） |
| `results/main/` | 第一轮实验：3 种重建策略 × 2 种模式 × 4 种图 × 3 个种子；汇总用 `lab/analyze.py` |
| `imported/` | 从 `track_A_clean_ipm` 复制的可复用材料（见下表） |

运行环境：`/mnt/raid0/Jirong/icml/dcrsi-venv/bin/python`（需要 scipy；系统 python3.8 没有 scipy）。

```sh
cd lab && ../../../../dcrsi-venv/bin/python -B selftest.py
python -B run.py --kind grid --size 10 --seed 0 --mode adaptive --out ../results/x.csv
```

## 复制过来的材料及可信程度

| 文件 | 可复用的部分 | 不要复用的部分 |
|---|---|---|
| `docs/01_architecture_and_audit.md` | 定理 2.1（VT-BRT 单层精确分解、提升无损、lazy flush）——已在 `lab/selftest.py` 中数值核对 | CC-RWP（已被推翻）；"Cell (2,2) 不可约"等过强表述 |
| `docs/06_replacement_paths_and_epoch_recourse.md` | BundleIndex（½·OPT、严格端点改名计费）、TreeRepair、已知范围的 epoch 证书、K_{a,r} 例子——证明完整 | 无 |
| `docs/07_dynamic_repair_barriers_and_routeB_plan.md` | A7.1 高树度粉碎、A7.3 K_q 定向下界作为**对具体设计**的反例 | A7.2 的结论（模拟没有在线更新 H，也没实现 Fix A 的 Case B）；"必须显式路由"的必要性表述 |
| `docs/08_…`, `docs/10_…`, `lean/*.lean` | Signed-IPPR：O(d₂) 比例分裂、不泄漏 credit 规则、割投影、对称熵势垒 + 分数前缀最大值原理 | "airtight"：二进尺度截断扫描仍缺证明，触发常数也不够 |
| `experiments/verify_trackA_bundle_repair.cpp` | 接收端回放检查器（只凭发出的增删改重建输出并核对） | — |
| `experiments/verify_trackA_routeA_attacks.cpp` | 对抗构造代码，作为测试集 | Attack 6B 的统计口径（只数初始 H） |
| `experiments/verify_trackA_signed_ippr_complete.py` | Signed-IPPR 的参考实现 | — |
| `experiments/verify_trackA_vtbrt_and_ccrwp.py` | 原 IPM 循环，仅作对照 | 其中的"低伸展树"其实是加扰动的最短路树；CC-RWP 部分 |
| `experiments/verify_stage2B_real_ipm_snake_counterexample.py` | Route 1 的蛇形网格 IPM 状态，作为对抗实例 | — |

未复制：09 号报告（其定理 A7.4 要求逐边最坏伸展上界，生成树做不到）、04 号（端到端闭合已被推翻但未撤回）、各类"ELIMINATED"汇总表。
