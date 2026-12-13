# 第 37 号报告（Module 45）：直击终极 Boss（$\beta \le 1 + O((\log\log n)^2/\log n)$）— 亚临界追索阈值、边界链接剪枝壁垒与哑铃扩展图 1-换边翻倍反例

**日期：** 2026-12-11  
**关联实验脚本：**
- [verify_sprint40_final_boss_beta1_expander_1swap.py](verify_sprint40_final_boss_beta1_expander_1swap.py)
- [verify_sprint41_minimax_adversary_vs_expander_1swap.py](verify_sprint41_minimax_adversary_vs_expander_1swap.py)
- [verify_sprint42_final_boss_beta_threshold_and_dumbbell_expander.py](verify_sprint42_final_boss_beta_threshold_and_dumbbell_expander.py)

**关联 Lean 4 模块：** [Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean](lean_proofs/Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean)（Module 45，4 条主定理；累计 **45 模块 / 180 条主定理**全量通过类型检查与纯标准公理核验）

---

## 一、核心发现：为什么“哪怕常数 $\beta = 1.0001$ 也必败”，以及随机扩展图 vs 最坏扩展图的惊人二分

本轮直扑一般图 $O(m\,\mathrm{polylog}\,n)$ 精确最大流唯一存活的终极 Boss——**能否在 $L = O(\log n)$ 层全动态隐式层次中将跨层追索放大倍数压到 $\beta \le 1 + o(1)$**——得到四项决定性结论：

1. **亚临界追索阈值定理（`subcritical_beta_threshold_for_polylog`）：**
   在任意 $L$ 层收缩层次中，若要求跨层追索 $\beta^L \le (\ln n)^c$ 与每层收缩比 $n^{1/L} \le (\ln n)^c$ 同时成立，精确必要条件为：
   $$\ln \beta \;\le\; \frac{c^2 (\ln\ln n)^2}{\ln n}.$$
   因此**任何大于 $1$ 的常数 $\beta_0 > 1$（哪怕 $\beta = 1.0001$！）** 在大 $n$ 下全部退化为 $2^{\Omega(\sqrt{\log n})} = n^{o(1)}$——跨层追索必须达到**渐近单位守恒（subcritical / $\beta \to 1$）**。
2. **边界链接扩展图剪枝的 $\phi$ 抵消与 $\beta \ge 16 + 8c\log n$ 墙（`boundary_linked_expander_pruning_beta_cancellation`）：**
   以 $w_{\text{ext}} = 1/\phi$ 加权外边后，剪枝体积 $\mathrm{vol}(P) \le 8t/\phi$ 中的 $1/\phi$ 与 $\phi$ 神奇抵消，使迁移外边 $\le 8t$、内部割边 $\le 8t$，但对 $P$ 重分解仍产生 $\le 8c(\log n)t$ 条新跨簇边；即便不计重分解，常数 $16 > 1$ 本身已严格突破亚临界阈值。
3. **随机扩展图上的意外正面现象 vs 最坏情况 `DumbbellExpander(D)` 1-换边翻倍反例（`dumbbell_expander_omniscient_1swap_diameter_doubling`）：**
   - **随机 4-正则扩展图（Sprint 40–41）：** 即使对抗者每步穷举所有 $n-1$ 条树边（真 Minimax 对抗者），全知最小直径 1-换边树的直径依然平台化在 $\approx 3\log_2 n$（$n=32,64,128,256$ 分别停在 `14, 19, 21, 26`；永久删 15% 边仍为 `18, 25, 32`），机制在于随机扩展图在中间深度层存在 $n^{0.51}\times n^{0.51}/n \gg 1$ 条生日悖论跨边；
   - **最坏情况哑铃扩展图 `DumbbellExpander(D)`（Sprint 42）：** 将四个高扩展铃铛挂在两条 $D$-路径两端且中点无捷径边时，删除单条中点桥边 $e^*=(m_1, m_2)$ 后，全部跨边两端点在各自子树中的离心率均 $\ge D$，迫使**全知最小直径 1-换边预言机**在 **1 步内直接直径翻倍**（$D+3 \to 2D+5$：实测 $D=6,12,24,48$ 分别从 `9->17`、`15->29`、`27->53`、`51->101`，精确逼近 $2.00\times$）。
4. **HLT 单调降层势能的直径破裂定理（`hlt_diameter_cap_breaks_monotone_level_potential`）：**
   在 HLT 动态生成森林上强加直径上界 $D_i$ 时，面对 `DumbbellExpander` 类分裂（所有替代边均令新直径 $\ge 2D_i + 1 > D_i$），任何维护直径上界的算法必须拒绝所有本层替代边并将割边**向上晋升**至 $i-1$ 层，彻底打破 HLT 赖以实现 $\beta = 1$ 的单调降层势能。
