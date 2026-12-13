# Stage 2A：最近两轮研究进展与审查意见

## Round 1 — Lazy Offset 与 Euler-Shift

- **Stage 2A.1：** 完成根子树共享偏移、固定阈值线性化和分组堆查询的构造。报告中的真实 IPM 实验在 n=1200 时将最坏显式更新数从 1847 降到 393（4.7×）。
- **Stage 2A.2a：** 引入参考 BFS 树、Euler Tour 和区间加法，避免任意深度子树的逐节点更新。在固定参考梯度等受限条件下，报告给出 O(log n) 更新时间和 O(log n log log n) 近似查询时间。n=3200 时压力测试的操作数为 38，相较显式更新的 1919 显著减少。
- **剩余缺口：** 任意梯度变化可能使 Case 2 的参考见证环失效；动态树变化、非树边更新与加权 Min-Ratio 保证仍需完整证明。Gap-2 OMv 障碍仅针对相应模型与近似范围，不能排除 polylog 近似。

## Round 2 — Hodge Projection 与 ℓ₂ Sampling

- 提出不依赖动态生成树的环空间投影：h = (I − B L_G† Bᵀ)g。对于 circulation Δ，gᵀΔ = hᵀΔ，因而可以消除纯梯度噪声。
- 在报告中的归一化假设 ∥h∥₂² ≥ m 下，按平方质量采样得到 |h_e| ≥ 1/2 的概率至少为 3/4。该结论不依赖背景纯梯度噪声的大小。
- 报告累计 13 个 Lean 模块、50 条定理；在 oblivious 模型下提出 polylog 更新与查询机制。实验与这些受限结论一致，但不构成渐进复杂度证明。
- **剩余缺口：** 验证 IPM witness 是否满足上述归一化条件；证明短随机游走能高效闭合成 circulation，并以至少 inverse-polylog 概率返回足够好的下降方向（期望正确性不足）；计入投影 Sketch 的预处理、更新、刷新、精度及加权变化成本；处理 IPM 自适应反馈。

## 下一步

1. 保留 Euler-Shift 作为确定性分支，优先解决任意梯度变化后的 Case 2 见证环维护。
2. 并行推进 Hodge + Sampling：先证明固定无权扩张图上的完整随机环提取与成功概率（可尝试无散度随机游走的 martingale 二阶矩分析），再处理自适应 Sketch。
3. 得到完整 UpdateGradient、UpdateLength、Query、Push、Detect 的正确性、近似质量及总摊销复杂度证明后，再进入 Stage 2B 加权推广。

**总体评价：** Stage 2A.1 和受限模型的 2A.2a 已取得报告所述的正面结果；2A.2b 有有价值的无树候选算法，但尚未完整攻克抗自适应的 Min-Ratio Cycle Oracle。维持 Vertical Slice First 路线，不宜提前宣告 Stage 2A 完成。以上审查依据两轮截图，未独立核验 Lean 源码、完整算法及 prior work 的原创性。
## Incremental Update — Martingale Closure 与 Adaptive Sampling

- 最新报告（14 个 Lean 模块、56 条定理）通过 martingale 二阶矩、加权 Markov 和有符号 Paley–Zygmund，将随机环的期望保证提升至 Ω(φ³/log³ n) 的单次成功概率；当 φ⁻¹ = polylog(n) 时，polylog 次独立采样足以放大成功率。报告亦给出 IPM witness 归一化论证。这更新了 Round 2 的相应缺口，但仍应核验低拥塞闭合路径的实际构建成本及完整接口证明。
- **新候选方向：Epoch-based Hodge Snapshot + Fresh Sampling。** 在 epoch 开始时显式计算 h_s = Pg_s 并建立平方质量采样表 p_s(e) = h_{s,e}²/∥h_s∥₂²；每次查询使用新独立随机性，并以当前梯度验证候选环。若 ∥p_t − p_s∥₁ ≤ 1/4，则仍保有当前 good-and-calm edges 的常数采样质量，有望绕开固定 Sketch 的自适应暴露问题。
- **候选漂移界：** 若 epoch 内 ∥h_s∥∞, ∥h_t∥∞ ≤ M 且 ∥h_s∥₂² ≥ m，则 ∥p_t − p_s∥₁ ≤ (4M/m)∥h_t − h_s∥₁ ≤ (4M/m)∥P∥₁→₁∥g_t − g_s∥₁。利用投影对称性与已有算子范数界，尝试按累计变化预算触发重建；高能量边需单独处理。必须证明 IPM 实际轨迹满足所需条件，且所有快照重建、失败查询及验证总成本为 Õ(m)，不能仅凭短步长实验推断。
- **状态：** 随机环成功概率与 witness 归一化据报告已解决；Stage 2A 的主攻转为 IPM-specific adaptive robustness。在确定性 Euler-Shift 保底和 Sketch 刷新之外，建议将 Snapshot 方案作为并行候选，而非要求解决通用 Adaptive Sketch。完整五操作摊销分析仍为进入 Stage 2B 的验收条件。
