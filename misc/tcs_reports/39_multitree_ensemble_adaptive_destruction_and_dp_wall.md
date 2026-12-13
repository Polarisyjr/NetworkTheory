# 第 39 号报告（Module 47）：多树随机集成（$K$-Tree Ensemble）自适应重心摧毁、懒重建零摊还增益与 DP $\Omega(m^{3/2})$ 壁垒

**日期：** 2026-12-11  
**关联验证脚本：** [verify_sprint46_multitree_ensemble_adaptive_destruction.py](verify_sprint46_multitree_ensemble_adaptive_destruction.py)  
**关联 Lean 4 模块：** [Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean](lean_proofs/Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean)（Module 47，4 条主定理；累计 **47 模块 / 188 条主定理**零 `sorry` / 零 warning / 纯标准公理）

---

## 一、核心结论

针对最后一种非单树形态——**维护 $K$ 棵生成树分布（$K$-Tree Ensemble）配懒惰重建或差分隐私（BKM+22）去自适应化**——完成实证与机证闭环：

1. **扩展图重心边负载与单边伸展爆炸（`expander_centroid_cut_load_omega_n`）：**
   在任意 $\Delta$-正则 $\phi$-扩展图（$m = \frac{\Delta}{2}n$）上，任意生成树的重心边 $e_T$ 至少承载 $\frac{\phi}{\Delta} n$ 条跨割边；仅将单边 $e_T$ 增权至 $W$ 即驱动 $\mathrm{AvgStretch}(T) \ge \frac{2\phi}{\Delta^2} W$。
2. **自适应 $K$ 次更新同步摧毁全部 $K$ 棵树（`multitree_ensemble_adaptive_k_deletion_total_destruction`）：**
   对任意 $K$-树集成 $\{T^{(0)}, \dots, T^{(K-1)}\}$，自适应对抗者仅增权每棵树的 1 条重心边（共 $\le K$ 次更新），即同时摧毁全部 $K$ 棵树（实测 $n=256, K=32$ 时仅 31 次更新使 `min_r AvgStretch` 从 `4.81` 暴涨至 **`89.97 = 0.351 W`**）。
3. **懒惰批重建零摊还增益（`multitree_lazy_rebuild_zero_amortized_gain`）：**
   $K$ 次更新触发 $W_{\text{reb}} \ge K \cdot C m$ 重建，均摊每步工作量 $W_{\text{reb}} / K \ge C m$（$K$ 精确抵消，多树集成在自适应模型下零摊还加速）。
4. **差分隐私去自适应化 $\Omega(m^{3/2})$ 下界（`dp_oblivious_reduction_m_three_halves_wall`）：**
   BKM+22 类 DP 包装在 $T \ge m$ 轮 `L1-IPM` 迭代下需维护 $K \ge c\sqrt{T}$ 份独立副本，总工作量 $W_{\text{tot}} \ge K m \ge c m\sqrt{m} = \Omega(m^{3/2})$。
