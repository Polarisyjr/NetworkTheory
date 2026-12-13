# 第 38 号报告（Module 46）：防哑铃 `SPGraft` 无环定理与 `DoubleBroom(L, q)` 无条件 $\Omega(n / \log n)$ 步 $k$-换边鸽巢壁垒

**日期：** 2026-12-11  
**关联验证脚本：**
- [verify_sprint43_sp_root_grafting_vs_adversary.py](verify_sprint43_sp_root_grafting_vs_adversary.py)
- [verify_sprint44_spgraft_windowed_adversary.py](verify_sprint44_spgraft_windowed_adversary.py)
- [verify_sprint45_double_broom_kswap_wall.py](verify_sprint45_double_broom_kswap_wall.py)

**关联 Lean 4 模块：** [Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean](lean_proofs/Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean)（Module 46，4 条主定理；全项目 **46 模块 / 184 条主定理**零 `sorry` / 零 warning / 纯标准公理）

---

## 一、核心结果：防哑铃 $k$-换边的正反完整闭环

本轮针对 Module 45 留下的最后一道活口——“能否用多边局部重连（$k$-swap）打破 `DumbbellExpander` 的 1-换边翻倍，在 $\phi$-扩展图内实现零分裂（$\beta = 0$）低直径动态树”——完成正反双向精确闭环：

1. **正面算法：`SPGraft` 深度单调根嫁接（`spgraft_depth_monotone_reparent_acyclic`）：**
   - 机证沿最短路 $Q=(r=w_0, \dots, w_\ell=u)$ 在严格深度下降守卫 `depth w_prev + 1 < depth w_curr` 下改挂父节点，绝不产生环（经 `Relation.TransGen` 严格深度递减证 `¬ TransGen par w_prev w_curr`）且严格降深；
   - 在真扩展半径 $\le 2 d_0$ 的随机 4-正则扩展图（$n=64\dots 512$）上，`SPGraft + Pull` 将最大深度死死锁在 $3 d_0 = 21$，每步仅需 `6.00` 次换边、`0.97` 次拉起（彻底击溃纯 `PlainSPGraft` 的线性膨胀 `83`）。
2. **终极无条件信息论壁垒：`DoubleBroom(L, q)` 上的 $\Omega(n / \log n)$ 单步 $k$-换边鸽巢下界（定理 46.2–46.4）：**
   - 构造两棵各有 $q$ 条长 $L$ 尾巴的扫帚树 $T_1, T_2$（$n = 2(qL+1)$，取 $L=\Theta(\log n)$ 得合法的 $\phi \ge 1/L = \Theta(1/\log n)$-扩展图），中心以单桥 $e^*=(u_1, u_2)$ 相连，全部非树扩展边仅连在 $T_1, T_2$ 的 $q$ 对叶端之间；
   - **`double_broom_pigeonhole_untouched_tails`：** 基于 `Finset.card_image_le` 在 `Fin q` 上严格机证：任意 $k < q$ 条新跨边必在 $T_1$ 与 $T_2$ 中各留至少一条未被触碰的尾巴 $i^*, j^*$；
   - **`double_broom_kswap_diameter_doubling_wall`：** 删去**单条桥边 $e^*$** 后，任何允许任意换根、任意重连的全知动态树算法只要换边数 $k < q = \frac{n-2}{2L} = \Omega(\frac{n}{\log n})$，未触碰两叶间唯一树路径必达 $L+L+1+L+L = 4L+1$（相对删前直径 $2L+1$ 精确翻倍）！

---

## 二、Python 精确相变实测（`verify_sprint45_double_broom_kswap_wall.py`）

| $(L, q)$ | 顶点数 $n$ | 电导 $\phi \sim 1/L$ | 删桥前直径 $2L+1$ | 最优 $(q-1)$-换边直径（下界 $4L+1$） | BFS 重建（$\ge q$ 换边）直径 |
|---|---:|---:|---:|---:|---:|
| $(4, 8)$ | 66 | $1/4$ | 9 | **19** ($\ge 17$) | 11（15 swaps） |
| $(6, 16)$ | 194 | $1/6$ | 13 | **28** ($\ge 25$) | 15（31 swaps） |
| $(8, 32)$ | 514 | $1/8$ | 17 | **37** ($\ge 33$) | 20（63 swaps） |
| $(10, 64)$ | 1,282 | $1/10$ | 21 | **46** ($\ge 41$) | 25（127 swaps） |
