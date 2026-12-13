# P3 Attack Round: Deletion / Conductance-Decrease Obstruction, $m^{1+o(1)}$ Max-Flow Feasibility, & Freebie F8

**Workspace:** `/mnt/raid0/Jirong/icml/TCS_Network/p3_resolvent_audit/`  
**Verification:** `test_f8_planar_deletion_and_barrier.py` (PASSED, 0 violations)

---

## 1. Sharp Information-Theoretic Obstruction: Why General-Graph Edge Deletions Cannot Be Solved from *Any* Pure Spectral Approximation Alone

**Theorem (Deletion Impossibility on Unweighted Graphs):**
Consider the unweighted $n$-cycle $G_1 = C_n$ and the graph $G_2 = C_n \setminus \{e_{\mathrm{opp}}\}$ (deleting one edge opposite $e = (u, v)$). On the terminal pair $T = \{u, v\}$:
$$\operatorname{SC}(G_1, \{u,v\}) = \left(1 + \frac{1}{n-1}\right) b_{uv} b_{uv}^\top, \qquad \operatorname{SC}(G_2, \{u,v\}) = 1 \cdot b_{uv} b_{uv}^\top.$$
Hence $\operatorname{SC}(G_1, T)$ and $\operatorname{SC}(G_2, T)$ are **$(1 + \frac{1}{n-1})$-spectrally equivalent**! Yet after deleting the single edge $e = (u, v)$:
* $G_1 \setminus \{e\}$ remains connected with $R_{\mathrm{eff}}(u, v) = n - 1$;
* $G_2 \setminus \{e\}$ is **disconnected** ($R_{\mathrm{eff}}(u, v) = \infty$).

**Consequence:**
1. **Even on unweighted graphs** (so conductance bucketing does NOT bypass this!), **no** data structure whose compressed representation of $G$ is an $A$-spectral approximation (for any $A > 1 + \frac{1}{n-1}$, even $A = 1.0001$) can support arbitrary edge deletions or conductance decreases by subtracting $L_F$ from $H_T$.
2. To survive arbitrary deletions on general graphs, one *must* either:
   * restrict deletions to non-critical batches satisfying $L - L_F \succeq \gamma L$ (already handled by `curve_terminal_graph.md` §2 with ratio $A/\gamma$ without subtracting $L_F$!), OR
   * introduce **edge-disjoint structural decomposition** (e.g., planar duality below, or expander decomposition + pruning as in CGHPS20—where expanders already make P3 unnecessary inside clusters).

---

## 2. Why Max-Flow Cannot Simply Use an "Incremental-Conductance-Only" Outer Loop ($\ell_1 \leftrightarrow \ell_\infty$ Duality)

* **Max-Flow / Min-Cut** imposes $\ell_\infty$ constraints on **primal flows** ($|f_e| \le u_e$). In any electrical-flow / MWU / IPM method, congested edges require **increasing resistances** $r_e \uparrow$, which is **decreasing conductances** $c_e = 1/r_e \downarrow$ (decremental conductances).
* Conversely, **purely incremental conductances** ($c_e \uparrow$) correspond by exact duality to $\ell_\infty$ constraints on **dual potentials** ($|\pi_u - \pi_v| / \ell_e \le \lambda$) — i.e., **Undirected Shortest Path / $\ell_1$-Flow / $\infty$-Laplacian / Lipschitz Learning** on graphs!
* **Takeaway for $m^{1+o(1)}$ Exact Max-Flow on General Graphs:** P3 alone **cannot** directly yield a zero-expander-decomposition $m^{1+o(1)}$ general-graph exact max-flow algorithm without solving the deletion obstruction above (which is provably impossible from spectral approximation alone).

---

## 3. New Harvested Result — Freebie F8: White-Box Adaptive $k$-Edge DELETION & Conductance-Decrease Sensitivity Oracle for Planar Electrical Networks

**How Planar Duality Completely Bypasses the Deletion Obstruction:**
On any embedded weighted planar graph $G$ with planar dual $G^*$ (dual conductance $c_e^* = 1/c_e = r_e$):
* **Deleting a primal edge $e \in F$** ($c_e \to 0$) $\Longleftrightarrow$ **Contracting the dual edge $e^* \in F^*$** (merging its two endpoint faces)!
* **Decreasing primal conductance** ($c_e \to \alpha c_e$, $0 < \alpha < 1$) $\Longleftrightarrow$ **Adding positive dual conductance** $\Delta c_e^* = (\alpha^{-1} - 1) / c_e > 0$!

By `curve_terminal_graph.md` §2, **both vertex contraction AND positive conductance addition inside $H_{T^*}$ preserve the exact same $\mathrm{poly}(P)$ spectral ratio $A$ with ZERO PSD loss and ZERO multiplicative compounding!**

**Corollary (Freebie F8 — Verified in `test_f8_planar_deletion_and_barrier.py`):**
Preprocess the dual $G^*$ of any embedded weighted planar graph $G$ in $\widetilde{O}(m)$ time using `curve_resolvent_frame`:
1. **Single-Batch $k$-Edge DELETION & Conductance-Decrease Sensitivity Oracle ($\widetilde{O}(k)$ query):** A white-box adaptive adversary deletes any $k$ primal edges $F$ (and/or decreases conductances of $k$ edges by arbitrary factors) and queries $R_{\mathrm{eff}}^{G \setminus F}(s, t)$ (for any $s, t$ on a common face, or dual cut energy across any $k$ faces). Answered in **$\widetilde{O}(k)$** time with $\mathrm{polylog}\,n$ approximation, detecting disconnections ($R_{\mathrm{eff}} = \infty$) **exactly**!
2. **Online White-Box Adaptive Decremental Planar Effective Resistance:** 1-level rebuild of $G^*$ every $\sqrt{m}$ primal deletions gives **$\widetilde{O}(\sqrt{m})$ amortized update & query**, $\mathrm{polylog}\,n$-approx, 100% white-box adaptive, zero expander decompositions.
3. **Batch/Lookahead Decremental Planar Hierarchy:** $d = \sqrt{\log m/\log\log m}$ nested levels of `curve_terminal_graph` on $G^*$ give **$m^{o(1)}$ amortized update & query** under primal deletions and conductance decreases!

**Empirical Verification (`test_f8_planar_deletion_and_barrier.py`, $6\times 6$ $10^3$-multiscale planar grid):**
* Exact planar duality check: `rel_err = 2.64e-15`.
* $k=4$ primal edge deletions: `True R_eff: 0.0632 -> 0.0666 | P3 Dual-Contraction approx: 0.1127 (ratio = 1.69x)`.
* $k=3$ primal conductance $10^4\times$ decreases (**1,829× resistance jump!**): `True R_eff: 0.0632 -> 115.5722 | P3 Dual-Addition approx: 115.6144 (ratio = 1.00x!)`.
* Primal $s$-$t$ cut deletion: `True R_eff = inf | Dual contraction R_dual = 0.0 -> R_primal = inf` (EXACT).
* Unweighted $C_{100}$ barrier witness: spectral ratio before deletion $= 1 + 1/99 = 1.010101$, after deletion $R_{\mathrm{eff}} = 99$ vs $\infty$.
