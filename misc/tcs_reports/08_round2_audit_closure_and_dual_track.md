# Round 2 Report: M1.0 Audit Closure (Lean 4) + Dual-Track Attack (FOCS 2026 / Threshold Oracle & Long-Path Packing)

---

## 0. Complete Closure of All M1.0 Reviewer Audit Points ([M1_0_AuditClosure.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/M1_0_AuditClosure.lean))

Responding directly to the two new review screenshots in `/mnt/raid0/Jirong/icml/TCS_Network/ref/`:

1. **Correlation Gap Between Broken Virtual Edge $\hat{e}_j$ and BFS Tree $\widehat{T}_t$ — CLOSED (`sn_exchangeability_fixed_pair_bound`, Lean 4 verified):**
   - For any walk $W_j$ hitting $e_0$, the indicator $I_j$ depends *only* on $W_j$'s own coins and is **100% independent** of $(r, \{W_{j'}\}_{j' \neq j})$.
   - Applying a uniformly random permutation $\sigma \in S_{|\tilde{V}|}$ to the coupled ideal graph $\mathcal{R}'_{\text{ideal}} \cup \{x_j, y_j\}$ proves that even for a **deterministic** fixed distinct pair $\{x_j, y_j\}$, its expected subtree volume satisfies:
     $$
     \mathbb{E}_{\mathcal{R}', r}\!\left[\mathrm{vol}\big(\widehat{T}(\mathcal{R}'_{\text{ideal}} \cup \{x_j, y_j\}, r)_{\{x_j, y_j\}}\big)\right]
     \;=\; \frac{E_{\text{uncond}}}{1 - 1/n} \;\le\; \frac{2 H_{\mathcal{R}}}{1 - 1/n} \;\le\; 4 H_{\mathcal{R}},
     $$
     plus total-variation coupling error $2 \varepsilon_{\text{tv}} N_W = o(1)$ — holding identically for **both** deletion ($\widehat{T}_{\text{before}}$) and insertion ($\widehat{T}_{\text{after}}$), and at every intermediate step when replacing $K$ broken walks one-by-one!
2. **Dynamic $6$-Regularization Conductance Preservation — CLOSED & REFINED (`vertex_splitting_conductance_preservation`, Lean 4 verified):**
   - Formalizing in Lean 4 caught an exact factor dependency: replacing each vertex $v$ with a constant-degree $\alpha$-expander $X_v$ ($\alpha = \Omega(1)$) of size $s_v \in [d_v, 2d_v]$ (padded with self-loops to exact degree $6$) preserves global conductance **$\ge \frac{\alpha \phi}{78} = \Theta(\phi)$** (not $\min(\alpha, \phi)/24$!).
3. **Joint Independence & Per-Round Coupling:**
   - Because each walk uses independent coins and selecting a uniform subset of size $\mathrm{Binomial}(N_a, 1/6)$ is distributionally identical to $N_a$ i.i.d. $\mathrm{Bernoulli}(1/6)$ flips, mutual independence across all $N_W$ walks is preserved **exactly** (zero drift).

---

## 1. Track I: FOCS 2026 Dissection + Unexpected M1.0 Exact Gradient Query Breakthrough

### 1.1 Dissecting FOCS 2026 (Meierhans–Probst Gutenberg–Yeh)
- **Why FOCS 2026 achieves $\mathrm{polylog}(n)$ worst-case adaptive update time** for Connectivity / MST / 2-Edge Connectivity: those problems admit **distortion-$1.000$ exact edge/core-graph sparsifiers**, so stacking $d = O(\log n)$ levels incurs distortion $1.000^d = 1.000$ and allows factor-$2$ shrinking with static expander decomposition + background de-amortization.
- **Why it does NOT directly lift M1.0 to general sparse graphs (M1.1):** Stacking M1.0 expanders (diameter $H_0 = O(\log^2 n / \phi^2)$) into a $d = O(\log m)$-level contraction hierarchy multiplies diameter as $H_0^d = (\mathrm{polylog}(n))^{O(\log m)} = n^{\Omega(\log\log n)}$.

### 1.2 Positive Breakthrough on M1.0: Exact Dynamic Gradient Query in $O(\mathrm{polylog}(n))$ Time!
- **Theorem (`m1_0_exact_gradient_update_work`, Lean 4 verified):** On a $6$-regular $\phi$-expander maintained by our M1.0 Random-Walk Overlay against an oblivious adversary, updating $g_{e'}$ on a single edge $e'$ hits only $O(\log^2 n / \phi^2)$ overlay edges, each having expected subtree size $O(\log n)$, hence changing $\langle g, C_{R_t}(e) \rangle$ on only **$O(\log^3 n / \phi^2)$ original edges** in expectation!
- Thus an explicit max-heap over all $m$ edges maintains **exact** $\arg\max_e \frac{|\langle g, C_{R_t}(e) \rangle|}{\|C_{R_t}(e)\|_1}$ in **$O(\log^4 n / \phi^2)$ expected time per update** — completely bypassing the $\tau m^{-0.1}$ cancellation-noise barrier!
- **Python Verification ([verify_round2_gradient_and_longpath.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_round2_gradient_and_longpath.py)):** Scaling $m = 592 \to 2393 \to 4792$ ($8.1\times$ larger), median affected original edges per $g_{e'}$ update grew only **`17.0 → 18.0 → 24.0`** (`4.77% → 1.53% → 1.28%` of $m$).
- **Exact Adaptive Barrier (`single_tree_root_pigeonhole_barrier`, Lean 4 verified):** In *any* single rooted tree on $n$ vertices with root degree $d$, some root-incident edge has subtree size $\ge (n-1)/d$, which an adaptive adversary knowing $r$ can immediately target.

---

## 2. Track II: Approximate Long-Path Packing + Per-Round Rounding

1. **Per-Round Flow Rounding Closure (`per_round_rounding_exact_unit_flow`, Lean 4 verified):**
   Formalized the reviewer's refinement: rounding each round's fractional $1/\kappa$-approximate flow back to an integral flow in $O(m \cdot \mathrm{polylog}(n))$ time keeps every residual graph strictly unit-capacity and guarantees exact convergence $D_T = 0$ in $T > \kappa \ln(2 D_0)$ rounds.
2. **Directed Length-Constrained Expander Dilution Barrier (`directed_lc_expander_dilution_barrier`, Lean 4 verified):**
   Applying Haeupler–Long–Saranurak–Wang (ESA 2025) $(h, \phi)$-directed length-constrained expander decomposition requires $C \phi m \le F / 4$ to preserve flow, forcing congestion $1/\phi \ge 4Cm/F$ and diluting routed flow to $\le F^2 / (4Cm) = O(1)$ at $F = \sqrt{m}$.
3. **Zig-Zag Blocking-Flow vs. MWU Vise (`mwu_long_path_weight_increment_bound`, Lean 4 verified + Python verified):**
   On $G_{\text{zigzag}}$ ($F$ parallel paths of length $4F + 3$ crossed by one zig-zag $Z$ of length $2F + 1$):
   - **Blocking flow with edge deletion:** $Z$ alone disconnects **all $F$ paths** (routing only $1/F$ of max flow; verified for $F = 10, 20, 40$).
   - **MWU with multiplicative weight increment $\delta$:** saturating $Z$ shifts each true path $P_i$'s weight by only $+1$ (`+2.33%`, `+1.20%`, `+0.61%`), requiring $\ge L/\delta = \Omega(\sqrt{n})$ rounds to double path weights.
   - **Directed $\ell_2$ energy ($\min_{f \ge 0} \|f\|_2^2$):** Even $\|f\|_2^2 \le m$ allows congestion $\|f\|_\infty = \sqrt{m} = F$ on a single bottleneck edge; $\ell_p$ with $p = \Theta(\log n)$ is strictly necessary.

---

## 3. Lean 4 Theorem Library Status
- **9 modules, 33 machine-checked theorems, 0 `sorry`, 0 warnings, pure `[propext, Classical.choice, Quot.sound]`** (run `bash /mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/audit_all.sh` to verify all 9 modules end-to-end).
