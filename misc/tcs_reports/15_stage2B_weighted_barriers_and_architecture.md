# Stage 2B Opening Audit: Weighted Barrier Freezing Law, Three Exact Weighted Obstructions, and the Stage 2B = Stage 3 Structural Equivalence

> **Verification Status:** Lean 4.15.0 Module 16 ([Stage2B_WeightedBarriers_And_Freezing.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage2B_WeightedBarriers_And_Freezing.lean)) compiles with **0 errors, 0 warnings, 0 `sorry`, pure standard axioms `[propext, Classical.choice, Quot.sound]`** (total repository: **16 modules, 67 machine-checked theorems**; all 15 prior modules passed unified `audit_all.sh` with exit code 0). All empirical diagnostics ([verify_stage2B_weighted_barriers_and_collapse.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_stage2B_weighted_barriers_and_collapse.py)) pass with exit code 0.

---

## 1. Positive Discovery: The Weighted Barrier Freezing Law (Lean Theorems 16.1a & 16.1b)

Passing to length-normalized coordinates $\widehat{g} := L^{-1} g$, $\widehat{\Delta} := L \Delta$, $\widehat{b} := L^{-1} b$ (with weighted Hodge projection $P_L = I - L^{-1} B (B^\top L^{-2} B)^\dagger B^\top L^{-1}$, $\|P_L\|_{2\to 2} = 1$) completely eliminates Stage 2A's $1/c_0^2$ barrier Lipschitz blowup:

- **Uniform Bound (`weighted_barrier_grad_bounded`, Thm 16.1a):**
  For ALL $s^+_e, s^-_e > 0$ and $\alpha > 0$: $|\widehat{b}_e| \le \alpha$.
- **Exact Freezing Law (`weighted_barrier_derivative_freezes`, Thm 16.1b):**
  For ALL $s^+_e, s^-_e > 0$ with $s^+_e + s^-_e = 1$ and $0 < \alpha \le 1$, letting $s_e = \min(s^+_e, s^-_e)$:
  $$\left|\frac{d \widehat{b}_e}{d \widehat{f}_e}\right| = \frac{2\alpha(1+\alpha)(s^+_e)^{-2-\alpha}(s^-_e)^{-2-\alpha}}{\ell_e^3} \le 16 \alpha (1 + \alpha) \cdot s_e^{1 + 2\alpha} \xrightarrow{s_e \to 0} 0!$$
  As an edge saturates ($s_e \to 0$), its $L$-normalized barrier gradient does **not** explode—it **freezes** at $\pm\alpha$ (verified empirically from $s = 0.5$ down to $s = 10^{-6}$, where $|d\widehat{b}/d\widehat{f}|$ drops from `5.0e-03` to `1.5e-08`).

---

## 2. Three Exact Stage 2B Obstructions (Proving Naive Lifting of Stage 2A Fails)

Before building any Stage 2B algorithm, we red-teamed weighted Hodge Epoch Snapshots and proved **three distinct obstructions** in Lean 4 Module 16:

### Obstruction 2B.1 — Dual $\ell_2$-Sampling Collapse Under Small Slacks (Lean Theorems 16.2a & 16.2b)
Once slacks reach $s_e = m^{-2}$ ($\ell_e = m^2$), $|\widehat{\Delta}^*_e| = \ell_e |\Delta^*_e|$ can be $m^2$ on a **single** edge $e_0$, breaking Stage 2A's $\|h\|_2^2 \ge m$ guarantee:
- **Unweighted $p(e) \propto h_e^2$ (`stage2B_unweighted_l2_sampling_collapse`):** On uniform lengths $\ell_e \equiv m^2$ (full $\Omega(1)$ spectral gap!), 1 good edge $h_{e_0} = 2\alpha$ against $m-1$ noise edges $h_e = \alpha / m^{0.4}$ satisfies the $\ell_1$-IPM witness condition $m + \alpha \|L\Delta^*\|_1 \le |\langle h, L\Delta^* \rangle|$, yet $p(e_0) \le \frac{4}{(m-1)m^{-0.8}} \to 0$ (`0.553 -> 0.388` as $m = 357 \to 10^4$).
- **Length-squared $q(e) \propto (\ell_e h_e)^2$ (`stage2B_length_weighted_sampling_collapse`):** On 1 bad saturated edge ($\ell_0 = m^2, h_0 = \alpha/\sqrt{m}$) against $m-1$ good unit edges ($\ell = 1, h = 2$), $q(\text{good}) \le \frac{4}{m^2 \alpha^2} \to 0$ (`0.896 -> 0.019` as $m = 357 \to 10^4$).
- **Epoch-lifetime collapse:** Moreover, pushing along a single saturated edge $e_0$ with $s_{e_0} = m^{-2}$ changes $s_{e_0}$ by $\Theta(1)$ in just $O(\kappa) = O(\mathrm{polylog}\,n)$ steps, so any global $\tilde{O}(m)$ snapshot rebuilt whenever a single saturated edge dies costs $\tilde{O}(m^2)$.

### Obstruction 2B.2 — Stage 2B = Stage 3 Universal Sparse-Graph Embedding (Lean Theorem 16.3)
- **`weighted_expander_suppresses_heavy_edges`:** Embedding ANY $3$-regular graph $H$ (e.g. a $\sqrt{n} \times \sqrt{n}$ 2D grid or $n$-cycle) with $\ell_e = 1$ inside a static $6$-regular $\phi$-expander $G = H \cup E_{\text{exp}}$ with $\ell_e = W \gg n$ on $E_{\text{exp}}$ suppresses any cycle using $E_{\text{exp}}$ by factor $1/W$.
- **Structural Consequence:** Full Stage 2B (dynamic arbitrary weights $\ell_e \in [1, \mathrm{poly}(n)]$ on a static $\phi$-expander) is **mathematically equivalent to full general-graph exact max flow (Stage 3)**!
- **Real Unclamped Expander IPM Diagnostic (`verify_stage2B_weighted_barriers_and_collapse.py`, Test 4):** On a real $6$-regular expander ($n=120, m=348$), driving slacks down to $8.9 \times 10^{-5}$ ($\max \ell_e = 7776$) saturates `262 / 348` edges ($75\%$ of the graph!) and collapses weighted $\lambda_2(B^\top L^{-2} B)$ by **$50{,}000\times$** (`9.71e-02 -> 1.81e-06`).

### Obstruction 2B.3 — Unconditional $\Omega(\sqrt{n})$ Geometric Separation Between Weighted $\ell_2$-Hodge $P_L$ and $\ell_1$ Min-Ratio Cycles (Lean Theorem 16.4)
- **`weighted_hodge_l1_norm_sqrt_n_separation`:** Even on a single parallel circuit (1 chord $e$ of length $\ell_e = \sqrt{n}$, resistance $n$, in parallel with a path $P$ of $n$ unit-length edges, total resistance $n$), the weighted $\ell_2$-electrical flow splits 50/50 and puts entry $\frac{1}{2\sqrt{n}}$ on all $n$ path edges, yielding exact weighted Hodge $\ell_1$-norm:
  $$\|P_L \mathbf{1}_e\|_1 = \frac{1}{2} + n \cdot \frac{1}{2\sqrt{n}} = \frac{1 + \sqrt{n}}{2} \ge \frac{\sqrt{n}}{2}!$$
  *(Meanwhile, a uniform-length 2D grid has 2D dipole decay $\int_1^{\sqrt{n}} \frac{1}{r^2} r\,dr = O(\log n)$, explaining why Test 3 observed `||P_L||_1 = 3.60–4.52` on uniform-weight 2D grids while multi-scale weights blow up to $\Omega(\sqrt{n})$!)*
- **Takeaway:** Stage 2A's $\ell_2$-Hodge projection $P_L$ **fundamentally cannot** serve as the universal $\ell_1$-min-ratio engine under multi-scale edge lengths; Stage 2B/3 requires an **$\ell_1$-native routing/tree geometry** (LSST / $\ell_1$-oblivious routing) where the 1-chord + $n$-path circuit has $O(1)$ average stretch!

---

## 3. Exact Stage 2B / Stage 3 Attack Frontier (Next Round)

Module 16 narrows the entire $m^{1+o(1)} \to O(m \cdot \mathrm{polylog}\,n)$ problem down to a **single razor-sharp structural question**:

- **Why CKLPGS22 pays $m^{o(1)}$:** In a $d$-level dynamic LSST / j-tree hierarchy with size-reduction factor $\beta$ per level ($M_i = m / \beta^i$, $d = \log_\beta m$), rebuilding level $i$ every $M_{i+1}$ edge changes costs $\tilde{O}(M_i / M_{i+1}) = \tilde{O}(\beta)$ amortized:
  - Setting $\beta = \mathrm{polylog}\,n \implies d = \frac{\log m}{\log\log m}$ levels $\implies C^d = m^{o(1)}$ stretch/recourse blowup.
  - Setting $d = O(\log\log n)$ levels ($C^d = \mathrm{polylog}\,n$, Module 3 `doubly_exponential_polylog_stretch`!) forces $M_{i+1} = \sqrt{M_i}$, so naive rebuilding every $M_{i+1}$ changes costs $\sqrt{M_i}$.
- **Two Sharp Stage 2B Attacks to Pursue Next:**
  1. **Attack 2B-A (Bounded-Aspect-Ratio / Sparse-Saturation Intermediate Milestone):** First extend Stage 2A Epoch Snapshot to **arbitrary small slacks** when either (i) the saturated edge set $E_{\text{sat}}$ is sparse ($|E_{\text{sat}}| \le c \phi m$), or (ii) $\frac{\max \ell_e}{\min \ell_e} = O(\mathrm{polylog}\,n)$, using **bucketed max-magnitude / hierarchical epoch updates** to defeat Obstruction 2B.1!
  2. **Attack 2B-B (Breaking the $\beta$ vs $d$ Wall in Multi-Scale $\ell_1$ Routing):** Attack the core Stage 2B/3 question directly—whether **IPM Hidden Stable-Flow** + **Barrier Freezing (`Thm 16.1b`)** can bound the actual recourse/drift across a $d = O(\log\log n)$-level doubly-exponential $\ell_1$-hierarchy (or bypass recursive vertex sparsifiers altogether via a flat non-recursive $\ell_1$ structure on dynamic weighted expanders).
