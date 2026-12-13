# Stage 2A.2b: Expander Hodge $\ell_1$-Localization, Random-Walk Cycle Extraction, and $\ell_2$-Sampling Anti-Noise Theorem

> **Verification Status:** Lean 4.15.0 Module 13 ([Stage2A2b_HodgeL1_L2Sampling.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage2A2b_HodgeL1_L2Sampling.lean)) compiles with **0 errors, 0 warnings, 0 `sorry`, pure standard axioms `[propext, Classical.choice, Quot.sound]`** (bringing the repository to **13 modules, 50 machine-checked theorems**; all 12 prior modules also passed `audit_all.sh` with exit code 0). All Python experiments ([verify_stage2A2b_hodge_l2.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_stage2A2b_hodge_l2.py)) pass with exit code 0.

---

## 1. Core Breakthrough: Tree-Free Hodge $\ell_1$-Localization on $\phi$-Expanders

On a static $d$-regular $\phi$-expander $G = (V, E)$ with lazy random-walk matrix $W = \frac{1}{2}(I + \frac{1}{d} A_G)$ and spectral gap $\gamma = \lambda_2(I - W) \ge \frac{\phi^2}{4}$, consider the exact Hodge / harmonic projection onto $\ker(B^\top)$:
$$P := I - B L_G^\dagger B^\top, \qquad \tilde{g} := P g = g - B L_G^\dagger B^\top g \in \ker(B^\top).$$

1. **Unit Electrical Flow $\ell_1$-Localization (Lean Theorem 13.1b `lazy_walk_l1_tail_bound`):**
   Expanding $f_e = B L_G^\dagger b_e = \frac{1}{2d} \sum_{t=0}^\infty B W^t (\mathbf{1}_u - \mathbf{1}_v)$ and using $\|B p\|_1 \le d \|p\|_1$ gives $\|f_e\|_1 \le \frac{1}{2} \sum_{t=0}^\infty \|W^t(\mathbf{1}_u - \mathbf{1}_v)\|_1$. Splitting at $T = \lceil \frac{2\ln n}{\gamma} \rceil = O(\frac{\log n}{\phi^2})$ proves:
   $$\|f_e\|_1 \le T + \frac{\sqrt{2n}(1-\gamma)^T}{2\gamma} = O\Bigl(\frac{\log n}{\phi^2}\Bigr) \qquad \forall e \in E.$$

2. **Exact $\ell_\infty$-Optimality of Hodge Projection (Lean Theorem 13.1a `hodge_linf_operator_bound`):**
   Because $P (B \pi^*) = 0$ and every row of $P$ has $\ell_1$-norm $\le 1 + \max_e \|f_e\|_1 = O(\frac{\log n}{\phi^2})$:
   $$\mathrm{OPT}^*(g) \le \|\tilde{g}\|_\infty \le O\Bigl(\frac{\log n}{\phi^2}\Bigr) \cdot \mathrm{OPT}^*(g).$$

3. **Zero-Gradient-Variance Short-Cycle Extraction:**
   Given ANY edge $e^* = (u^*, v^*)$, draw two independent $T$-step lazy random walks $X, Y$ from $u^*, v^*$ ($T = O(\frac{\log n}{\phi^2})$) and close $Y_T \to r \to X_T$ via a static BFS tree $T_{\text{bfs}}$ to form a short cycle $C(e^*, X, Y)$ of length $O(\frac{\log n}{\phi^2})$. Then:
   - Any pure gradient $B\psi$ vanishes **identically** ($\langle B\psi, C(e^*, X, Y) \rangle = 0$ with **zero variance**!), and
   - $\mathbb{E}_{X, Y}\bigl[\langle g, C(e^*, X, Y) \rangle\bigr] = \tilde{g}_{e^*} \pm n^{-\Omega(1)} \|g\|_\infty$.

---

## 2. Defeating the $\alpha / m^{0.4}$ Noise Attack via Bounded-Slack $\ell_1$-IPM $\ell_2$-Sampling

A key concern for linear sketching (`ref/12.png`) is that 1 good edge of weight $\alpha$ can be drowned out in $\ell_2$-sampling by $m-1$ noise edges of weight $\alpha / m^{0.4}$. We proved this attack is **mathematically impossible** in Stage 2A (unit-capacity, bounded-slack $\ell_1$-IPM):

1. **Global $\ell_2^2$ Lower Bound (Lean Theorem 13.2a `l1_ipm_hodge_l2_lower_bound`):**
   Combining Module 1 `l1_ipm_witness_ratio` ($|\langle \tilde{g}, \Delta^* \rangle| \ge m$) with unit-capacity $|\Delta^*_e| \le 1$ yields:
   $$\|\tilde{g}\|_2^2 = \sum_{e \in E} \tilde{g}_e^2 \ge m.$$

2. **Unconditional $\ge \frac{3}{4}$ Hit Probability (Lean Theorem 13.2b `l2_sampling_anti_noise_hit_prob`):**
   All edges with $|\tilde{g}_e| \le \frac{1}{2}$ contribute at most $\frac{1}{4} m \le \frac{1}{4} \|\tilde{g}\|_2^2$. Therefore, $\ell_2$-sampling $e^* \sim \tilde{g}_e^2 / \|\tilde{g}\|_2^2$ from a linear sketch $S \tilde{g} = (S P) g$ ($O(\mathrm{polylog}\,n)$ worst-case update per single-edge update $g_e \leftarrow g_e + \Delta$, **zero spanning tree maintenance!**) hits an edge with $|\tilde{g}_{e^*}| \ge \frac{1}{2}$ with probability **$\ge \frac{3}{4}$**!

---

## 3. Empirical Verification (`verify_stage2A2b_hodge_l2.py`)

### Test 1: $\ell_1$-Localization & Random-Walk Cycle Expectation (with $\|\psi\|_\infty = 10^6$ Gradient Added!)
| Scale $(n, m)$ | $\lambda_2(L)$ | $\max_e \|B L_G^\dagger b_e\|_1$ | Exact $\tilde{g}_{e^*}$ | RW-Cycle Mean $\pm$ SE | Gradient Cancel Err |
|---|---|---|---|---|---|
| $n=120, m=354$ | `1.629` | **`4.32`** | `+2.195` | `+2.172 ± 0.098` | `6.9e-09` |
| $n=400, m=1194$ | `1.550` | **`5.21`** | `+2.502` | `+2.712 ± 0.101` | `1.6e-08` |
| $n=800, m=2395$ | `1.592` | **`5.81`** | `-2.748` | `-2.656 ± 0.110` | `1.7e-08` |

### Test 2: Live Bounded-Slack $\ell_1$-IPM with $\ell_2$-Sampling + RW-Cycle Extraction (Zero Tree Updates)
| Scale $(n, m)$ | Steps | $\min_t (\|\tilde{g}\|_2^2 / m)$ (bound $\ge 1$) | $\min_t \Pr(|\tilde{g}_e| \ge 0.5)$ (bound $\ge 0.75$) | IPM Gap Reduction |
|---|---|---|---|---|
| $n=120, m=353$ | `120` | **`17,679.0`** | **`1.0000`** | `24.598 -> 23.473` (`-4.6%`) |
| $n=400, m=1193$ | `120` | **`19,556.4`** | **`1.0000`** | `79.167 -> 78.097` (`-1.4%`) |

---

## 4. Exact Scientific Boundary (Honest Gap Diagnosis)

We now have **two complementary, Lean-verified Stage 2A.2 engines**:
1. **Deterministic & Adaptive-Proof Engine (Module 12 — Euler-Tour $\ell_\infty$-Shift):** $O(\log n)$ worst-case update / $O(\log n \log\log n)$ query for arbitrary-depth tree-edge updates (plus ES-tree Case 1 under $K \le c \phi m$ dirty off-tree edges), with Case 2 dirty-tree-edge maintenance and pruned-set $P$ recursion as the remaining deterministic gaps.
2. **Oblivious Full Dynamic-Edge Engine (Module 13 — Hodge $\ell_1$-Localization + $\ell_2$-Sampling):** $O(\mathrm{polylog}\,n)$ worst-case update & query under simultaneous single-edge updates to **all $m$ edges** with zero spanning-tree maintenance, unconditionally immune to $\alpha/m^{0.4}$ noise — where the **sole remaining theoretical barrier** is **adaptive robustness** of the linear $\ell_2$-sketch $S P$ over $Q = \tilde{O}(m)$ adaptive IPM queries (Hardt–Woodruff / DP $\Omega(\sqrt{Q})$ barrier), which directly motivates studying IPM-specific **Hidden Stable-Flow** / **Adaptive Sketch Refresh** next.
