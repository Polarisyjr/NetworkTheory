# Stage 2A.2b Closure: Martingale Second-Moment Proof of Inverse-Polylog Cycle Extraction & Concrete Action Plan

> **Directly Addressing `ref/Stage2A_Round4_5_Report.md`:**
> This note closes **Reviewer Points A & B** (end-to-end $\ell_1$-IPM witness normalization $\|\tilde{g}\|_2^2 \ge m$ with zero extra assumptions, AND rigorous inverse-polylog single-sample success probability via divergence-free martingale orthogonality + $\ell_2^2$-weighted Markov + signed Paley–Zygmund), validates a **real explicit JST linear-sketch $\ell_2$-sampler**, and lays out the exact next steps for closing **Stage 2A** before entering Stage 2B.

---

## 1. Complete Closure of Reviewer Points A & B (Lean 4 Module 14 — 6 New Theorems)

In [Stage2A2b_MartingaleCycleExtraction.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage2A2b_MartingaleCycleExtraction.lean) (bringing the project to **14 modules, 56 machine-checked theorems**, 0 `sorry`, pure standard axioms `[propext, Classical.choice, Quot.sound]`), we proved the complete proof chain:

1. **Zero-Assumption $\ell_1$-IPM Normalization (`l1_ipm_end_to_end_hodge_l2_bound`, Thm 14.1):**
   Directly chains unit-capacity feasibility ($-s^-_e \le \Delta_e \le s^+_e$, $s^+_e + s^-_e = 1$), Module 1's witness inequality $\langle g, \Delta \rangle \le -m$, and circulation orthogonality $\langle g, \Delta \rangle = \langle h, \Delta \rangle$ ($h = P g \in \ker(B^\top)$) to prove:
   $$\|h\|_2^2 = \sum_{e \in E} h_e^2 \ge m.$$
   *(Scope clarity: holds literally without extra normalization for unweighted unit-capacity Stage 2A; general capacities $u_e \in [1, U]$ enter via weighted Laplacian $B^\top U^2 B$ in Stage 2B.)*

2. **Strongly-Polynomial Scale-Free Anti-Noise (`scale_free_l2_sampling_mass`, Thm 14.2):**
   For ANY $h \neq 0$ and $\tau := \frac{\|h\|_2}{2\sqrt{m}}$ (which satisfies $\tau \ge \frac{1}{2}$ in Stage 2A):
   - Good edges $\{e : |h_e| \ge \tau\}$ capture **$\ge \frac{3}{4} \|h\|_2^2$**, AND
   - Every good edge satisfies $\|h\|_\infty \le 2\sqrt{m} \cdot |h_e|$, making the walk-closing bias $n^{-\Omega(1)} \|h\|_\infty \ll \frac{1}{4}|h_e|$ **strongly polynomial in $\|g\|_\infty$** (independent of $U$!).

3. **Divergence-Free Martingale Orthogonality (`martingale_orthogonality_second_moment`, Thm 14.6):**
   Because $B^\top h = 0$, the lazy random-walk increments $\xi_t = h(X_t \to X_{t+1})$ satisfy $\mathbb{E}[\xi_t \mid X_t] = \frac{1}{2d}(B^\top h)_{X_t} = 0$, forming an exact martingale! Therefore all cross terms vanish identically:
   $$\mathbb{E}\bigl[(M_T^{(X)})^2\bigr] = \sum_{t=0}^{T-1} \mathbb{E}\bigl[\xi_t^2\bigr] = \frac{T}{2} \frac{\|h\|_2^2}{m} \quad (\text{under } e^* \sim \text{Unif}(E)).$$
   Together with a low-congestion closing path ($O(\frac{\log n}{\phi})$ congestion on a $d$-regular $\phi$-expander, e.g., static M1.0 overlay / Valiant routing), the global second-moment budget satisfies:
   $$\sum_{e \in E} V(e) = m \cdot \mathbb{E}_{e^* \sim \text{Unif},\, X, Y}[Z^2] \le \Gamma \cdot \|h\|_2^2, \qquad \Gamma = O\Bigl(\frac{\log^3 n}{\phi^3}\Bigr).$$

4. **$\ell_2^2$-Weighted Markov Calm-Edge Bound & Union Bound (`l2_weighted_markov_calm_edges` Thm 14.3 & `union_bound_good_and_calm_half_mass` Thm 14.4):**
   Defining variance-calm edges $\mathrm{calm} := \{e : V(e) \le 4\Gamma h_e^2\}$, Markov's inequality on $\sum_e V(e) \le \Gamma \|h\|_2^2$ proves $\mathrm{calm}$ captures **$\ge \frac{3}{4} \|h\|_2^2$**. By union bound with Thm 14.2, $\mathrm{good} \cap \mathrm{calm}$ captures **$\ge \frac{1}{2} \|h\|_2^2$**!

5. **Signed Paley–Zygmund Inverse-Polylog Hit Probability (`signed_paley_zygmund_cycle_hit`, Thm 14.5):**
   Conditioned on ANY $e^* \in \mathrm{good} \cap \mathrm{calm}$, $|\mathbb{E}[Z \mid e^*]| \ge \frac{3}{4}|h_{e^*}|$ and $\mathbb{E}[Z^2 \mid e^*] \le 4\Gamma h_{e^*}^2$, yielding:
   $$\Pr_{X, Y}\Bigl[|\langle g, C(e^*, X, Y) \rangle| \ge \frac{1}{4}|h_{e^*}| \ge \frac{1}{8}\Bigr] \ge \frac{1}{16 \Gamma} = \Omega\Bigl(\frac{\phi^3}{\log^3 n}\Bigr)!$$
   Combining with $\Pr[e^* \in \mathrm{good} \cap \mathrm{calm}] \ge \frac{1}{2}$ yields unconditional single-sample success probability **$\ge \frac{1}{32 \Gamma} = \Omega(\frac{\phi^3}{\log^3 n})$** (boosted to $1 - n^{-10}$ in $O(\frac{\log^4 n}{\phi^3})$ samples, each of length $O(\frac{\log n}{\phi^2})$)!

---

## 2. Empirical Verification ([verify_stage2A2b_full_sketch_oracle.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_stage2A2b_full_sketch_oracle.py))

### Test 1: Martingale Variance Identity & Single-Sample Cycle Hit Rate ($10^5$ Gradient + $20\times$ Spikes)
| Scale $(n, m, T)$ | $\|B^\top h\|_\infty$ | Empirical $\mathbb{E}[M_T^2]$ vs $\sum_t \mathbb{E}[\xi_t^2]$ (Exact Theo) | 1-Sample $\Pr(\|Z\| \ge \|h_{e^*}\|/4)$ | 1-Sample $\Pr(\|Z\| \ge \tau/4)$ |
|---|---|---|---|---|
| $n=120, m=355, T=20$ | `3.4e-09` | `35.26` vs `36.71` (`36.77`) | **`81.2%`** | **`96.2%`** |
| $n=400, m=1193, T=24$ | `4.2e-09` | `18.35` vs `18.28` (`16.77`) | **`82.6%`** | **`97.5%`** |

### Test 2: Real Explicit Linear-Sketch $\ell_2$-Sampler (JST Exponential-Race + CountSketch $(S P) g$) in $\ell_1$-IPM
| Scale $(n, m)$ | Sketch Dim | Real-Sketch Hit Rate ($\|h_{e^*}\| \ge 0.5$) | IPM Gap Drop (80 steps) |
|---|---|---|---|
| $n=120, m=357$ | `5 x 48 = 240` | **`80 / 80 (100.0%)`** | `30.496 -> 29.675 (-2.7%)` |
| $n=400, m=1196$ | `5 x 48 = 240` | **`80 / 80 (100.0%)`** | `89.828 -> 89.122 (-0.8%)` |

---

## 3. Concrete Next Steps (Exact Roadmap to Close Stage 2A Before Stage 2B)

With the **oblivious** Stage 2A.2b Hodge + $\ell_2$-Sampling + Martingale Cycle Extraction proof now **100% closed** (including full inverse-polylog success probability and end-to-end witness normalization), there is **ONE AND ONLY ONE** remaining wall blocking a complete adaptive $O(m \cdot \mathrm{polylog}\,n)$ Stage 2A theorem:

1. **Primary Attack (Adaptive Robustness of Stage 2A.2b — The Single Remaining Stage 2A Wall):**
   - **Honest Barrier:** A fixed JST linear sketch $(S P) g$ of dimension $k = O(\mathrm{polylog}\,n)$ is vulnerable to adaptive queries after $O(k)$ queries (Hardt–Woodruff), while generic DP requires $\Omega(\sqrt{m})$ sketch copies.
   - **Two Concrete Escape Attacks to Test Next:**
     - **Attack 1 (IPM-Specific Hidden Stable-Flow / Lazy-Sketch Refresh):** Notice that in our Test 2 above (`n=400`), over 80 IPM steps **zero edges** crossed their 10% slack threshold (`edge_updates = 0`) because the flow step along a length-$O(\log n)$ cycle only changes each edge by $O(1/\log n)$! More deeply, in $\ell_1$-IPM, the total $\ell_2$ movement of the flow across a phase is bounded by the IPM potential! Can we bound the **total adaptive sketch queries that actually leak sketch randomness** (or use **Independent Random-Walk Cycle Randomness** to mask the sampled edge $e^*$, since the IPM step depends on $C(e^*, X, Y)$ and ONLY reveals 1 bit per updated edge)?
     - **Attack 2 (Derandomizing / Replacing the $\ell_2$-Sketch with Deterministic/Adaptive Edge Selection):** Check whether combining our **Deterministic Euler-Shift** (Module 12) + **Expander Cut-Discharge** (Thm 12.3) can serve as a deterministic fallback whenever the sketch is refreshed!
2. **Full 5-Op Accounting Before Stage 2B:**
   - Formally prove and account for all 5 operations (`UpdateGradient`, `UpdateLength`, `Query`, `Push`, `Detect`) on unweighted/bounded-length $\phi$-expanders — including **exact preprocessing cost** of $(S P)$ ($k = O(\mathrm{polylog}\,n)$ static Laplacian solves = $\tilde{O}(m)$), **exact refresh cost**, and **precision / numerical stability** — before advancing to **Stage 2B (weighted lengths $\ell_e \in [1, \mathrm{poly}(n)]$)**.
