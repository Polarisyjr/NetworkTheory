# Track A Module 11: Complete Truncated Dyadic Sweep Proof & Honest Final Scope Ledger

**Lean 4 Module 9:** [TrackA_TruncatedDyadicSweep_Complete.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/lean_proofs/TrackA_TruncatedDyadicSweep_Complete.lean) (**6 new theorems**, bringing Track A to **9 modules, 54 machine-checked algebraic/calculus theorems**, 0 errors, 0 warnings, 0 `sorry`, pure standard axioms `[propext, Classical.choice, Quot.sound]`).  
**Live Empirical Verification:** [verify_trackA_signed_ippr_complete.py](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/experiments/verify_trackA_signed_ippr_complete.py) (Test 5) & [verify_trackA_routeB_integration.py](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/experiments/verify_trackA_routeB_integration.py) (corrected Test 3).

---

## 1. Closing the Final Proof Gap of `Vertex-Split Signed-IPPR-EP`: Truncated Dyadic Sweep via Large-to-Small Induction

An external referee identified two genuine gaps in Module 5's dyadic sweep claim (Theorem A5.5):
1. **Truncation Gap:** A scale-$s$ sweep only inspects prefixes of volume $O(2^s)$, yet the global maximum $v^\star$ of $I_{\text{exact}}(v) - H_{\text{sym}}(v)$ could lie at $v^\star > 2^s$ where the scale-$s$ sweep never checked conductance.
2. **Between-Sweep Drift Gap:** Under the old trigger $\Delta_k \le \frac{\phi\alpha}{16} 2^k$, exact PageRank mass can drift by $\frac{\Delta_k}{\alpha} \approx 0.125\phi v$ between sweeps — swamping the `0.020 φ·v` margin between `0.605φ` and `0.625φ`.

### Exact Fix & Complete Proof

Let $L_{\text{sc}} := \lceil \log_2 V \rceil \ge 1$, $\psi = \frac{\phi}{4}$, $\alpha = \frac{\phi^3}{800 \ln(e V)}$, $\varepsilon = \frac{\alpha}{4}$, $C = \frac{24\alpha}{\psi^2}$, with Periodic Static Reset whenever $M_{\text{tot}} \ge \frac{\phi}{8} V$ (Thm A8.4).

1. **Exact Per-Unit $\ell_1$-Drift of $p_{\text{exact}}$:**
   - One edge deletion shifts $s_0$ by $\le 2$ and $p_{\text{old}}(M' - M)$ by $\le 1$ in $\ell_1$, giving $\|p_{\text{new}} - p_{\text{old}}\|_1 \le 2 + \frac{1-\alpha}{\alpha} \le \frac{2}{\alpha}$.
   - One vertex split $u \to (u_1, u_2)$ (lifting $p_{\text{old}}$ proportionally to $\tilde{p}$, which preserves $I_{\tilde{p}} \equiv I_{\text{old}}$ identically!) introduces $\|s_0' - \tilde{s}_0\|_1 \le 3 d_2$ and $|\Delta_{\text{in}}| \le d_2$, giving $\|p_{\text{new}} - \tilde{p}\|_1 \le 3 d_2 + \frac{2(1-\alpha)}{\alpha} d_2 \le \frac{4}{\alpha} d_2$.
   - Pruning a cut $S^\star$ of volume $v_P$ deletes $|\partial(S^\star)| \le \frac{\phi}{4} v_P$ boundary edges and shrinks $V$ by $v_P$, shifting $C f_{\text{sym}}(V, v)$ by at most $0.48\phi \cdot (V - V')$. Adding $+v_P$ to every counter $C_k$ absorbs both boundary deletions and volume shrinkage.

2. **Tightened Trigger & Lifted Barrier (`Thm A9.1` & `Thm A9.2`):**
   - Trigger scale $s \in \{0, \dots, L_{\text{sc}}\}$ whenever its counter $C_s$ reaches:
     $$\tau_s := \frac{\phi \alpha}{600 \cdot L_{\text{sc}}} \cdot 2^s,$$
     sweeping prefixes $S_j$ while **$\mathrm{vol}(S_j) \le 2^{s+1}$** (cost $O(2^s)$).
   - Define step budget $\eta_{\text{step}} := \frac{0.015}{L_{\text{sc}}}$, scale offset $\eta_s := (L_{\text{sc}} - s)\eta_{\text{step}} \in [0, 0.015]$, and lifted barrier:
     $$H_{\eta_s}(v) := \left(\frac{M_{\text{tot}}}{V} + \eta_s \phi\right) v + C f_{\text{sym}}(V, v).$$
   - **Large-to-Small Induction:** For every larger scale $k \ge s + 1$, since the last scale-$k$ sweep, $\Delta_k < \tau_k$, so on $[2^{k-1}, \min(2^k, V)]$ (`Thm A9.1`):
     $$I_{\text{exact}}(v) \le H_{\eta_k}(v) + \frac{4}{\alpha}\Delta_k + \frac{1}{10000}\frac{\phi}{L_{\text{sc}}} v \le H_{\eta_k + \eta_{\text{step}}}(v) \le H_{\eta_s}(v).$$
     Hence **$I_{\text{exact}}(v) \le H_{\eta_s}(v)$ ALREADY holds on all of $[2^s, V]$!**

3. **Truncated Maximum Principle on $(0, 2^s)$ Including Giant-Vertex Boundary (`Thm A9.3`–`A9.5`):**
   - Suppose $\delta = \max_{v \in [0, V]}(I_{\text{exact}}(v) - H_{\eta_s}(v)) > 0$. By the upper-region bound above, $\delta$ must be attained at a breakpoint $v^\star \in (0, 2^s)$, bracketed by consecutive computed prefixes $v_1 = \mathrm{vol}(S_{k-1}) \le v^\star \le \mathrm{vol}(S_k) = v_2$ with $v^\star = (1-\theta)v_1 + \theta v_2$.
   - **Subcase 2a ($v_2 \le 2^{s+1}$):** Both $S_{k-1}$ and $S_k$ were checked by the scale-$s$ sweep ($\Phi > \psi$). Since $\eta_s \phi v^\star \ge 0$ only strengthens the source-excess bound $s_0(w) - (\frac{M_{\text{tot}}}{V} + \eta_s\phi)v^\star \le \bar{v}^\star$, `Thm A9.5` yields `False`.
   - **Subcase 2b ($v_2 > 2^{s+1}$, giant vertex $u_k$ of degree $> 2^s$):** Here $v_2 > 2 v^\star$ and $v^\star < V/2$. Using mixing **only** at $S_{k-1}$ and the trivial zero-mixing bound $(p_{\text{exact}} M')(S_k) \le I_{\text{exact}}(v_2) \le H_{\eta_s}(v_2) + \delta$ at $S_k$:
     - **Regime (i) ($v_1 \ge \frac{3}{4} v^\star$):** `Thm A9.3` proves $1 - \theta \ge \frac{4}{5}$, so $(1-\theta)\frac{\psi^2}{4}v_1 \ge \frac{3}{20}\psi^2 v^\star > \frac{\psi^2}{8} v^\star$ even ignoring Jensen!
     - **Regime (ii) ($v_1 < \frac{3}{4} v^\star$):** `Thm A9.4` proves the Jensen entropy gap of $v\ln(V/v)$ on $[\frac{3}{4}v^\star, 2v^\star]$ alone equals $\frac{1}{5}\ln\frac{27}{16} v^\star \ge \frac{11}{135} v^\star \ge \frac{\psi^2}{8} v^\star$ for all $\psi \in [0, 1/4]$ (`10.4x` margin, zero mixing at $v_2$!).
     - In both regimes, `AvgF <= F0 - (ψ^2/8)*vbar`, so `Thm A9.5` yields `False`!

4. **Final Contradiction & Work (`Thm A9.6`):**
   - At any sparse cut $A$ with $\mathrm{vol}(A) \in [2^{s-1}, 2^s]$ and $\Phi(A) \le \frac{\phi\alpha}{4}$:
     $$0.625 \phi v_A \le I_{\text{exact}}(v_A) \le H_{\eta_s}(v_A) \le (0.125 + 0.015 + 0.480)\phi v_A = 0.620 \phi v_A \implies \mathrm{False}!$$
   - Between scale-$s$ sweeps, $\Delta_s < \frac{\phi\alpha}{600 L_{\text{sc}}} 2^s$, so $\Phi(A)$ drops by $< \frac{\phi\alpha}{300 L_{\text{sc}}} \ll \frac{\phi\alpha}{8}$, certifying **$\Phi(A) > \frac{\phi\alpha}{8}$ at every microsecond!**
   - Total failed-sweep work across all $L_{\text{sc}}$ scales: $\le \frac{1200 L_{\text{sc}}^2}{\phi \alpha} (M_{\text{inj}} + \mathrm{vol}(P)) = O(\frac{\log^3 n}{\phi^5}) M_{\text{inj}} \ll O(\frac{\log^3 n}{\phi^9}) M_{\text{inj}}$ (dominated by push work!).

---

## 2. Completely Honest Final Scope & Caveats Ledger for Track A

To eliminate every remaining overclaim across Modules `00`–`10`, here is the **exact, strictly defensible ground truth** of Track A:

| Area | What IS Rigorously Proved & Self-Contained | What Is NOT Claimed / Known Caveats |
| :--- | :--- | :--- |
| **`Vertex-Split Signed-IPPR-EP` (Core Contribution)** | Complete 20-line deterministic adaptive expander pruning primitive without push-relabel (`03`, `04` Thms A4.1–A4.2, `05` Fix B/C, `08`, `10`, `11`): leak-free $O(d_2)$ vertex splits, cut-projection, telescoping pruned volume $\frac{4}{3\phi}(2k_{\text{del}}+4\sum d_2)$, Periodic Reset Rule, non-regular symmetric entropy maximum principle, and large-to-small truncated dyadic sweep certifying $\Phi > \Omega(\phi^4/\log n)$ at every microsecond in $O(\log^3 n / \phi^9)$ push work per update unit. | Surviving conductance $\Omega(\phi^4/\log n)$ and push work $O(\log^3 n / \phi^9)$ are **asymptotically worse** in $\phi$ than SW19's $\Omega(\phi)$ and $\tilde{O}(1/\phi^2)$ (still $\mathrm{polylog}(m)$ when $\phi = 1/\mathrm{polylog}(m)$). |
| **End-to-End Adaptive Max-Flow (`Route B`, `09`)** | Accounting blueprint for plugging `Vertex-Split Signed-IPPR-EP` into `CKLPGS22` in place of SW19; corrected A7.4 proves zero gradient loss under **$\ell_1$-average stretch** (not per-edge worst-case stretch). | **NOT a new end-to-end max-flow framework** and **does NOT eliminate `KMPG24` via `KMZ25`** (`KMZ25` does not use expanders and relies on dynamic APSP on `KMPG24`-style core graphs). Three `CKLPGS22` §5 integration checks remain open: exact §5 split contract, embedding length/congestion under $\phi^4/\log n$, and dynamic insertions of promoted boundary edges into Layer $\ell+1$. |
| **Oblivious `VT-BRT` (`01`–`02`)** | Clean oblivious-adversary dynamic min-ratio cycle oracle ($1$ tree/level, exact `Detect()` mass conservation). | Does **not** imply exact max-flow (real $\ell_1$-IPM is adaptive) and overlaps with `FGH21` for oblivious decremental LDD. |
| **Single-Level Core-Graph Sparsification (`06`–`07`)** | Constructive fast-path algorithms (`BundleIndex`, `TreeRepair`, `Epoch Certificate`) + sharp lower bounds (`06` $K_{a,r}$ tree-shattering & greedy $\Omega(mb)$; `07` Barriers A7.1–A7.3 refuting `DynamicTreeRepair` and `05` Fix A's $H_X$-only monitoring). | Clarifying `07` vs `09`: Attack 6B (`07`) refuted `05` Fix A (which monitored subsampled $H_X$ only, giving `d2^H = 0`); `09` defeated Attack 6B only by abandoning `05` Fix A and running `Signed-IPPR-EP` on full $X$. |
| **Lean 4 & Older Python Tests** | 9 Lean 4 modules (54 theorems, 0 sorry, 0 warnings, standard axioms) verify all **algebraic, calculus, curvature, drift, and amortization cores**; `verify_trackA_signed_ippr_complete.py` (5 tests) and C++17 suites (`verify_trackA_bundle_repair.cpp`, `verify_trackA_routeA_attacks.cpp`) strictly verify live behavior. | Lean 4 theorems do **not** formalize full finite-graph state-transition semantics (some theorems such as A7.1, A7.5, A8.2 take graph-level invariants as explicit hypotheses); older `03` Test 1 first triggered on an isolated vertex and older `05` recourse test had small graph where $H_X \approx X$ (superseded by `verify_trackA_signed_ippr_complete.py` and `06`/`07` C++17 suites). |
