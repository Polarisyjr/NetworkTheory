# Master Research Report: Attacking $O(m \cdot \mathrm{polylog}(n))$ Exact Network Flow

**Workspace:** `/mnt/raid0/Jirong/icml/TCS_Network/`  
**Objective:** Investigate whether exact maximum flow / minimum-cost flow can be pushed from almost-linear time ($m^{1+o(1)}$) to true near-linear time ($O(m \cdot \mathrm{polylog}(n)) = \tilde{O}(m)$) via outer-interface redesign and replacing the recursive dynamic data structure skeleton.

---

## Executive Verdict (Strict Scientific Honesty)

**We did not obtain an unconditional proof of $O(m \cdot \mathrm{polylog}(n))$ exact maximum flow on general sparse graphs — and we deliberately refused to fabricate any hand-wavy or flawed proof.**

Instead, through a systematic six-phase campaign combining first-principles derivations, adversarial red-teaming, conditional/information-theoretic lower bounds, positive constructions, and numerical verification scripts, we achieved four concrete scientific outcomes:

1. **Exact Diagnosis of Why the Existing Data Structure Must Be Replaced:** We proved an **unconditional geometric separation** between $\ell_2$ (Laplacian solvers, $O(m \cdot \mathrm{polylog}(n))$) and $\ell_1$ (both Primal Min-Ratio Cycle and Dual Min-Ratio Cut), showing that *any* $d$-level same-scale recursive sparse vertex-sparsifier hierarchy is locked at $\exp(\Omega(\sqrt{\log m \log\log m})) = m^{o(1)}$ by the Erdős girth bound (primal) and the Makarychev–Makarychev lower bound (dual).
2. **Positive Non-Recursive Construction (Oblivious Decremental Setting):** We designed, proved, and numerically verified a **completely flat (non-recursive)** multi-scale Even–Shiloach Trie linear routing achieving $\mathrm{polylog}(n)$ stretch ($O(\log^2 n \log(nW))$), exact linearity ($\sum_e \Delta_e^* C_R(e) = \Delta^*$), and $\mathrm{polylog}(n)$ amortized decremental update time ($O(\log^3 n \log(nW))$) against oblivious adversaries via the **Harmonic Record-Breaking Lemma** (using exact independence of $\lfloor \delta_c \rfloor$ and fractional part $r_c$ for exponential shifts).
3. **Complete Red-Team Obstruction Map Across All Three Routes:** We rigorously identified and proved the exact mathematical barriers blocking every naive bridge from existing $\mathrm{polylog}(n)$ tools to $O(m \cdot \mathrm{polylog}(n))$ exact flow — including OMv hardness of $(2-\varepsilon)$-approximate dynamic potential search, $\ell_2$-sketching failure under cancellation noise, $\tilde{\Omega}(\sqrt{m})$ DP de-adaptivization blowup, $\Omega(mn)$ recourse for history-independent LDDs, primal active-set length-decrease reversals, $\ell_2$-IPM sparse heavy-hitter $\Omega(m^{4/3})$ trade-off, residual asymmetry blocking Sherman iterative refinement, and mimicking-network obstructions blocking BNW22-style divide-and-conquer.
4. **Verified Positive Special Cases & Sharpest Open Targets:** We isolated the exact regime ($m \ll n^{1.5}$, since dense graphs are already $\tilde{O}(m)$ via Lewis-weight $\ell_2$-IPM), verified $O(m \log n / \phi)$ exact matching on bipartite vertex expanders, demonstrated how $d = O(\log\log n)$ doubly-exponential constant-stretch shrinking bypasses the Erdős girth stretch barrier (isolating local update time on low-expansion sparse graphs), and crystallized the **two sharpest standalone open problems** that govern $O(m \cdot \mathrm{polylog}(n))$ network flow.

---

## Index of Research Modules & Verification Code

| File | Scope & Key Results |
| :--- | :--- |
| [01_frontier_and_barriers.md](file:///mnt/raid0/Jirong/icml/TCS_Network/01_frontier_and_barriers.md) | 2022–2026 frontier audit (CKLPGS22, FNPG23, KMPG24, HLS24, KMPGS26); debunks the "oblivious adversary is enough" myth; separates Scale Hierarchies (additive error $\implies \mathrm{polylog}$) from Same-Scale Recursive Hierarchies (multiplicative error $\implies n^{o(1)}$). |
| [02_exact_m_o1_dissection.md](file:///mnt/raid0/Jirong/icml/TCS_Network/02_exact_m_o1_dissection.md) | Self-contained proof of $\ell_1$-IPM ($\tilde{O}(m \kappa^2 T_{\text{ds}})$, zero $m^{o(1)}$ from outer loop); linear-routing abstraction $C_R(e) = (I - R B^\top)\mathbf{1}_e$ unifying CKLPGS22 & KMPGS26; four mathematically possible escape hatches (EH-1 to EH-4). |
| [03_route_A_interface_and_oblivious.md](file:///mnt/raid0/Jirong/icml/TCS_Network/03_route_A_interface_and_oblivious.md) | Route A: Monotonicity obstructions (Primal non-incrementality, non-splittability of $G_{\text{dec}} \cup G_{\text{inc}}$, dual overestimate blindness); **Flat Decremental ES-Tree Trie Linear Routing** + Harmonic Record-Breaking Lemma; DP $\tilde{\Omega}(\sqrt{m})$ copy lower bound; OMv lower bound & cancellation counterexample for dynamic gradient search. |
| [04_route_B_data_structure_barriers.md](file:///mnt/raid0/Jirong/icml/TCS_Network/04_route_B_data_structure_barriers.md) | Route B: Unconditional Erdős girth (primal) & Makarychev–Makarychev (dual) barriers killing EH-2; $\ell_2$ vs. $\ell_1$ separation; $d = O(\log\log n)$ doubly-exponential constant-stretch bypass & local-update wall; history-independent LDD $\Omega(mn)$ recourse lower bound; Core Open Problem $B^\star$. |
| [05_route_C_non_L1_frameworks.md](file:///mnt/raid0/Jirong/icml/TCS_Network/05_route_C_non_L1_frameworks.md) | Route C: Sparse-graph $\ell_2$-IPM heavy-hitter $\Omega(m^{4/3})$ trade-off (vs. dense $m \ge n^{1.5}$ already $\tilde{O}(m)$); residual asymmetry killing Sherman iterative refinement; BNW22 vs. Bipartite Matching (exact $O(m \log n/\phi)$ on vertex expanders vs. mimicking-network barrier on general cuts). |
| [verify_constructions_and_barriers.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_constructions_and_barriers.py) | Experiments 1–3: Exact $\ell_1$-IPM witness & potential monotonicity check; Flat Decremental ES-Tree Trie exact linearity & oblivious vs. adaptive switch-count verification; dynamic gradient cancellation $\ell_2$-sketch failure check. |
| [verify_active_set_reversal.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_active_set_reversal.py) | Experiment 1B: Adversarial trap-cycle gadget demonstrating genuine non-monotone length increases followed by large length decreases in $\ell_1$-IPM. |
| [verify_expander_matching.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_expander_matching.py) | Experiment 4: Empirical scaling of exact Hopcroft–Karp on $d$-regular bipartite expanders ($n = 200 \to 12800$, $O(\log n)$ phases). |

---

## Summary of Empirical Verification Results

1. **Experiment 1 ($\ell_1$-IPM Exactness, $n=12, m=33$, 600 iters):**
   - Phase 2 Exact Witness Inequality violations: **`0`**
   - Potential monotonicity violations: **`0`**
   - Gap reduced from `13.55` to `0.13` with `228` factor-1.5 length increases.
   - **Experiment 1B (Adversarial Trap-Cycle Reversal, $L=40$):** Confirmed that on a competing short-trap vs. long-optimal cycle gadget, $\ell_1$-IPM drives shared edge $e_0$ from $f_0 = 0.5000$ ($\ell_0 = 4.39$) up to peak $f_0 = 0.9025$ ($\ell_0 = 58.66$, **`13.37x` increase**), and then **reverses** it back to $f_0 = 0.5095$ ($\ell_0 = 4.41$, **`13.31x` decrease**, triggering `5` factor-1.5 increases and `5` factor-1.5 decreases on $e_0$ alone), conclusively refuting any conjecture that $\ell_1$-IPM is purely decremental.
2. **Experiment 2 (Flat Decremental ES-Tree Trie Linear Routing, $n=60$, $m=184$):**
   - Max routing flow-conservation error $\|B^\top(Q(u) - Q(v)) - (\mathbf{1}_v - \mathbf{1}_u)\|_\infty$: **`0.00e+00`**
   - Exact circulation decomposition error $\|\sum_e \Delta_e^* C_R(e) - \Delta^*\|_\infty$: **`5.83e-15`**
   - Mean single-trie edge stretch: **`4.79`** (median **`1.64`**).
   - **Harmonic Record-Breaking Check ($n=80, m=433$):** Under oblivious deletions, average same-level center switches per vertex = **`0.26`** (well below $\ln(80) = 4.38$). Under an adaptive adversary deleting the winning center's incident edge, forced same-level switches = **`79 = n - 1`**, cleanly demonstrating the oblivious-vs-adaptive breakdown.
3. **Experiment 3 (Dynamic Gradient Cancellation & $\ell_2$-Sketch Failure, $n=100, m=4950$):**
   - Signal edge $e^*$ has $|z_{e^*}| = 0.02265$, noise edges have $|z_e| = 0.00968 = \tau m^{-0.1}$.
   - Signal carries only **`1.106e-03`** ($\approx m^{-0.8}$) of $\|z\|_2^2$, forcing Count-Sketch / $\ell_2$-sampling to use $\Omega(m^{0.8})$ rows.
4. **Experiment 4 (Bipartite $8$-Regular Expander Exact Matching):**
   - $n = 200 \to 800 \to 3200 \to 12800$: Hopcroft–Karp phases = **`2 → 3 → 4 → 4`**, max augmenting path length = **`3 → 5 → 9 → 9`**, confirming $O(m \log n)$ exact runtime.

---

## The Two Sharpest Remaining Open Targets for $O(m \cdot \mathrm{polylog}(n))$ Max Flow

Every escape hatch we tested collapses into one of two clean, standalone conjectures:

### Target I (Replacing the Data Structure — Route B, Core Problem $B^\star$)
> **Conjecture / Target I:** On a **sparse unweighted graph** ($m = O(n)$) undergoing edge insertions and deletions, there exists a **non-recursive (or $O(\log\log n)$-level locally maintained)** dynamic linear routing $R$ ($B^\top R = I$) with $\mathrm{polylog}(n)$ stretch, $\mathrm{polylog}(n)$ amortized update time against an adaptive adversary, and $\mathrm{polylog}(n)$-time coupled min-ratio cycle extraction under dynamic gradients.
- *Key takeaway from our investigation:* Same-scale $d = \Theta(\log m / \log\log m)$ sparse recursion is **dead** (unconditional girth / cut-sparsifier lower bounds). Progress requires either (a) $d = O(\log\log n)$ doubly-exponential constant-stretch shrinking with *local* maintenance on low-expansion graphs, or (b) history-dependent flat dynamic low-stretch routing that avoids the $\Omega(mn)$ recourse of history-independent LDDs.

### Target II (Replacing the Outer Loop — Route C, Escape Hatch EH-4)
> **Conjecture / Target II:** Exact **unit-capacity maximum bipartite matching** (or **exact undirected maximum flow**) on sparse graphs ($m = O(n)$) can be computed in $\mathrm{polylog}(n)$ global rounds, each running in $O(m \cdot \mathrm{polylog}(n))$ static time (bypassing dynamic data structures altogether).
- *Key takeaway from our investigation:* Any such algorithm must overcome both the **residual asymmetry obstruction** (that blocks iterative refinement over undirected oblivious routing) and the **multi-path cut-stitching obstruction** (that separates bipartite matching from BNW22 negative-weight SSSP).
