# Phase 3: Route A — Outer-Interface Relaxation, Monotonicity, & De-Adaptivization

In Route A we tested whether redesigning the **outer IPM interface** (monotone/incremental lengths, obliviousization via DP, or separating geometry from gradient search) can unlock $O(m \cdot \mathrm{polylog}(n))$ max-flow using existing or flat $\mathrm{polylog}(n)$ data structures.

---

## 1. Monotonicity Analysis: Can IPM Emit Only Incremental or Decremental Updates?

### Obstruction A1 (Primal Non-Incrementality)
In any primal barrier method moving from an interior feasible flow $f^{(0)}$ ($s_e^{(0)} > 0$) to an exact optimal boundary flow $f^*$, every edge saturated at $f^*$ has $s_e(f^*) = 0$, hence $\ell_e(f^{(t)}) \to \mathrm{poly}(n, U)$. Therefore, primal $\ell_1$-IPM **must** increase $\ell_e$ by $\mathrm{poly}(n, U)$ factors on $\Omega(m)$ edges and **cannot** be purely incremental (ruling out direct plug-in of FNPG23 deterministic incremental APSP).

### Obstruction A2 (Non-Splittability of $G = G_{\text{dec}} \cup G_{\text{inc}}$)
Splitting edge updates into a purely decremental subgraph $G_{\text{dec}}$ (lengths only increase) and a purely incremental subgraph $G_{\text{inc}}$ (lengths only decrease) with separate linear routings $R_1, R_2$ fails algebraically: for a circulation $\Delta^* = \Delta_1^* + \Delta_2^*$ ($B^\top \Delta_1^* = -B^\top \Delta_2^* \neq 0$),
$$
\sum_{e \in G_1} \Delta_e^* C_{R_1}(e) + \sum_{e \in G_2} \Delta_e^* C_{R_2}(e) = \Delta^* - (R_1 - R_2)(B^\top \Delta_1^*) \neq \Delta^*.
$$
Indeed, neither $G_{\text{dec}}$ nor $G_{\text{inc}}$ need even be connected individually.

### Obstruction A3 (Dual Overestimate Blindness)
In dual min-ratio cut IPM, cut weights $w_e = 1/s_e^{\text{dual}}$ predominantly *increase* (incremental!) on non-cut edges as $s_e^{\text{dual}} \to 0$. However, maintaining a monotone-increasing overestimate $\tilde{w}_e \ge w_e$ (freezing $\tilde{w}_e$ whenever $s_e^{\text{dual}}$ increases during active-set changes) fails catastrophically: if an edge $e$ in the true min-cut temporarily approaches $s_e \approx 10^{-6}$ ($\tilde{w}_e = 10^6$) and later needs to be cut ($s_e \to 1$), the frozen overestimate permanently blinds the min-ratio cut oracle to $e$.

---

## 2. Positive Construction: Flat (Non-Recursive!) Decremental $\mathrm{polylog}(n)$ Linear Routing (Oblivious Adversary)

To test Escape Hatch EH-3 (replacing same-scale recursion with scale-only maintenance), we constructed and verified a **completely non-recursive** decremental linear routing data structure against an oblivious adversary.

### Construction (Multi-Scale Independent ES-Tree Trie)
Let $L = O(\log(nW))$ scales have $D_j = 2^j$. For each scale $j \in \{0, \dots, L\}$ independently:
1. Restrict to $G_{\le j} = \{e \in E : \ell_e \le D_j\}$, rounding $\ell_e$ up to multiples of $\varepsilon_j = \frac{D_j}{C \log^2 n}$ (integer weights in $\{1, \dots, C \log^2 n\}$).
2. Sample i.i.d. shifts $\delta_c^{(j)} \sim \mathrm{Exp}(\beta / D_j)$ with $\beta = \Theta(\log n)$. Split $\delta_c^{(j)} = \lfloor \delta_c^{(j)} \rfloor + r_c^{(j)}$, where by **memorylessness of the exponential distribution**, the integer part $\lfloor \delta_c^{(j)} \rfloor$ and fractional tie-breaker $r_c^{(j)} \in [0, 1)$ are **statistically independent**.
3. Maintain the decremental shortest-path forest (Even–Shiloach tree) $S_j$ of depth $H = O(\log^2 n)$ minimizing $\mathrm{dist}_{G_{\le j}}(c, v) - \delta_c^{(j)}$ (breaking integer ties by maximizing $r_c^{(j)}$). This partitions $V$ into clusters $\mathcal{P}_j(v) \in V$ of diameter $O(D_j \log n)$ with edge cut probability $\Pr[\mathcal{P}_j(u) \neq \mathcal{P}_j(v)] \le O(\ell_e \log n / D_j)$.
4. **Laminar Trie $T$:** Intersect all scales $\ge j$: a trie node $x_j$ is indexed by the tuple $(\mathcal{P}_L, \dots, \mathcal{P}_j)$, so its level-$j$ ES-tree center $r_{x_j} = \mathcal{P}_j$ is **immutable** over the entire lifetime of $x_j$.
5. **Witness Linear Routing $Q(v)$:** For each trie node $x$ (parent $y$ at level $k+1$), maintain a single witness vertex $w_x \in C_x$ and define the trie-edge route:
   $$
   \mathrm{Route}(x \to y) := P_{S_k}(r_x \to w_x) \;\oplus\; P_{S_{k+1}}(w_x \to r_y).
   $$
   Set $Q(v) := P_{S_0}(v \to r_{x_0(v)}) \oplus \bigoplus_{k=0}^{L-1} \mathrm{Route}(x_k(v) \to x_{k+1}(v))$, and $R(\mathbf{1}_v - \mathbf{1}_u) := Q(v) - Q(u)$.

### Verified Guarantees (Oblivious Decremental Setting)
- **Zero Contraction & Exact Linearity:** $Q(v) - Q(u)$ cancels identically above $\mathrm{lca}_T(u, v) = x_{j^*}$, routing a valid unit $u$-$v$ flow in $G$ of length $O(D_{j^*} \log n)$ using at most $2L$ ES-tree root paths (pushable in $O(\log(nW)\log n)$ time via $L$ Link-Cut Trees).
- **Expected Stretch:** By linearity of expectation across scales (geometric/additive error, no multiplicative blowup!):
  $$
  \mathbb{E}\big[\|L \cdot R(\mathbf{1}_v - \mathbf{1}_u)\|_1\big] \le \sum_{j=0}^L O\!\left(\frac{\ell_e \log n}{D_j}\right) \cdot O(D_j \log n) = O\!\left(\ell_e \log^2 n \log(nW)\right).
  $$
- **Total Update Time (Harmonic Record-Breaking Lemma):** Conditioned on the oblivious deletion sequence and all integer shifts $\{\lfloor \delta_c^{(j)} \rfloor\}$, for every vertex $u$ and integer level $M \in [-H, H]$, the set $A_t(u, M) = \{c : \mathrm{dist}_{G_t}(c, u) - \lfloor \delta_c^{(j)} \rfloor \le M\}$ shrinks monotonically. Since $\{r_c^{(j)}\}$ are i.i.d. independent of $A_t(u, M)$, the winning center $\arg\max_{c \in A_t(u, M)} r_c^{(j)}$ changes at most $H_n = O(\log n)$ times in expectation per level $M$, hence $O(H \log n) = O(\log^3 n)$ times per vertex at scale $j$. Total ES-tree work across all $L$ scales is $O(m \log^3 n \log(nW))$. Moreover, when a witness $w_x$ leaves $C_x$, only the single parent trie edge $(x, y)$ updates (not $x$'s children), preserving $O(\mathrm{polylog}(n))$ amortized trie maintenance.

### Red-Team Barriers Blocking Direct Plug-In to $\ell_1$-IPM
1. **Low-Hop Assumption (Self-Audit Correction, Round 4):** Step 1 (rounding $\ell_e$ up to $\varepsilon_j = D_j / (C \log^2 n)$ so ES-tree depth stays $O(\log^2 n)$) **only preserves distances of paths with $\le O(\log^2 n)$ hops**! On an unweighted path or 2D grid at scale $D_j = \sqrt{n}$, a $\sqrt{n}$-hop path of length $\sqrt{n}$ gets inflated to $\sqrt{n} \cdot \varepsilon_j = n / (C \log^2 n) \gg D_j$ (destroying the stretch bound); conversely, without rounding, the ES-tree has depth $\sqrt{n}$ and costs $O(m \sqrt{n})$ total work. Thus the flat ES-tree Trie gives $O(\mathrm{polylog}(n))$ decremental update time **only on graphs with $\mathrm{polylog}(n)$-hopbound shortest paths** (e.g., $\phi$-expanders or graphs equipped with a dynamic $\mathrm{polylog}(n)$-hopset). *(Note: our Lean 4 module `FlatTrie_Linearity.lean` formalizes exact flow conservation and LCA cancellation of `Q(v)`, which hold unconditionally.)*
2. **Decremental Only:** Length decreases violate ES-tree monotonicity.
3. **Oblivious Adversary Only:** Adaptive deletions break both the Record-Breaking Lemma and expected stretch.
4. **Gradient-Query Coupling (New Red-Team Finding):** Because the Trie $T$ and the ES-trees $S_k$ have different topologies, a single gradient update $g_{e'}$ on $e' \in S_k$ shifts $\mathrm{wt}_T(x \to y)$ for up to $\Omega(n)$ non-contiguous trie nodes $x$.

---

## 3. De-Adaptivization via Differential Privacy (Why Generic DP Wrappers Fail)

We analyzed wrapping an oblivious $\mathrm{polylog}(n)$ oracle in a Differential Privacy / adaptive-data-analysis wrapper (Beimel et al., STOC 2022) with $K$ independent copies:
- An $\ell_1$-IPM makes $Q = \tilde{\Theta}(m)$ adaptive queries, each returning a cycle whose edges immediately alter $(g^{(t+1)}, \ell^{(t+1)})$, leaking $\Omega(1)$ bits per step.
- By advanced composition and fingerprinting-code lower bounds (Hardt–Ullman 2014; Steinke–Ullman 2015; Beimel et al. 2022), any generic black-box DP wrapper surviving $Q = \tilde{\Theta}(m)$ adaptive queries requires $K = \tilde{\Omega}(\sqrt{Q}) = \tilde{\Omega}(\sqrt{m})$ copies, blowing up total runtime to $\tilde{\Omega}(m^{3/2})$.
- **Conclusion:** Generic DP de-adaptivization cannot bridge $Q = \tilde{\Theta}(m)$ queries. One must either reduce the number of adaptive rounds to $Q = \mathrm{polylog}(n)$ (Route C) or construct a deterministic / worst-case-stretch dynamic routing (Route B).

---

## 4. Dynamic Potential-Difference Search: OMv Hardness & Cancellation Obstruction

Isolating the gradient-query bottleneck on a **completely static unweighted expander** ($d_e = 1$, fixed tree $T$):
- **Conditional Lower Bound (Proved via uMv $\to$ Dynamic Potential Max):**
  - Maintaining exact (or even $\infty$-approx one-sided) $\max_{(u,v) \in E} (g_e + \pi_v - \pi_u)$ under point updates to $\pi_v$ requires $\Omega(\sqrt{m}^{1-o(1)})$ amortized update time under the OMv Conjecture.
  - Maintaining a $(2 - \varepsilon)$-approximation to undirected $\max_{(u,v) \in E} |g_e + \pi_v - \pi_u|$ is also OMv-hard ($\Omega(\sqrt{m}^{1-o(1)})$ amortized update time).
- **Gap Limitation of Elementwise uMv:** Because $|g_e + \pi_v - \pi_u|$ satisfies triangle inequality, elementwise uMv encodings ($\pi_u(x_u), \pi_v(y_v)$) cannot yield a multiplicative gap $> 5$.
- **Failure of Linear Sketching ($\ell_2$ Heavy Hitters) & Naive Triangle Inequality:** When $m - 1$ edges have $g_e + \pi_v - \pi_u = \pm \tau m^{-0.1}$ and one edge $e^*$ has $\tau$, $e^*$ carries only $m^{-0.8}$ of $\|z\|_2^2$ (invisible to Count-Sketch / $\ell_2$-sampling), while exact cancellation $g^{(0)} \approx -B\delta$ defeats naive separation of $|z^{(0)}|$ and $|B\delta|$.
- **Structural Insight:** This explains *why* CKLPGS22 had to couple the gradient search directly to a sparse-cut ($m/k$-crossing-edge) forest hierarchy — freezing internal edges so only $O(m/k)$ boundary edges propagate upward — which in turn triggers the $m^{o(1)}$ recursion barrier.
