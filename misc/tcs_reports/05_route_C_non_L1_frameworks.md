# Phase 5: Route C — Non-$\ell_1$, Hybrid, & $\mathrm{polylog}(n)$-Round Outer Frameworks

In Route C we attacked Escape Hatch **EH-4**: bypassing the $\tilde{\Theta}(m)$-iteration $\ell_1$-IPM entirely in favor of $\ell_2$-IPM, $\ell_p$-IPM, iterative refinement over $(1+\varepsilon)$ undirected solvers, or BNW22-style combinatorial divide-and-conquer.

---

## 1. $\ell_2$-IPM & Dynamic Schur Complements: Exact Source of the Sparse-Graph Wall

Because $\ell_2$ (Laplacians) *does* admit $(1+\varepsilon)$-approximate sparse vertex sparsifiers (Schur complements + Spielman–Srivastava), $\ell_2$-IPM avoids the Erdős girth barrier of Route B. Moreover:
- In **dense graphs** ($m \ge n^{1.5}$), Lewis-weight $\ell_2$-IPM (van den Brand et al., STOC 2021) **already achieves** $\tilde{O}(m + n^{1.5}) = O(m \cdot \mathrm{polylog}(n))$ exact minimum-cost flow!
- Thus the entire $O(m \cdot \mathrm{polylog}(n))$ open problem lives in **sparse/medium-density graphs ($m \ll n^{1.5}$, especially $m = \Theta(n)$)**.

### Why $\ell_2$-IPM Stalls on Sparse Graphs ($m = \Theta(n)$)
In sparse graphs, even Lewis-weight $\ell_2$-IPM requires $T = \tilde{\Theta}(\sqrt{m})$ iterations, with $\|\Delta r^{(t)} / r^{(t)}\|_2 = O(1)$ per step, so over a batch of $K$ steps up to $O(K^2)$ edges change resistance by a constant factor:
1. **Online Terminal Addition Cost:** Although a dyadic hierarchy of Schur complements of size $K_j^2$ rebuilt every $K_j$ steps would sum to $\sum_{j=0}^{\log\sqrt{m}} \frac{\sqrt{m}}{2^j} \cdot \tilde{O}(4^j) = \tilde{O}(m)$ *if terminals were known in advance*, the changed edges arrive **online**. Adding a terminal $v$ to $\mathrm{Sc}(L, C)$ online requires computing hitting distributions to $C$ (taking up to $\Omega(m)$ time on paths/expanders without further $m^{o(1)}$ / $m^{1/2-\delta}$ machinery).
2. **The $\ell_2$ Heavy-Hitter Detection Trade-Off:** Even with an exact linear system solver, each electrical flow step $\Delta^{(t)} = R^{-1} B x^{(t)}$ is dense on all $m$ edges. Over $K$ steps, $\|\sum_{\tau=1}^K \Delta^{(\tau)} / s\|_2 = O(K)$, so an edge violating $|\sum_{\tau=1}^K \Delta_e^{(\tau)} / s_e| \ge 0.1$ carries only $\Omega(1/K^2)$ of the $\ell_2^2$ energy.
   - Checking all $m$ edges explicitly every $K$ steps costs $\tilde{O}(m^{3/2} / K)$ total time.
   - Precomputing an $\ell_2$ heavy-hitter sketch of dimension $r = \Omega(K^2 \log n)$ on all $m$ edges costs $\Omega(m K^2)$ time.
   - Balancing the two hits $\min_K (m K^2 + m^{3/2}/K) = \Omega(m^{4/3})$ (the exact barrier behind Gao–Liu–Peng 2021's $m^{3/2 - \delta}$ bound before CKLPGS22 switched to $\ell_1$-IPM).

---

## 2. Iterative Refinement Over Undirected $(1+\varepsilon)$-Max Flow (Sherman 2017)

Sherman (2017) solves $(1+\varepsilon)$-approximate **undirected** max-flow in $O(m \cdot \mathrm{polylog}(n) / \varepsilon)$ time using oblivious routing / congestion approximators. Why cannot $O(\log(nU))$ rounds of iterative refinement turn this into **exact** undirected max-flow in $O(m \cdot \mathrm{polylog}(n))$ time?
- **Residual Asymmetry Obstruction:** After a single $(1+\varepsilon)$-approximate flow $f^{(1)}$ with $|f_e^{(1)}| \le u_e$, the residual box for $\Delta = f^* - f^{(1)}$ is $[-u_e - f_e^{(1)},\; u_e - f_e^{(1)}]$, which is **asymmetric** whenever $f_e^{(1)} \neq 0$ (edges with $f_e^{(1)} = u_e$ become strictly one-way directed edges!).
- Symmetrizing to $\tilde{u}_e = u_e - |f_e^{(1)}|$ permanently deletes saturated wrong-turn edges and destroys optimality.
- Solving the asymmetric residual graph is equivalent to **directed** max-flow, where oblivious routing suffers an unconditional $\Omega(\sqrt{n})$ competitive ratio lower bound (Hajiaghayi–Kim–Leighton–Räcke).

---

## 3. BNW22-Style Combinatorial Divide-and-Conquer on Bipartite Matching / Unit-Capacity Max Flow

We analyzed why Bernstein–Nanongkai–Wulff-Nilsen (FOCS 2022) achieves true $O(m \log^8 n)$ for **negative-weight SSSP** (1-unit min-cost flow), and where the exact same paradigm breaks on **exact maximum bipartite matching**:

### Positive Special Case (Verified): Exact Bipartite Matching on Vertex Expanders in $O(m \cdot \mathrm{polylog}(n))$
If $G = (L \cup R, E)$ is a bipartite $\phi$-vertex-expander ($|N(S)| \ge (1+\phi)|S|$ for all $|S| \le n/2$ on both sides, with $\phi = 1/\mathrm{polylog}(n)$), then for **every** non-maximum matching $M$, alternating BFS from an unmatched vertex $u_0 \in L$ expands by factor $(1+\phi)$ per step ($|S_k| \ge (1+\phi)^k$), reaching $> n/2$ vertices in $O(\frac{\log n}{\phi})$ steps; intersecting with the backward BFS from an unmatched $v_0 \in R$ guarantees a shortest augmenting path of length $\le O(\frac{\log n}{\phi})$. Hence standard Hopcroft–Karp terminates in $O(\frac{\log n}{\phi})$ phases and runs in **$O(m \log n / \phi) = O(m \cdot \mathrm{polylog}(n))$** total time!

### Why BNW22 Divide-and-Conquer Breaks on General Bipartite Graphs
- **In BNW22 (SSSP):** Recursive LDD achieves distortion $1.000$ inside each component (exact potentials), and stitching across the cut $E_{\text{cut}}$ only needs to repair a **1D shortest-path tree** (each shortest path crosses $O(\log n)$ cut edges in expectation $\implies O(\log^2 n)$ Dijkstra passes stitch the entire cut in $\tilde{O}(m)$ time).
- **In Max-Flow / Bipartite Matching:** After recursively solving exact matchings $M_1, M_2$ on components separated by a cut $E_{\text{cut}}$ of size $k$, up to $k$ **vertex-disjoint augmenting paths** must be routed simultaneously across $E_{\text{cut}}$ through the internal residual graphs of $G_1$ and $G_2$.
  - Hopcroft–Karp on the stitched residual graph still takes $O(m \sqrt{k})$ time (polynomial even for planar separators $k = \sqrt{n}$!).
  - Compressing the internal multi-path residual connectivity of $G_1, G_2$ onto the $k$ boundary terminals is precisely constructing a **vertex cut sparsifier / mimicking network on $k$ terminals** — looping directly back to the exact static barrier of Route B!
- *(Contrast with Planar Graphs: Borradaile–Klein achieves $O(n \log n)$ exact max-flow precisely because planar max-flow dualizes to a 1D shortest path in the planar dual graph, which does not exist in non-planar graphs.)*
