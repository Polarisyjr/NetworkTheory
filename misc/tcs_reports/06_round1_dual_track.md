# Round 1 Dual-Track Focused Attack: M1 (Track I) & M2-1 (Track II)

---

## Track I — Milestone M1: Fully Dynamic Sparse Unweighted Linear Routing (Oblivious Adversary)

### 1. Three-Way Obstruction Triangulation
1. **Merge-Only Obstruction (`merge_only_star_of_segments_obstruction`, Lean 4 verified):**
   On $k$ disjoint paths of length $> H/2$ attached to a hub $v^*$ via $k$ hub edges, any diameter-$\le H$ clustering that never splits existing clusters on edge insertion can include at most $1$ segment in $v^*$'s cluster, forcing $\ge k - 1$ hub edges to be cut (cut probability $\ge 1 - 1/k \to 1$).
2. **Topological Recourse Lower Bound for History-Independent Random-Shift LDDs (`star_topological_recourse_flip`, Lean 4 verified):**
   On the star $K_{1, k}$ (hub $v$, leaves $u_i$) plus external vertex $c_A$ with alternating bridge $(c_A, v)$, every leaf $i$ satisfying $\delta_v - 1 < \delta_{u_i} < \delta_{c_A} - 2$ strictly flips between CUT (absent bridge) and UNCUT (present bridge) on every single toggle of $(c_A, v)$ — proving $\Omega(mn)$ **topological edge recourse** even inside a Link-Cut Tree!
3. **Tree-Only Cut Splitting Obstruction:**
   Cutting a random tree edge on a spanning tree of an expander/grid can induce an $\Omega(m)$-edge cut in $G$, destroying $O(\log n / D)$ edge-cut probability.

### 2. Attack on the Promised $\phi$-Expander Subproblem (Micro-Target M1.0)
Isolating the cleanest subproblem inside M1 — maintaining a $\mathrm{polylog}(n)$-depth spanning tree on a **promised fully dynamic $\phi$-expander** ($\phi = 1/\mathrm{polylog}(n)$) in $\mathrm{polylog}(n)$ amortized time:
- **Recursive Expander-Pruning Test:** Ignoring insertions and running Even–Shiloach + Saranurak–Wang pruning on deletions causes tree depth to **add** across levels ($O(\log m \cdot \log n / \phi) = \mathrm{polylog}(n)$ — no stretch blowup!), **yet** pruning recourse $b = O(1/\phi)$ **multiplies** across $d$ levels as $(1/\phi)^d$, re-creating the $m^{o(1)}$ wall.
- **Shortcut-Edge Expander Counterexample:** Connecting two $3$-regular expanders by $n/(10\log n)$ paths of length $2\log n$ plus one direct edge $e_0$ preserves $\phi = \Theta(1/\log^2 n)$-expansion, yet random-root BFS has $\mathbb{E}_r[|T_{e_0}(r)|] = \Omega(n)$, while uniform spanning trees (USTs) have diameter $\Theta(\sqrt{n})$.

### 3. Sharpest Next Micro-Target on Track I
> **Micro-Target M1.0:** Fully dynamic $\mathrm{polylog}(n)$-depth spanning tree (or linear routing) on a **promised $\phi$-expander** ($\phi = 1/\mathrm{polylog}(n)$) in $\mathrm{polylog}(n)$ amortized time against an oblivious adversary — without recursive pruning recourse multiplication.

---

## Track II — Milestone M2-1: Sparse Exact Bipartite Matching in $\mathrm{polylog}(n)$ Static Rounds

### 1. Exact Self-Reducibility (`approx_to_exact_flow_rounds`, Lean 4 verified)
Exact Directed Max-Flow (and Exact Bipartite Matching) in $O(m \cdot \mathrm{polylog}(n))$ time is **strictly equivalent** to computing even a **$\mathrm{polylog}(n)$-approximate fractional $s$-$t$ flow** in a static directed graph in $O(m \cdot \mathrm{polylog}(n))$ time: after $T > \kappa \ln(2 F^*)$ rounds, residual deficiency drops below $1/2$.

### 2. Elimination of the Large-Flow Regime (`short_path_pigeonhole_and_blocking`, Lean 4 verified)
Whenever $F^* \ge m / \mathrm{polylog}(n)$, by pigeonhole at least $F^*/2$ edge-disjoint $s$-$t$ paths have length $\le L = \lceil 2m/F^* \rceil = \mathrm{polylog}(n)$, so $L$ phases of Dinic's blocking flow already route $\ge F^*/(2L) = F^*/\mathrm{polylog}(n)$ flow in $O(m \cdot \mathrm{polylog}(n))$ time.

### 3. Why Single-Commodity Directed Flow Still Hits Multi-Commodity Oblivious Routing
In Sherman's congestion-minimizing framework $\min_{f \ge 0} \|f\|_\infty + 2\|R(B^\top f - d)\|_\infty$, intermediate residual demands $b = B^\top f - d$ are arbitrary multi-commodity demands on $V$, invoking the $\Omega(\sqrt{n})$ directed oblivious routing lower bound even for single-commodity $s$-$t$ flow.

### 4. Sharpest Next Micro-Target on Track II
> **Micro-Target M2-1.0 (The Sparse Long-Path Directed Max-Flow Core):**
> Given a sparse directed unit-capacity graph $G = (V, E)$ ($m = O(n)$) promised to have $F^* = \Theta(\sqrt{n})$ edge-disjoint $s$-$t$ paths (each of length $\Theta(\sqrt{n})$), compute a fractional $s$-$t$ flow of value $\ge F^* / \mathrm{polylog}(n)$ in $O(m \cdot \mathrm{polylog}(n))$ time.
