# Phase 4: Route B — Structural Barriers Against Replacing the Recursive Data Structure Skeleton

In Route B we attacked Escape Hatches **EH-2** (same-scale recursion with $(1+O(1/d))$ loss per level) and **EH-3** (flat / $O(\log\log n)$-level non-recursive dynamic linear routing).

---

## 1. Unconditional Static Barrier Killing EH-2 (Primal & Dual Contrast with $\ell_2$)

We established a sharp geometric separation between $\ell_2$ (Laplacians) and $\ell_1$ (Primal Min-Ratio Cycle & Dual Min-Ratio Cut) for same-scale recursive vertex sparsification ($m_{i+1} \le m_i / k$, depth $d = \Theta(\log m / \log\log m)$):

### 1.1 Primal ($\ell_1$ Metric / Path-Length Vertex Sparsifiers)
To avoid $m^{o(1)}$ across $d = \Theta(\log m / \log\log m)$ levels, each level must shrink the edge count from $m_i$ to $m_{i+1} = O(n_{i+1} \cdot \mathrm{polylog}(n))$ while incurring multiplicative stretch $\gamma_i \le 1 + O\!\left(\frac{(\log\log m)^2}{\log m}\right)$.

**Information-Theoretic Obstruction (Erdős Girth / Subgraph Incompressibility):**
- Unconditionally (via Ramanujan / Lazebnik–Ustimenko–Woldar high-girth graphs with $m_i = \Omega(n_{i+1}^{1 + c/\gamma_i})$ edges of girth $> \gamma_i$), any graph $H$ preserving pairwise distances within stretch $\gamma_i$ with $O(n_{i+1} \cdot \mathrm{polylog}(n))$ edges **must** have
  $$
  \gamma_i = \Omega\!\left(\frac{\log n_{i+1}}{\log\log n_{i+1}}\right).
  $$
- Even for stretch $< 3$ on subgraphs of $K_{t/2, t/2}$ (girth $4$, $t^2/4$ bits of entropy), any distance-preserving graph (even with arbitrary Steiner vertices!) must encode all $t^2/4$ bits, requiring $\Omega(t^2 / \log t)$ edges.
- Therefore, **any** $d$-level same-scale recursive sparse metric-sparsifier hierarchy with shrinking factor $k = m^{1/d}$ is locked at:
  $$
  \min_{d \ge 1} \max\!\left(m^{1/d},\; \Omega\!\left(\frac{\log m}{\log\log m}\right)^d\right) = \exp\!\left(\Omega\!\left(\sqrt{\log m \cdot \log\log m}\right)\right) = m^{o(1)}.
  $$

### 1.2 Dual ($\ell_1$ Vertex Cut Sparsifiers)
Although Benczúr–Karger provides $(1+\varepsilon)$-approximate *edge* cut sparsifiers of size $O(n \log n / \varepsilon^2)$, same-scale recursion requires **vertex** cut sparsifiers (shrinking $n$ vertices to $t$ terminals):
- Without Steiner vertices, the **Makarychev–Makarychev (STOC 2010)** lower bound forces cut distortion $\gamma = \Omega(\sqrt{\log t} / \log\log t)$, again locking $d$-level recursion at $m^{o(1)}$.
- With Steiner vertices, exact mimicking networks require $2^{\Omega(t)}$ size, and whether even $\mathrm{poly}(t, 1/\varepsilon)$-size $(1+\varepsilon)$-mimicking networks exist for general graphs remains open.

### 1.3 Why $\ell_2$ (Laplacian Solvers) Escapes This Barrier
Only in $\ell_2$ (quadratic forms) does the **Schur complement** eliminate vertices with **exact** distortion ($1.000$), while Spielman–Srivastava sparsifies the resulting dense Schur complement to $O(t \log t / \varepsilon^2)$ edges with $(1+\varepsilon)$ distortion. Setting $\varepsilon = 1/O(\log n)$ across $d = O(\log n)$ levels yields $(1 + 1/\log n)^{O(\log n)} = O(1)$ total distortion — explaining why Laplacian solvers run in $O(m \cdot \mathrm{polylog}(n))$ whereas $\ell_1$ same-scale recursion stalls at $m^{1+o(1)}$.

---

## 2. Testing EH-3: Doubly-Exponential Shrinking ($d = O(\log\log n)$) & Flat Dynamic Routing

### 2.1 Bypassing the Stretch Side via $d = O(\log\log n)$ Levels — and Hitting the Local-Update Wall
Choosing $n_{i+1} = n_i^{1/2}$ with a **constant-stretch** ($5$-spanner, $r = 3$) reduction gives $m_{i+1} = O(n_{i+1}^{4/3}) = O(n_i^{2/3}) \ll n_i^{4/3} = m_i$! Across only $d = O(\log\log n)$ levels, the total stretch is
$$
5^{O(\log\log n)} = (\log n)^{O(\log 5)} = \mathrm{polylog}(n),
$$
**completely bypassing the Erdős girth stretch barrier!**

However, on the **update-time side**, global periodic rebuilding of level $0$ every $n_1 = n^{1/2}$ updates costs $\Omega(m / n^{1/2}) = \Omega(\sqrt{m})$ amortized time. Avoiding global rebuilds requires **local** maintenance of size-$n^{1/2}$ clusters in $\mathrm{polylog}(n)$ amortized time:
- If clusters are $\phi$-expanders ($\phi = 1/\mathrm{polylog}(n)$), splitting a size-$n^{1/2}$ cluster requires $\Omega(\phi n^{1/2})$ deletions, amortizing rebuild cost to $O(1/\phi) = \mathrm{polylog}(n)$.
- **Obstruction:** On low-expansion graphs (paths, 2D/3D grids, bounded-separator graphs), $\phi$-expander decomposition cuts clusters down to size $O(1/\phi) = \mathrm{polylog}(n)$ (forcing $d = \Theta(\log n / \log\log n)$ levels again!), while size-$n^{1/2}$ clusters can be split by $O(1)$ to $O(n^{1/4})$ deletions.

### 2.2 Why Buffering Monotone Oracles Re-Creates $m^{o(1)}$
- **Decremental + Insertion Buffer $B$ (size $b$):** Forming the virtual tree $H_B = T_{\text{dec}}|_{V(B)} \cup B$ preserves distances up to $\kappa$ with $O(b)$ edges, but balancing $O(m/b)$ global flush cost against $O(b)$ buffer maintenance gives $\Omega(\sqrt{m})$; recursing $d$ levels of buffers multiplies stretch to $\kappa^d$ against $m^{1/d}$ update time (recovering FGH21's $m^{o(1)}$ bound).
- **Incremental + Deletion Buffer $D$ (size $b$):** Requires $b$-fault-tolerant routing on $G_{\text{inc}}$, hitting the exact same $\min_d \max(m^{1/d}, \gamma^d)$ trade-off.

### 2.3 History-Independent LDD Recourse Lower Bound (Even Against Oblivious Adversaries)
On two $n/2$-vertex cliques $A, B$ with random shifts $\delta_{c_A} = 10, \delta_{c_B} = 5$, repeatedly inserting and deleting the single bridge edge $(c_A, c_B)$ forces any history-independent random-shift LDD to change $\Omega(n)$ vertex cluster assignments per update ($\Omega(mn)$ total recourse). While `link`/`cut` avoids renaming on two cliques, maintaining low tree-stretch under arbitrary alternating insertions/deletions on general sparse graphs ($m = O(n)$) remains open even against oblivious adversaries.

### 2.4 Contrast with HDT01 Dynamic Connectivity/MST & Dynamic Spanners
- **HDT01 ($O(\log^4 n)$ dynamic MST):** Works because pushing the smaller component down a level ignores path hop-length / diameter; an MST can have $\Omega(n)$ stretch.
- **Dynamic $O(\log n)$-Spanners ($O(\mathrm{polylog}(n))$ amortized time):** Only reduce density $m \to \tilde{O}(n)$; they give zero leverage once $G$ is already sparse ($m = O(n)$).

---

## 3. Crystallized Core Open Problem of Route B

> **Core Open Problem $B^\star$ (Flat Dynamic Linear Routing on Sparse Unweighted Graphs):**
> Maintain a sparse unweighted graph $G = (V, E)$ ($m = O(n)$) under edge insertions and deletions, supporting a linear routing $R$ ($B^\top R = I$) with $\mathrm{polylog}(n)$ routing stretch and $\mathrm{polylog}(n)$ amortized update time (together with $\mathrm{polylog}(n)$-time min-ratio cycle extraction under dynamic gradients).
> *Note:* Even maintaining a $\mathrm{polylog}(n)$-stretch distance oracle / tree embedding in $\mathrm{polylog}(n)$ amortized update time on sparse unweighted graphs against an **oblivious** adversary is currently open.
