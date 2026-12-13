# Phase 1: Frontier Audit & Exact Landscape of $O(m \cdot \mathrm{polylog}(n))$ Network Flow (as of Dec 2026)

## 1. Problem Statement
Given a directed graph $G = (V, E)$ with $|V| = n$, $|E| = m$, integral capacities $u \in \mathbb{Z}_{\ge 0}^E$, costs $c \in \mathbb{Z}^E$ (with $\|u\|_\infty, \|c\|_\infty \le U = \mathrm{poly}(n)$), and demands $d \in \mathbb{Z}^V$, compute an **exact** maximum flow / minimum-cost flow in time
$$
O(m \cdot \mathrm{polylog}(n)) = \tilde{O}(m).
$$
Even the special cases of **exact maximum bipartite matching**, **exact unit-capacity max flow**, and **exact undirected max flow** remain open for $O(m \cdot \mathrm{polylog}(n))$.

---

## 2. Verified Frontier (2022–2026)

| Problem | Best Known Time | Key Reference | Core Bottleneck |
| :--- | :--- | :--- | :--- |
| Exact Min-Cost Flow / Max Flow (randomized) | $m^{1+o(1)}$ | Chen–Kyng–Liu–Peng–Probst Gutenberg–Sachdeva (FOCS 2022) | $\ell_1$-IPM + $d$-level recursive dynamic LSST/core-graph chain |
| Exact Min-Cost Flow / Max Flow (deterministic) | $m^{1+o(1)}$ | van den Brand et al. (FOCS 2023); Chen–Kyng–Liu–Meierhans–Probst Gutenberg (2024) | Deterministic expander hierarchy / vertex sparsifier chain |
| Simpler Primal Min-Cost Flow via Distance Oracles | $m^{1+o(1)}$ | Kyng–Meierhans–Probst Gutenberg–Sulser (Sept 2026, arXiv:2609.23852) | Extracts min-ratio cycle directly from dynamic distance oracle (KMPG24) via linearity; inherits KMPG24's $n^{o(1)}$ stretch & update time |
| Fully Dynamic Distance Oracle (deterministic) | $n^{o(1)}$ stretch, $n^{o(1)}$ worst-case update, $O(\log^2 n)$ query | Kyng–Meierhans–Probst Gutenberg (STOC 2024) | $d$-level low-congestion vertex sparsifier / expander hierarchy |
| Fully Dynamic Probabilistic Tree Embedding (oblivious) | $n^{o(1)}$ stretch & update, OR $O(\log^4 n)$ stretch in $m^{1/2+o(1)}$ update | Forster–Goranci–Henzinger (SODA 2021) | Recursive bootstrapping over decremental LDD |
| **Deterministic Incremental APSP** (insertions only) | **$\mathrm{polylog}(n)$ stretch, $\mathrm{polylog}(n)$ amortized update**, $O(\log\log n)$ query | **Forster–Nazari–Probst Gutenberg (STOC 2023, arXiv:2211.04217)** | Only works for **insertions (length decreases)**; clusters only merge! |
| Dynamic Constant-Approx Distance Oracle (deterministic) | $O_\varepsilon(1)$ stretch, $n^\varepsilon$ worst-case update | Haeupler–Long–Saranurak (FOCS 2024) | Length-constrained expander decomposition still trades off $n^\varepsilon$ vs $O_\varepsilon(1)$ |
| Negative-Weight SSSP (exact) | $O(m \log^8 n)$ | Bernstein–Nanongkai–Wulff-Nilsen (FOCS 2022) | $O(\log n)$ rounds of static LDD + Dijkstra; no fully dynamic oracle needed |
| Undirected $(1+\varepsilon)$-Max Flow | $\tilde{O}(m / \varepsilon)$ | Sherman (2013/2017); Kelner–Lee–Orecchia–Sidford (2014); Peng (2016) | $1/\varepsilon$ dependence (not $\log(1/\varepsilon)$); oblivious routing fails on directed graphs ($\Omega(\sqrt{n})$) |

---

## 3. Crucial Structural Diagnosis: Two Fundamentally Different Hierarchies

A critical finding of this audit is that **not all hierarchies cause $n^{o(1)}$**:

1. **Scale Hierarchy (Additive / Geometric-Series Error $\implies \mathrm{polylog}(n)$):**
   Across $O(\log(nW))$ geometrically spaced distance scales $r_0, r_1, \dots, r_L$, contracting diameter-$\alpha r_j$ clusters at scale $j$ produces an **additive** error that sums as a geometric series $\sum_{t \le j} \alpha r_t = O(\alpha r_j)$, NOT a product $\alpha^L$. This is why static LSSTs, FRT tree embeddings, Thorup–Zwick distance oracles, and FNPG23 deterministic incremental APSP achieve $\mathrm{polylog}(n)$ stretch.

2. **Same-Scale Recursive Sparsification Hierarchy (Multiplicative Error $\implies n^{o(1)}$):**
   When edge **deletions / length increases** must be handled dynamically, clusters split. Existing algorithms build a $d$-level recursion of vertex sparsifiers / core graphs / expander hierarchies at the *same* scale, shrinking size by $n^{1/d}$ per level and losing a multiplicative factor $\gamma \ge 2$ (often $\mathrm{polylog}(n)$) per level. Balancing per-level recourse/update time $\sim n^{1/d}$ against accumulated stretch $\sim \gamma^d$ locks every such skeleton into:
   $$
   \min_{d \ge 1} \max\!\left(n^{1/d},\; \gamma^d\right) = 2^{\Theta(\sqrt{\log n \log \gamma})} = n^{o(1)}.
   $$

3. **Critical Myth Debunked (Oblivious Adversary Alone Is NOT Enough!):**
   Contrary to a widespread intuition, **even against an oblivious adversary**, no fully dynamic distance oracle / probabilistic tree embedding with *both* $\mathrm{polylog}(n)$ stretch *and* $\mathrm{polylog}(n)$ amortized update time is currently known!
   Therefore:
   - Merely making an $\ell_1$-IPM "oblivious" (Route A alone) does **not** automatically give $O(m \cdot \mathrm{polylog}(n))$ max-flow unless paired with either a **new** oblivious fully dynamic $\mathrm{polylog}(n)$ data structure OR a reduction to **partially dynamic (incremental/decremental)** updates!
   - Conversely, **incremental** deterministic APSP *already* has $\mathrm{polylog}(n)$ stretch and $\mathrm{polylog}(n)$ amortized update time (FNPG23)! Understanding the exact asymmetry between incremental, decremental, and fully dynamic—and whether the outer optimization loop can be redesigned to emit only **incremental** (or **offline/batched**) queries—is a prime target for investigation.
