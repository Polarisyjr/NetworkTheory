# M1.1 Direct Attack: Why Lifting M1.0 to General Sparse Graphs Hits the Dynamic 2D-Grid Wall

**Goal (M1.1 = Completing M1):** Maintain a $\mathrm{polylog}(n)$-stretch linear routing on an **arbitrary** sparse unweighted graph $G_t = (V, E_t)$ ($m = O(n)$) undergoing oblivious edge insertions and deletions in $O(\mathrm{polylog}(n))$ amortized time per update.

---

## 1. Where M1 Stands After Solving M1.0
We have exact $O(\mathrm{polylog}(n))$ solutions at **both topological extremes**:
- **Extreme A (Trees / Paths, conductance $\phi \approx 0$):** Link-Cut Tree / Top Tree gives stretch $1$ in $O(\log n)$ worst-case time.
- **Extreme B (Promised $\phi$-Expanders, $\phi = 1/\mathrm{polylog}(n)$):** Our **M1.0 Stationary Random-Walk Overlay** (Lean 4 verified) gives worst-case stretch $O(\log^2 n/\phi^2)$ in $O(\log^4 n/\phi^4)$ expected update time.

The exact gap between Extreme A and Extreme B is crystallized by a **single clean benchmark**:
> **Benchmark M1.1-Grid:** A dynamic subgraph of a $\sqrt{n} \times \sqrt{n}$ 2D grid ($n$ vertices, $m \le 2n$, planar, max degree $4$, conductance $\Theta(1/\sqrt{n})$, diameter $\Theta(\sqrt{n})$) undergoing oblivious edge insertions and deletions.

---

## 2. Four Candidate Lifts from M1.0 $\to$ M1.1 — and Why Every One Breaks on the 2D Grid

| Candidate Architecture | Exact Failure on Dynamic $\sqrt{n} \times \sqrt{n}$ 2D Grid |
| :--- | :--- |
| **1. Direct Random-Walk Overlay / Walk Doubling** | On any $6$-regular graph, $n$ stationary walks of length $L$ have expected edge load $L/6$. By Cheeger, any walk mixing on a 2D grid needs $L = \Omega(\sqrt{n})$ ($\Theta(n)$ for uniform weights) $\implies \Omega(\sqrt{n})$ broken walks per deletion. |
| **2. Stacking M1.0 Expanders into an Expander Hierarchy** | With $\phi = 1/\log n$, each level cuts the grid into $\log n \times \log n$ squares, leaving another 2D grid of side $\sqrt{n}/\log n$. Reaching $1$ vertex requires $d = \frac{\log n}{2\log\log n}$ levels. **Even if every level incurred only constant factor $2.0$ stretch overhead**, total stretch is $2^{\frac{\log n}{2\log\log n}} = n^{\frac{1}{2\log\log n}} = n^{o(1)} \gg \mathrm{polylog}(n)$ (and with M1.0's $H_0 = O(\log^4 n)$ it is super-polynomial!). |
| **3. HDT01 Spanning Tree + Top-Tree Shortcuts ($G_t \cup S(F_t)$)** | Shortcuts on an arbitrary spanning tree $F_t$ (which can be a length-$n$ Hamiltonian snake) only shortcut paths along $F_t$, giving $\Omega(\sqrt{n})$ stretch for true grid-distance-$\sqrt{n}$ pairs. |
| **4. Fixed Quadtree + HDT01 Connectivity** | Edge deletions can carve a space-filling Hilbert-snake maze inside a $2^k \times 2^k$ cell, blowing internal diameter from $2^k$ to $4^k = \Omega(n)$ while HDT01 ignores hop lengths. |

---

## 3. Crucial Self-Audit Correction (Hop-Count Barrier in Multi-Scale ES-Trees)
Auditing M1.1 on the 2D grid also exposed a hidden assumption in our Phase 3 prose note (`03_route_A_interface_and_oblivious.md` §2, now explicitly corrected):
- Rounding edge lengths $\ell_e = 1$ up to $\varepsilon_j = D_j / (C \log^2 n)$ at scale $D_j = \sqrt{n}$ inflates a $\sqrt{n}$-hop path of length $\sqrt{n}$ to length $n / (C \log^2 n) \gg D_j$.
- Without rounding, an Even–Shiloach tree of depth $D_j = \sqrt{n}$ costs $O(m \sqrt{n})$ total work.
- Contracting lower-scale clusters to reduce hop-count back to $O(\log^2 n)$ works in **incremental** graphs (FNPG23: clusters only merge!), but in **decremental / fully dynamic** graphs, edge deletions cause lower-scale clusters to **split**, injecting non-monotone **vertex splits** into higher scales.

---

## 4. Exact Verdict on M1.1
- **Can M1.1 be closed by extending M1.0 with expander hierarchies, random-walk squaring, or naive multi-scale ES-trees?** **NO** — all four are blocked on the dynamic 2D grid by sharp, elementary barriers.
- **What IS required to crack M1.1 (even on the dynamic 2D grid)?**
  A **fully dynamic $(\mathrm{polylog}(n), \mathrm{polylog}(n))$-hopset** (or non-multiplicative dynamic metric clustering that handles **vertex splits** across scales without $\gamma^d$ stretch blowup or $b^d$ recourse blowup) — which is itself a famous open problem in dynamic graph algorithms, even on planar/2D-grid graphs against oblivious adversaries!
- **Strategic Takeaway (Echoing `ref/1.png`!):**
  Rather than getting permanently stuck trying to solve general dynamic 2D-grid distance oracles (M1.1, which may be *harder* than max-flow!), the two sharpest live paths forward are:
  1. **Stay inside M1.0 + IPM Co-Design:** Test whether **$\ell_1$-IPM + Hidden Stable-Flow Chasing** can be solved on a **single promised $\phi$-expander** FIRST (closing the adaptive root-update spike we measured in Round 3!), before worrying about arbitrary non-expander graphs; OR
  2. **Attack M1.1-Grid directly via Planar/Separator-Specific Dynamic Hopsets** to see if even the **dynamic 2D grid** admits $O(\mathrm{polylog}(n))$ stretch + update time!
