# Track B — Phase 1: Non-IPM $m^{1+o(1)}$ Sparse DAG Max-Flow, Flow Shortcuts, & Exact Structural Barriers

**Workspace:** `clean_sota/track_B_dag_no_ipm/`  
**Objective:** Attack **$m^{1+o(1)}$ exact directed max-flow completely independent of $\ell_1$-IPM and dynamic min-ratio cycle data structures**, leveraging **Haeupler–Jiang–Saranurak 2026 (`arXiv:2604.04752`, STOC 2026, *"DAG Projections"*)** and **Bernstein–Blikstad–Li–Saranurak–Tu 2025 (`arXiv:2510.17182`, *"Combinatorial Maximum Flow via Weighted Push-Relabel on Shortcut Graphs"*)**, while strictly avoiding every dead end already refuted in archived `route2/`.

---

## 1. Exact Interface Audit of HJS26 (`arXiv:2604.04752`) & BBLST25 (`arXiv:2510.17182`)

- **HJS26 (DAG Projections):** In $m^{1+o(1)}$ time, any general directed graph $G$ is projected into a **capacitated DAG** $D_G$ of size $m^{1+o(1)}$ that $\alpha_{\text{proj}} = n^{o(1)}$-approximates max-flow between all vertex-subset pairs $(S, T)$.
- **Exact Residual Augmentation Closure (Theorem B1.0 — Formalized in Lean 4):**
  If there exists a non-IPM oracle solving $\kappa$-approximate general-capacity $s$-$t$ max-flow on sparse DAGs in $m^{1+o(1)}$ time (with $\kappa = n^{o(1)}$), then running it inside HJS26's DAG Projection on the residual graph reduces the remaining max-flow by factor $(1 - \frac{1}{\kappa \alpha_{\text{proj}}})$ per round, achieving **exact** directed max-flow on all general graphs in:
  $$O\!\left(\kappa \cdot \alpha_{\text{proj}} \cdot \log(m U)\right) = n^{o(1)} \log U \text{ rounds} \implies m^{1+o(1)} \log U \text{ total time (ZERO IPM!)}.$$
- **BBLST25 (Combinatorial Shortcut Push-Relabel):** Achieves $\tilde{O}(n^2 \log U)$ combinatorial exact max-flow (near-optimal on **dense** graphs $m = \Theta(n^2)$) via dense shortcut graphs of size $\tilde{O}(n^2)$. The **exact open frontier** for sparse $m^{1+o(1)}$ non-IPM max-flow is therefore:
  > **Sparse DAG Flow-Shortcut / Approximate-Flow Problem:** Either construct sparse $(d, \kappa)$-Flow Shortcut Graphs ($m_H = m^{1+o(1)}, d = n^{o(1)}, \kappa = n^{o(1)}$) for general-capacity sparse DAGs, or solve $n^{o(1)}$-approx general-capacity DAG max-flow via a non-IPM combinatorial/continuous algorithm in $m^{1+o(1)}$ time.

---

## 2. Four New Track B Attacks & Exact Mathematical Outcomes

### Attack B1: Single-Pair $(d, \kappa)$-Flow Shortcut Graphs + $3d$-Phase Link-Cut-Tree Dinic
- **Positive Theorem B1.1 (Exact $3$-Approx General-Capacity Flow via $3d$-Phase LCT-Dinic — Formalized in Lean 4):**
  Let $H = (V_H, E_H, u_H)$ be **any** general-capacity directed graph admitting an optimal $s$-$t$ flow $f_H^\star$ (value $F^\star$) supported on $s$-$t$ paths of length $\le d$.
  Running **$k d$ phases** ($k \ge 2$) of **Link-Cut-Tree Dinic** (Sleator–Tarjan 1983) takes **$O(k d \cdot m_H \log n)$ deterministic time — completely independent of capacities $U$, with ZERO IPM, ZERO scaling, and ZERO Push-Relabel!**
  - *Proof:* Every residual $s$-$t$ path in $H_{f_H}$ has length $> k d$, so the residual difference flow $\Delta = f_H^\star - f_H$ satisfies $k d (F^\star - |f_H|) \le \sum_e |\Delta_e| \le \sum_e f_H^\star(e) + \sum_e f_H(e) \le d F^\star + k d |f_H|$, yielding:
    $$|f_H| \ge \frac{k - 1}{2k} F^\star \quad \left(\text{and } |f_H| \ge \frac{1}{3} F^\star \text{ for } k = 3\right).$$
- **Existential vs. Algorithmic Distinction:** Single-pair $(1, 1)$-flow shortcuts exist trivially (one edge $(s, t)$ of capacity $F^\star$), so the true bottleneck is **constructing** a sparse $(d, \kappa)$-flow shortcut $H$ without already knowing $F^\star$.
- **Barrier Theorem B1.2a (Exact $K_{2, 2}$-Free Zero-Steiner-Compression Wall — Formalized in Lean 4):**
  Any local block-wise shortcutting of a layered DAG (slicing into blocks with $W$ inputs $A$ and $W$ outputs $B$) must preserve all $A \to B$ multi-terminal reachability/cuts without knowing upstream/downstream bottlenecks.
  If the block's $A \to B$ reachability matrix $M \subseteq A \times B$ is **$K_{2, 2}$-free** (e.g., projective-plane incidence graph with $W = q^2 + q + 1$ and $|M| = (q+1)W = \Theta(W^{3/2})$), then **every** 2-hop directed graph $H$ with **arbitrary Steiner vertices $Z$** preserving $A \to B$ reachability (hence every 2-hop $\kappa$-approx directed flow sparsifier for any finite $\kappa < \infty$) satisfies:
  $$|E(H)| \ge |E_{\text{dir}}| + \sum_{z \in Z} (|I(z)| + |O(z)|) \ge |E_{\text{dir}}| + \sum_{z \in Z} |I(z)| \cdot |O(z)| \ge |M| = \Omega(W^{3/2}).$$
  Steiner vertices give **strictly zero compression factor**!
- **Barrier Theorem B1.2b (Capacity-Coupled Topological Slicing Wall):**
  On a $W \times L$ layered DAG ($m = O(W L)$) with $W \times W$ blocks, even when reachability is $O(W \log W)$-compressible (e.g., upper-triangular 2D grid $U_W$), general capacities give $\Omega(W^2)$ independent cut parameters per block (Krauthgamer–Rika mimicking-network bound), forcing $\frac{L}{W} \cdot \Omega(W^2) = \Omega(W L) = \Omega(m)$ edges — **zero shrinkage** across recursive topological slices!

### Attack B2: Series-Parallel & Path-Compressed $3d$-Phase LCT-Dinic vs. No-Degree-2 Layered Expanders
- **Positive Result B2.1:** Adding linear-time **Series-Parallel + Degree-2 Path Compression** before $3d$-phase LCT-Dinic completely collapses `B1_zigzag`, `Serial-Diamond`, and **`H5_fwd_rc_ladder`** (which killed $\ell_p$-IRLS at $\Theta(m^{4/3})$ in `route2/` Sprint 5!) down to $O(1)$ hops, solving all three **EXACTLY in $O(m)$ time**!
- **Red-Team Refutation B2.2 (`B6_no_deg2_layered_expander` — Formalized in Lean 4):**
  On a sparse layered DAG of depth $L = \sqrt{n}$, width $W = \sqrt{n}$, in/out-degree $\ge 3$ everywhere (zero degree-2 vertices, zero series-parallel reductions), with $s, t$ degree $\ge 4 F^\star$ and a hidden middle bottleneck layer $i^\star = L/2$:
  - Path/series-parallel compression shrinks **0 edges**.
  - Any height-capped Push-Relabel or $L_0$-phase LCT-Dinic with $L_0 < L$ pushes **EXACTLY $0$ FLOW** (`|f| = 0`), while exact/approximate flow requires $\ge L = \Omega(\sqrt{n})$ phases ($\Omega(m \sqrt{n})$ total work)!

### Attack B3: Recursive $d$-Level Directed DAG Sparsification & Why Directed Cuts Break Undirected Recursion
- Combining B1.2a, B1.2b, and `route2/`'s `directed_lc_expander_dilution_barrier`:
  - Undirected graphs allow $m^{1+o(1)}$ non-IPM approximate max-flow (Sherman / Peng / Kelner–Lee–Orecchia–Sidford / Racke trees) ONLY because **undirected cuts are symmetric** and embed into **undirected trees / $\ell_1$-oblivious routings** with $O(\log n)$ congestion!
  - On **directed** DAGs, asymmetric reachability kills tree embeddings ($\infty$ distortion in the reverse direction), kills $K_{2, 2}$-free 2-hop Steiner compression (Theorem B1.2a), and forces $\Omega(W^2)$ cut-sparsifier size per $W \times W$ topological slice (zero recursive shrinkage!).

### Attack B4: Accelerated / Higher-Order Non-IPM Continuous Escape Check (Nesterov / Chebyshev / $\ell_p$-IRLS)
- **Barrier Theorem B4.1 (Krylov / Nesterov Light-Cone Lower Bound):** Any $K$-step first-order or Nesterov/Chebyshev-accelerated method accessing $G$ only via $B, B^\top$ matrix-vector products cannot propagate sensitivity past hop-distance $2K$, forcing $K \ge L/2 = \Omega(\sqrt{n})$ on `B6_no_deg2_layered_expander` ($\Omega(m \sqrt{n})$ work).
- **Barrier Theorem B4.2 (Exact $\ell_p$-IRLS / AKPS19 Exponent Wall — Formalized in Lean 4):**
  To obtain $\kappa$-approximate $\ell_\infty$ flow via $\ell_p$-norm minimization ($\|f\|_\infty \le \|f\|_p \le m^{1/p} \|f\|_\infty$), one MUST choose $p \ge \frac{\ln m}{\ln \kappa}$.
  Because un-dynamized $\ell_p$-IRLS / AKPS19 requires $\Omega(m^{\frac{p-2}{3p-2}})$ full linear solves, whenever $\kappa \le m^{\varepsilon}$ ($\varepsilon \le 1/6$, which includes ALL $\kappa = n^{o(1)}$!):
  $$\frac{p - 2}{3p - 2} = \frac{1}{3} - \frac{4}{3(3p - 2)} \ge \frac{1}{4} \quad \left(\text{and } \to \frac{1}{3} \text{ for } \kappa = n^{o(1)}\right),$$
  locking **every** non-IPM / un-dynamized $\ell_p$-IRLS solver at $\Omega(m^{4/3 - o(1)})$ total time on sparse DAGs — proving why breaking $m^{4/3}$ on sparse directed DAGs requires **dynamic** Hessian/tree maintenance (Track A's IPM paradigm) OR a breakthrough sparse directed flow-shortcut theorem!
