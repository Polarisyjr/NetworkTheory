# Paper Blueprint: Universal Adaptive Terminal Sparsifiers & Near-Linear Graph Recovery via Row-Sparse Laplacian Inverse Frames (P3)

**Target Venues:** FOCS 2027 / SODA 2028 (Flagship Full Theory Paper) · SPAA 2027 (Parallel Preconditioning Angle) · Immediate **arXiv (`cs.DS`)** preprint after audit closure.

---

## 1. Suggested Title & One-Paragraph Pitch

> **Row-Sparse Factorizations of Graph Laplacian Inverses: Universal Adaptive Terminal Sparsifiers and Near-Linear Graph Recovery from Matvecs**

**Core Narrative ($1 + 1 \gg 2$ Closed Loop):**
1. **Why naive sparse inverse approximations fail (Lower Bound):** Even though random-elimination harmonic bases satisfy $\|\,|A|\,\|_2^2 = O(\log^2 n)$ (`curve_harmonic_records.md`), any entrywise truncation of individual potential columns on an $n$-vertex 3D grid requires $\Omega(n^{4/3})$ nonzeros to preserve the smoothest global eigenmode.
2. **Forward Compression (Graph $\to$ Row-Sparse Inverse Frame $B$):** By sampling multiscale resolvents $P_t = (I + tL)^{-1}$ with height-dependent survival probabilities $a_j = 2^{-j}$ and storing telescoping differences of nested local Dirichlet solutions (`curve_resolvent_frame.md`), we compute in $(m+n)\,\mathrm{poly}(P)$ time an explicit non-negative matrix $B$ where **every vertex participates in at most $K = \mathrm{poly}(P)$ columns**, satisfying simultaneously:
   $$K^{-1} J \preceq A A^\top \preceq K J, \qquad \big\|\,|A|\,\big\|_2^2 \le K \qquad (A = \nabla B).$$
   The same construction lifts verbatim via double-cover to positive-definite **signed SDD** matrices.
3. **Reverse Reconstruction (Factor $B$ / Black-Box $L^\dagger$ Matvecs $\to$ Explicit Sparse Graph in Near-Linear Time):** Using complete bipartite candidate blocks refined via random shifted grids inside an only-subdividing Matrix Multiplicative Weights packing (`curve_hidden_graph.md`), we recover an explicit sparse $\mathrm{poly}(p,\kappa)$-spectral approximation graph in $(T_B + n + d)\,\mathrm{poly}(p,\kappa)$ time—avoiding $\binom{n}{2}$ pair enumeration and breaking the $\widetilde{O}(n^2)$ dictionary-recovery barrier of Jambulapati–Li–Musco–Shiragur–Sidford–Tian (`arXiv:2310.18265`) down to **near-linear $\widetilde{O}(n)$** (trading $(1+\varepsilon)$ for $\mathrm{polylog}$ spectral approximation).
4. **Two Headline Applications + Six Freebie Corollaries:**
   * **Headline 1 — White-Box Adaptive Universal Terminal Schur-Complement Graph Oracle (`curve_terminal_graph.md`):** Preprocess ANY weighted graph $G$ in $\widetilde{O}(m)$ time. Thereafter, a **white-box adaptive adversary** (seeing the entire internal matrix $B$ and all prior outputs!) picks ANY $k$ terminals $T \subseteq V$, and in **$k\,\mathrm{poly}(P)$** time receives an **explicit sparse weighted graph $H_T$** with $k\,\mathrm{poly}(P)$ edges that is a $\mathrm{poly}(P)$-spectral approximation to the exact Schur complement $S_T$ (supporting arbitrary adaptive incremental additions $H_T + E$ with zero multiplicative compounding).
   * **Headline 2 — Graph Recovery & Linear Solving from Black-Box $L^\dagger$ Matvecs (`curve_hidden_matvec.md`):** Given ONLY matvec access to $G \approx_K L^\dagger$, a $2p+1$-step continuous shift homotopy $L_t = L(L+tI)^{-1}$ recovers an explicit sparse spectral graph $H \approx L$ and solves $\Pi G \Pi x = b$ to relative error $\varepsilon$ in **$\mathrm{poly}(p, K)\log(1/\varepsilon)$ matvecs** and **$(T_G + n)\,\mathrm{poly}(p, K)\log(1/\varepsilon)$ work** (with zero linear solves inside iterations).

---

## 2. Complete Inventory of "Freebie" Corollaries (白捡的强推论)

| # | Freebie Corollary | Bounds & Guarantees | Why It Matters vs. Literature |
| :-: | :--- | :--- | :--- |
| **F1** | **White-Box Adaptive Online Incremental All-Pairs Effective Resistance & $k$-Terminal Schur Oracle** | 1-level rebuild every $\sqrt{m}$ edge insertions/increases: **$\widetilde{O}(\sqrt{m})$ amortized update & query**, **$\mathrm{polylog}\,n$-approx**, **100% white-box adaptive**, zero dynamic expanders | Much simpler than dynamic expander hierarchies; white-box adaptive (stronger than output-adaptive!) |
| **F2** | **Lookahead / Batch-Incremental $m^{o(1)}$ Nested Schur-Complement Hierarchy** | $d=\sqrt{\log m/\log\log m}$ nested levels of `curve_terminal_graph`: **$m^{o(1)}$ amortized update & query**, $m^{o(1)}$-approx, **zero dynamic expanders** | Exact template for a radically simpler $m^{1+o(1)}$ max-flow algorithm once conductance decreases/deletions are supported |
| **F3** | **White-Box Adaptive $k$-Edge Incremental Sensitivity Oracle** | $\widetilde{O}(m)$ preproc; on any adaptive batch of $k$ arbitrary new edges $E$ + $k$ query terminals $Q$: **$\widetilde{O}(k)$ query time**, $\mathrm{polylog}\,n$-approx | Directly complements P5 (`curve_tree_repair`) as a sensitivity oracle for electrical networks |
| **F4** | **White-Box Adaptive $O(\mathrm{polylog}\,n)$ All-Pairs Effective Resistance & Demand Energy Oracle** | $\widetilde{O}(m)$ preproc; any pair $(u,v)$ in **$O(\mathrm{poly}(P))$** time; any $k$-sparse demand $b$ in **$O(k\,\mathrm{poly}(P))$** time, simultaneously valid for ALL $2^n$ demands | Unlike Spielman–Srivastava JL (row-dense, oblivious pairs only), immune to white-box adaptive adversaries |
| **F5** | **Depth-2 Pure-SpMV Parallel Preconditioner for Laplacians & Signed SDD** | $M = B B^\top$ has $\mathrm{nnz}(B) = \widetilde{O}(n)$; applying $M$ is **2 SpMVs, ZERO triangular solves**; parallel PCG depth $O(\mathrm{poly}(P)\log n\log(1/\varepsilon))$ | Eliminates sequential triangular-substitution bottlenecks of Cholesky/ILU on GPU & PRAM |
| **F6** | **Universal Adaptive Marginal Covariance / Schur Oracle for Signed-SDD Matrices** | $\widetilde{O}(m)$ preproc on PD signed-SDD $Q$; any adaptive $k$-subset $T$: $B_T B_T^\top \approx_K (Q^{-1})_{TT}$ in $O(k\,\mathrm{poly}(P))$ nonzeros | Handles mixed ferromagnetic/antiferromagnetic Gaussian graphical models where Schur complements are not unsigned graphs |
| **F7** | **Planar Dual Row-Sparse Cycle-Space Frame** | On embedded planar graphs, dual `curve_resolvent_frame` gives row-sparse cycle frame $C_{\mathrm{cyc}}$ with $C_{\mathrm{cyc}} C_{\mathrm{cyc}}^\top \approx_K I - J$ and $\|\,|C_{\mathrm{cyc}}|\,\|_2^2 \le K$ | Completes both cut-space and cycle-space explicit localized frames for planar networks |

---

## 3. Recommended Paper Structure (18–22 Pages + Appendix)

1. **Section 1 — Introduction & Main Theorems:** Lead with Headline 1 (Universal Adaptive Terminal Sparsifier) and Headline 2 (Near-Linear Graph Recovery from Black-Box $L^\dagger$ Matvecs), then reveal the two engines ($B$ and Implicit Bipartite Recovery) + table of Freebie Corollaries F1–F7.
2. **Section 2 — Warmup & Lower Bound (`curve_harmonic_records.md`):** Random-elimination harmonic basis absolute-value bound $\|\,|A|\,\|_2^2 \le (2H+2)\ln(n+1)$ + the $\Omega(n^{4/3})$ 3D-grid entrywise truncation barrier motivating height-stratified sampling.
3. **Section 3 — Row-Sparse Resolvent Frames (`curve_resolvent_frame.md`):** Multiscale resolvents, nested Dirichlet telescoping expectation, binary-bit bucketing heavy-hitter recovery (with the fixed $111/128$ / $256r$-bucket heavy-collision union bound!), Signed-SDD double cover, and adaptive terminal restriction.
4. **Section 4 — Near-Linear Graph Recovery via Implicit Bipartite Subdivision (`curve_hidden_graph.md`):** Only-subdividing bipartite MMWU packing, random shifted grid pruning, Section 5 bipartite edge sparsification, and clean dyadic truncation rounding (improving rational denominator bit-length from $\widetilde{O}(R^2 p^2)$ to $\widetilde{O}(R p^2)$!).
5. **Section 5 — Applications (`curve_terminal_graph.md` + `curve_hidden_matvec.md` + F1–F7):**
   * Universal Adaptive Terminal Schur-Complement Graph Oracle;
   * Black-Box $L^\dagger$ Shift Homotopy (upgraded with Chebyshev $O(U\log U)$ degree instead of $O(U^2)$ binomial series!) + Richardson/PCG solver;
   * Freebie Corollaries F1–F7 (highlighting the exact online $\widetilde{O}(\sqrt{m})$ vs. nested-lookahead $m^{o(1)}$ distinction!).
6. **Section 6 — Open Problems:** (a) Reducing the $\mathrm{polylog}$ approximation exponent ($p^{60} \to O(\log^c n)$); (b) Supporting arbitrary edge deletions / conductance decreases in `curve_terminal_graph` (which would immediately yield a zero-expander-decomposition $m^{1+o(1)}$ dynamic electrical flow / max-flow algorithm!); (c) Removing the $\log\kappa$ conductance-ratio dependence (strongly polynomial row-sparse frame).
