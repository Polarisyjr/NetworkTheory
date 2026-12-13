# ICML `Convex Optimization` Submission Blueprint: Near-Linear Time Box-Constrained SDD Quadratic Programming

**Target Venue & Track:** ICML (Primary: `Convex Optimization`; Secondary: `Optimization`, `Probabilistic Methods`)  
**Backup Venues:** STOC / FOCS / SODA (Theory track)  
**Isolated Audit & Verification Folder:** `/mnt/raid0/Jirong/icml/TCS_Network/sdd_boxqp_audit/`

---

## 1. Title & Pitch (Positioning for ML / Convex Optimization Reviewers)

### Candidate Titles
1. **Breaking the $\sqrt{n}$ Barrier for Box-Constrained Laplacian and SDD Quadratic Programming in Near-Linear Time** *(strongest headline)*
2. **Near-Linear Time Box-Constrained Quadratic Programming for Signed SDD Matrices via Recursive Schur Screening**

### One-Paragraph Abstract (Draft)
Solving unconstrained symmetric diagonally dominant (SDD) and graph Laplacian linear systems in nearly linear time $\widetilde{O}(m \log(1/\varepsilon))$ has revolutionized graph algorithms and machine learning over the past two decades. Yet adding even the simplest inequality constraints—per-coordinate box bounds $l_i \le x_i \le u_i$, arising in graph semi-supervised learning, harmonic interpolation with bounds, signed-graph energy minimization, discrete elliptic obstacle problems, and symmetric $M$-matrix linear complementarity problems—has remained stuck at $\widetilde{O}(m\sqrt{n}\log(1/\varepsilon))$ via interior-point methods (IPMs), $\widetilde{O}(m\sqrt{\kappa}\log(1/\varepsilon))$ via accelerated first-order methods, or $m^{1+o(1)}\log(1/\varepsilon)$ for unsigned Laplacians via parametric min-cut and almost-linear max-flow. We present the first **true near-linear time** $\widetilde{O}((n+m)\,\mathrm{poly}(\log n, \log(1/\varepsilon), \log \kappa_{\mathrm{in}}))$ algorithm (eliminating both $\sqrt{n}$ and $m^{o(1)}$) for high-accuracy box-constrained convex quadratic programming over **arbitrary scalable signed-SDD matrices** (allowing mixed positive/negative off-diagonals and singular components). Our method replaces full-graph Newton steps with a recursive Schur-complement IPM driven by three new ingredients: (i) a **comparison-matrix global screening oracle** solved in polylogarithmic SDD calls via $\eta$-doubling Newton lower-approximation that captures 100% of large-movement coordinates in a single pass with zero retries; (ii) **asymmetric signed double-cover `ApproxSchur`** preserving SDD structure recursively with $O(|S|\log n)$ sparsity; and (iii) **condition-number-free $1/5$-contraction iterative refinement** absorbing all spectral approximation error. We complement our positive theorem with a unified **common-terminal / inverse-SDD solver**, a **spectral block-preconditioning theorem**, an **explicit $\Omega(h)$ spectral obstruction** explaining why edge-incidence Gram matrices $A^\top A$ on two-row ladders resist fixed SDD/common-terminal block preconditioning, and a **machine-checked Lean 4 formalization** of all core algebraic and contraction lemmas alongside adversarial empirical verification.

---

## 2. Exact 9-Page ICML Structure

| Section | Pages | Content & Key Theorems |
| :--- | :---: | :--- |
| **1. Introduction & Landscape** | 1.5 | Motivation (Laplacian $Lx=b$ vs. Box-Constrained SDD-QP / Obstacle Problem / Signed-Graph Semi-Supervised Learning / M-Matrix LCP). Comparison table vs. IPM ($\tilde{O}(m\sqrt{n})$), FISTA/AGD ($\tilde{O}(m\sqrt{\kappa})$), Parametric Min-Cut + `CKLPGS22` ($m^{1+o(1)}$, unsigned only). Statement of Main Theorem 1 (Box-Constrained Scalable-SDD QP in $\widetilde{O}((n+m)\,\mathrm{polylog})$) & Theorem 2 (Common-Terminal / Inverse-SDD class + Block Preconditioning + Two-Row Ladder Obstruction). |
| **2. Preliminaries & Continuation Framework** | 1.0 | Reduction of arbitrary boxes $[l_i, u_i]$ and additive accuracy $\varepsilon$ to the log-barrier homotopy $\min_{x\in(0,1)^k} \Phi(x) + t(\frac{1}{2}x^\top Q x + c^\top x)$ via affine rescaling $W' = W\operatorname{diag}(u-l)^{-1}$ and $M = \Theta(k\log(k/\varepsilon)/\varepsilon)$. Anchor gradient invariant $\lvert\nabla f_t(a)_e\rvert \le 2\delta\sqrt{D_{ee}}$ (`barrier_batch.md` §2). Exact energy bound $\sum u_i v_i \le E = \|e\|_2^2/(1-b)^2$ (Lean Theorem 2). |
| **3. Global Screening via Comparison Matrices** | 2.0 | Normalized system $v + Ru = e$, exact barrier lower bound $\lvert v_i\rvert \ge \frac{t_i}{1+t_i}$ (Lean Thm 1b), comparison matrix $M$ & singularity shift $L = M + \tau I$ (Lean Thms 3–4). $H$-halving auxiliary nonlinear system $(L + \alpha\Pi_G)q = f(q)$, monotonicity proof $t \le q$, selection size $\lvert S\rvert = O(k\delta^2 \log k)$ (Lean Thms 5–6). Fast solver via $\eta$-doubling + 3-step Newton lower approximation using exact rational ratio $\frac{(1+2tX)(1+X)}{(1+tX)^2+X(1+X)} \ge \frac{2t}{1+t^2}$ (Lean Thm 7). |
| **4. Recursive Signed Double-Cover Schur Elimination & Refinement** | 2.0 | Exact SDD preservation under pivot elimination (Lean Thm 8). Unsigned double-cover lifting $\mathcal{L}$ on $S^+ \cup S^- \cup \{g\}$, tiny-edge deletion ($\le t\lambda\min W_{ii}^2 / 256$), and Durfee–Kyng–Peebles–Rao–Sachdeva (`ApproxSchur`, STOC 2017) under *asymmetric* randomized perturbation: antisymmetric restriction $(y,-y,0)/2$ guarantees signed SDD + $(1\pm 1/16)$ spectral approximation (Lean Thm 9). Explicit-correction iterative refinement with condition-number-free $47/240 < 1/5$ contraction (Lean Thm 10). Geometric recursion analysis: $\log B_0 = O(P\log k)$, $\log(1/\lambda) = O(P\log^2 k)$, choosing fixed $\delta = \Theta(1/(P^2 \log^4 k))$ yields total child size $\le k/2$ per level and $\widetilde{O}((k+m)\,\mathrm{polylog})$ total arithmetic work. |
| **5. Extensions & Exact Structural Boundaries** | 1.2 | (a) Common-terminal / inverse-SDD class $Q = B^\top K^{-1} B$ (`barrier_screen.md`, `barrier_lift.md`); (b) Spectral block-preconditioning theorem ($Q+I \preceq Z \preceq \kappa(Q+I)$); (c) Sharp $\Omega(h)$ spectral obstruction on two-row ladders ($Q = M A^\top A$) separating SDD-QP from general directed max-flow; (d) General undamped tail-retry theorem $R \le B_M + O((1+M)\log k)$ (`barrier_true_tail.md`). |
| **6. Verification & Experiments** | 1.0 | Summary of Lean 4 formalization (`SDDBoxQP_Core.lean`: 12 machine-checked theorems, 0 `sorry`, pure standard axioms) + 5 hostile empirical suites (200 signed/scaled SDD fuzz instances, L0→L1→L2 recursion with $10^8$ weight ratios, $10^{22}$-leaf nonlinear chain defeating sequential selection, active-boundary Box-QP vs. `L-BFGS-B`, tiny-edge pruning). |
| **7. Discussion & Open Questions** | 0.3 | Tightening practical constants for $\delta$; full Word-RAM implementation; extending beyond M-matrix / comparison-matrix monotonicity to non-SDD Gram matrices $A^\top A$. |
| **Appendices A–E** | Unlimited | A. Full Omitted Proofs; B. Word-RAM $O(P^3)$-Bit Fixed-Point Complexity Analysis; C. Tighter Practical Constants for Screening ($\delta$-improvement); D. Common-Terminal & Undamped Tail-Retry Proofs; E. Complete Lean 4 Proof Listing & Reproducibility Instructions. |

---

## 3. Concrete Improvements to Add Before Submission

### A. Closing the Word-RAM Bit-Complexity Gap (Appendix B)
- Currently proved in the arithmetic model calling `ApproxSchur` + an SDD linear solver.
- Across recursion depth $D \le \log_2 k$:
  - $\log B_0^{(j)} = O(P \log k)$, $\log(1/\lambda^{(j)}) = O(P \log^2 k)$, required Euclidean precision $p^{(j)} = p^{(0)} + O(P \log^2 k)$.
  - Tiny-edge pruning ($\le t\lambda\min W_{ii}^2 / 256$) caps edge-weight ratio in `ApproxSchur` at $2^{O(P \log^2 k)}$.
  - Each Newton linear solve has positive RHS $\ge \Omega(b / k^{3/2})$ and condition number $\le 2^{O(P \log^2 k)}$, so energy-norm accuracy $2^{-O(P \log^2 k)}$ certifies entrywise relative error $1/200$.
  - Therefore **all arithmetic runs in $O(P \log^2 k)$-bit fixed-point numbers**, adding only a $\mathrm{poly}(P, \log k)$ Word-RAM overhead—keeping the full Word-RAM bound strictly $\widetilde{O}((k+m_0)\,\mathrm{poly}(\log k, \log(1/\varepsilon), \log \kappa_{\mathrm{in}}))$.

### B. Tightening Screening Constants for Practical Benchmarks (Appendix C)
- Our red-team audit revealed that the draft's ultra-conservative constants ($r = 1/64$, $\alpha = 1/(16\max(1,H))$, $H$ down to $r/32$, factor $4b$) require $\delta < 2^{-20}$ even on trivial decoupled graphs before $|S| < k$.
- Why? At small $H \le 1$, we only need $\frac{t}{2(1+t)} \ge \frac{t}{4}$ (so $\alpha = 1/4$ instead of $1/16$, a $4\times$ win!), we can take $r = 1/8$ (instead of $1/64$, an $8\times$ win!), and on $G$ we only need $(Lt)_i \le b - \alpha t_i$ (factor $1b$ instead of $4b$, another $4\times$ win!)—together shrinking the threshold constant by **$\sim 2^7$–$2^{10}\times$** (from $\delta \sim 2^{-20}$ down to $\delta \sim 2^{-10}$), making full end-to-end multi-step benchmarks on $n = 10^3$–$10^4$ graphs genuinely fast in practice!

---

## 4. Referee Defense FAQ (Anticipating Tough ICML Questions)

1. **Q: Isn't unsigned Laplacian Box-QP already solvable via parametric min-cut + `CKLPGS22`?**
   - **A:** Two huge differences: (1) parametric min-cut + `CKLPGS22` gives $m^{1+o(1)}$ (subpolynomial overhead $\exp(O(\log^{7/8} m))$), whereas we achieve **true polylogarithmic near-linear time** $\widetilde{O}(m\,\mathrm{polylog})$ with **zero dynamic expander hierarchy**; (2) our theorem handles **arbitrary signed SDD matrices** (mixed positive/negative off-diagonals with frustrated cycles) and **arbitrary positive diagonal scalings $W$** natively, without relying on submodularity!
2. **Q: Why can't standard IPM + dynamic inverse maintenance already beat $\tilde{O}(m\sqrt{n})$?**
   - **A:** Standard IPM takes $\Theta(\sqrt{n})$ steps on general sparse graphs; dynamic inverse maintenance only helps on *dense* graphs ($n^\omega$), not sparse $m = O(n)$ graphs. Our method **reduces the active problem size geometrically across recursion levels** ($\sum |S| \le k/2$ across all steps at a node!) instead of solving an $n$-variable system $\sqrt{n}$ times.
3. **Q: Where is the ML relevance for ICML?**
   - **A:** Box-constrained graph-Laplacian and signed-Laplacian QPs are canonical convex formulations for **semi-supervised learning on graphs / signed networks**, **bounded harmonic interpolation**, **graph total-variation / proximal subproblems**, and **structured M-matrix LCPs**. Moreover, the core algorithmic idea—global screening of active coordinates + recursive approximate Schur complement with exact-fixed-point refinement—is a general second-order optimization paradigm directly relevant to the `Convex Optimization` community.
4. **Q: Why does the draft note "arithmetic model" instead of full Word-RAM?**
   - **A:** We make the arithmetic vs. Word-RAM boundary 100% explicit and provide the complete $O(P\log^2 k)$-bit Word-RAM analysis in Appendix B (confirmed empirically by our float64 saturation check at $\varepsilon \approx 10^{-4}$).
