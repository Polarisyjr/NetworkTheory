# Phase 2: Exact Mathematical Dissection of Every $m^{o(1)}$ Source

This document gives a self-contained, exact mathematical accounting of the $\ell_1$-IPM reduction, the linear-routing abstraction of min-ratio cycles, and the exact algebraic origin of every $m^{o(1)}$ factor.

---

## 1. Exact $\ell_1$-IPM Outer Loop (Zero $m^{o(1)}$ Loss!)

Consider minimum-cost flow $\min \{ c^\top f : B^\top f = d,\; l \le f \le u \}$ with normalized capacities $u_e - l_e \le 1$ and integral scaling factor $U = \mathrm{poly}(n)$. Define slacks $s_e^+ = u_e - f_e > 0$ and $s_e^- = f_e - l_e > 0$, parameter $\alpha = \frac{1}{1000 \log(mU)}$, and potential:
$$
\Phi(f) = 20m \log(c^\top f - F^*) + \sum_{e \in E} \left( (s_e^+)^{-\alpha} + (s_e^-)^{-\alpha} \right).
$$
Define gradient $g(f) = \nabla \Phi(f)$ and symmetric $\ell_1$ edge lengths:
$$
g_e(f) = \frac{20m}{c^\top f - F^*} c_e + \alpha (s_e^+)^{-1-\alpha} - \alpha (s_e^-)^{-1-\alpha},
\qquad
\ell_e(f) = (s_e^+)^{-1-\alpha} + (s_e^-)^{-1-\alpha}.
$$

### Exact Quality Witness ($\Delta^* = f^* - f$)
For every edge $e$:
- If $\Delta_e^* \ge 0$, then $\Delta_e^* \le s_e^+$, so $\big((s_e^+)^{-1-\alpha} - (s_e^-)^{-1-\alpha}\big) \Delta_e^* = 2(s_e^+)^{-1-\alpha}\Delta_e^* - \ell_e |\Delta_e^*| \le 2(s_e^+)^{-\alpha} - \ell_e |\Delta_e^*|$.
- If $\Delta_e^* < 0$, then $|\Delta_e^*| \le s_e^-$, so $\big((s_e^+)^{-1-\alpha} - (s_e^-)^{-1-\alpha}\big) \Delta_e^* = 2(s_e^-)^{-1-\alpha}|\Delta_e^*| - \ell_e |\Delta_e^*| \le 2(s_e^-)^{-\alpha} - \ell_e |\Delta_e^*|$.

Summing over $e \in E$, as long as $\Phi(f) \le 40m \log(mU)$:
$$
\langle g(f), \Delta^* \rangle \le -20m + 2\alpha \sum_e \big((s_e^+)^{-\alpha} + (s_e^-)^{-\alpha}\big) - \alpha \|L \Delta^*\|_1 \le -19m - \alpha \|L \Delta^*\|_1,
$$
hence
$$
\min_{B^\top \Delta = 0} \frac{\langle g(f), \Delta \rangle}{\|L \Delta\|_1} \le -\alpha = -\frac{1}{1000 \log(mU)}.
$$

### Step Progress and Total Update Budget
Suppose an oracle returns a circulation $\Delta$ with $\frac{\langle g, \Delta \rangle}{\|L \Delta\|_1} \le -\frac{\alpha}{\kappa}$, scaled to $\|L \Delta\|_1 = \eta = \frac{1}{4\kappa}$. Because $s_e \le 1$, we have $\ell_e \ge s_e^{-1}$, so $|\Delta_e| \le \eta s_e \le \frac{1}{4} s_e$. Using concavity of $\log$ and Taylor's theorem on $x^{-\alpha}$:
$$
\Phi(f + \Delta) - \Phi(f) \le -\frac{\alpha}{\kappa}\eta + 2\alpha \|L \Delta\|_2^2 \le -\frac{\alpha}{\kappa}\eta + 2\alpha \eta^2 = -\frac{\alpha}{8\kappa^2}.
$$
Therefore:
1. **Total IPM iterations:** $T = O(m \kappa^2 \log^2(mU))$.
2. **Total $\ell_1$ length movement:** $\sum_{t=1}^T \|L^{(t)} \Delta^{(t)}\|_1 = T \eta = O(m \kappa \log^2(mU))$.
3. **Total factor-$(1.1)$ updates to $(g_e, \ell_e)$ across all $m$ edges:** $N_{\text{upd}} = O(m \kappa \log^2(mU))$.
4. **Total running time:** $\tilde{O}(m \kappa^2 \cdot T_{\text{ds}})$, where $T_{\text{ds}}$ is the amortized update+query time of the min-ratio cycle oracle.

**Conclusion:** The $\ell_1$-IPM outer loop introduces **zero $m^{o(1)}$ factors**. Achieving $\kappa = \mathrm{polylog}(n)$ and $T_{\text{ds}} = \mathrm{polylog}(n)$ is *sufficient* for $O(m \cdot \mathrm{polylog}(n))$ exact minimum-cost flow.

---

## 2. Exact Linear-Routing Abstraction of Min-Ratio Cycles (Unifying CKLPGS22 & KMPGS26)

Let $R: \mathrm{Im}(B^\top) \to \mathbb{R}^E$ be **any** linear routing operator satisfying $B^\top R(b) = b$ for all zero-sum demand vectors $b \in \mathbb{R}^V$ ($\mathbf{1}^\top b = 0$). For every edge $e = (u, v) \in E$, define its fundamental circulation:
$$
C_R(e) := \mathbf{1}_e - R(\mathbf{1}_v - \mathbf{1}_u) = (I - R B^\top)\mathbf{1}_e.
$$
Because $B^\top \Delta^* = 0$ for every circulation $\Delta^*$, **exact linear decomposition holds for EVERY linear routing $R$**:
$$
\sum_{e \in E} \Delta^*_e \cdot C_R(e) = (I - R B^\top)\Delta^* = \Delta^*.
$$
Consequently:
1. **Exact gradient decomposition:** $\sum_{e \in E} \Delta^*_e \langle g, C_R(e) \rangle = \langle g, \Delta^* \rangle$, where $\langle g, C_R(e) \rangle = g_e - \pi_v + \pi_u$ for the vertex potential $\pi = R^\top g \in \mathbb{R}^V$.
2. **Length decomposition:** Define the $\ell_1$ routing stretch $\mathrm{str}_R(e) := \frac{\|L \cdot R(\mathbf{1}_v - \mathbf{1}_u)\|_1}{\ell_e}$. Then:
   $$
   \sum_{e \in E} |\Delta^*_e| \cdot \|L \cdot C_R(e)\|_1 \le \sum_{e \in E} |\Delta^*_e| (1 + \mathrm{str}_R(e)) \ell_e.
   $$
3. **Mediant guarantee:** If $\max_{e \in E} \mathrm{str}_R(e) \le \kappa$ (or $\mathbb{E}_R[\mathrm{str}_R(e)] \le \kappa$ for a distribution over linear routings $R$), then (with constant probability over $R$) some single edge $e \in E$ has:
   $$
   \frac{\langle g, \pm C_R(e) \rangle}{\|L \cdot C_R(e)\|_1} \le \frac{1}{2(1+\kappa)} \frac{\langle g, \Delta^* \rangle}{\|L \Delta^*\|_1}.
   $$

### Crucial Structural Constraint: Why Arbitrary Distance Oracles Do NOT Suffice
A generic hub-labeling distance oracle routing $(u, v)$ via a pair-dependent hub $h(u, v)$ is **nonlinear** ($P(u,v) + P(v,w) + P(w,u) \neq 0$), so $(I - P B^\top)\Delta^* \neq \Delta^*$. To extract min-ratio cycles via linearity, the distance oracle must induce a **linear** routing $P(u, v) = Q(v) - Q(u)$ (e.g., a rooted tree, a convex combination of trees, or a hierarchical portal/vertex-sparsifier tree where every vertex $v$ has a fixed linear routing $Q(v)$ to the root).

---

## 3. Exact Algebraic Anatomy of the $m^{o(1)}$ Barrier

Every existing almost-linear flow algorithm (CKLPGS22, CKL+24, KMPG24, KMPGS26) incurs $m^{o(1)}$ through the **same algebraic trade-off** inside the dynamic maintenance of $R$:

### Mechanism I: Same-Scale Recursive Vertex Sparsification ($m_{i+1} = m_i / k$)
- Depth $d$ levels, shrinking factor $k = m^{1/d}$ per level.
- Rebuilding level $i$ costs $\tilde{O}(m_i)$ every $\Theta(m_i / k)$ updates $\implies$ amortized rebuild work per level is $\tilde{O}(k) = \tilde{O}(m^{1/d})$.
- Each level of vertex sparsification / j-tree / expander contraction multiplies routing stretch by $\gamma \ge 2$ (typically $\gamma = \mathrm{polylog}(n)$) $\implies$ total stretch $\kappa = \gamma^d$.
- **Unavoidable barrier of this skeleton:**
  $$
  \text{Total overhead} \ge \min_{d \ge 1} \max\!\left(m^{1/d},\; \gamma^d\right) = \exp\!\left(\Theta\!\left(\sqrt{\log m \cdot \log \gamma}\right)\right) = m^{o(1)}.
  $$
  **Even for $\gamma = 2$ (constant stretch per level!), $d = \Theta(\log m / \log\log m)$ forces $2^d = m^{\Theta(1/\log\log m)} \gg \mathrm{polylog}(m)$.**

### Mechanism II: Multi-Tree Branching Against Adaptive Adversaries ($B^d$)
- Maintaining $B \ge 2$ trees per level (to survive adaptive updates via multiplicative weights / rebuilding games) multiplies the total number of leaf trees by $B^d$.
- Again, $B \ge 2$ with $d = \omega(\log\log m)$ immediately breaks $\mathrm{polylog}(m)$.

### Mechanism III: Dynamic Expander Decomposition Recourse
- Static expander decomposition achieves $\phi = 1/\mathrm{polylog}(n)$ in $\tilde{O}(m)$ time.
- Under **deletions / length increases**, pruning pushes boundary edges up an expander hierarchy; balancing pruning recourse against cross-level diameter/congestion loss hits the exact same $\min_d \max(m^{1/d}, \gamma^d)$ wall.

---

## 4. The Four Mathematically Possible Escape Hatches

To achieve $O(m \cdot \mathrm{polylog}(n))$, **at least one** of the following four mathematical breakthroughs is strictly necessary:

| Escape Hatch | Exact Mathematical Requirement | Maps to Route |
| :--- | :--- | :--- |
| **EH-1 (Interface Relaxation: Monotone / Incremental / Batched)** | Redesign the outer optimization algorithm so that dynamic graph updates are **purely incremental** (lengths only decrease, allowing FNPG23-style $\mathrm{polylog}(n)$ deterministic maintenance) OR **batched** into $\mathrm{polylog}(n)$ static phases | **Route A / C** |
| **EH-2 (Zero-Blowup Same-Scale Recursion: $\gamma = 1 + O(1/d)$)** | Construct a dynamic vertex sparsifier / routing hierarchy with $d = O(\log m / \log\log m)$ levels where **each level loses only $(1 + O(1/d))$ stretch** (e.g., ultra-sparsifier / $(1+\varepsilon)$-metric vertex sparsifier maintained dynamically) | **Route B** |
| **EH-3 (Non-Recursive / Scale-Only Dynamic Routing: $d = O(1)$ or $O(\log\log m)$)** | Replace same-scale vertex sparsification with a **flat / scale-only** dynamic low-stretch routing (errors add geometrically across $O(\log W)$ scales, never multiply across same-scale recursion), OR $d = O(\log\log m)$ levels with **local** (non-global-rebuild) updates | **Route B** |
| **EH-4 (New Outer Optimization Paradigm)** | Bypass $\tilde{O}(m)$-iteration $\ell_1$-IPM entirely: achieve exact max-flow (or first unit-capacity / undirected exact max-flow) in $\mathrm{polylog}(n)$ rounds of $\tilde{O}(m)$-time global computations (akin to BNW22 for negative-weight SSSP) | **Route C** |
