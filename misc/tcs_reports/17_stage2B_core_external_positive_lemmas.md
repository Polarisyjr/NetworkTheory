# Stage 2B Positive Algorithmic Lemmas: Witness-Sensitive Core/External Decomposition, Super-Scale Additive Stretch, and Codex 2-Vertex Cut / $K_4$ Closure

> **Directly Responding to `route1/Stage2B_Round1_Report.md` (§5.2–5.4) & `route1/WHITEBOARD.md` (Lines 22–26):**
> Pivoting cleanly from barriers to **positive constructive algorithmic lemmas** that handle arbitrary polynomial edge lengths $\ell_e \in [1, \mathrm{poly}(n)]$ without requiring a general dynamic SSSP oracle or reading the hidden witness $c_t$.
> **Verification Status:** Lean 4.15.0 Module 18 ([Stage2B_CoreCutDecomp_Positive.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/lean_proofs/Stage2B_CoreCutDecomp_Positive.lean)) compiles with **0 errors, 0 warnings, 0 `sorry`, pure standard axioms `[propext, Classical.choice, Quot.sound]`** (total: **18 Lean modules, 74 machine-checked theorems**). Empirical validation ([verify_stage2B_core_cut_live_ipm.py](file:///mnt/raid0/Jirong/icml/TCS_Network/verify_stage2B_core_cut_live_ipm.py)) passes with exit code 0.

---

## 1. Three Positive Algorithmic Lemmas (Lean 4 Module 18)

Given a static $d$-regular $\phi$-expander $G = (V, E)$ with dynamic lengths $\ell_t(e) \in [1, \mathrm{poly}(n)]$ and gradients $g_t(e)$, partition edges into light $G_{\text{light}} = \{e : \ell_t(e) \le \tau\}$ and heavy $E_{\text{heavy}} = \{e : \ell_t(e) > \tau\}$. Run local expander pruning / peeling on $G_{\text{light}}$ to split $V = V_{\text{core}} \sqcup P$ so $G_{\text{light}}[V_{\text{core}}]$ remains an $\Omega(\phi)$-expander of diameter $D_{\text{core}} = O(\frac{\log n}{\phi})$, and contract $V_{\text{core}}$ into a single supernode $v^*$ to obtain the small external graph $G_{\text{contract}}$ (on $P \cup \{v^*\}$ with edges $E_{\text{ext}} = E \setminus E(G_{\text{light}}[V_{\text{core}}])$).

1. **Exact Core / External Witness Decomposition (`witness_core_external_exact_decomp` & `cut_routing_length_bound`, Thms 18.1–18.2):**
   For **ANY** hidden witness circulation $c_t \in \ker(B^\top)$ (without accessing $c_t$!), route its external part $c_t|_{E_{\text{ext}}}$ inside $V_{\text{core}}$ via $T_{\text{core}}$ (internal routing length $\le \rho \cdot \ell_e$, where $\rho = O(\frac{\tau \log n}{\phi})$ for light boundary edges and $\rho = O(\frac{\tau \log n}{\phi W}) \ll 1$ for heavy boundary edges of length $W$). Writing $c_t = c_t^{\text{core}} + c_t^{\text{ext}}$:
   $$\|L_t c_t^{\text{core}}\|_1 + \|L_t c_t^{\text{ext}}\|_1 \le (2 + 2\rho) \cdot \|L_t c_t\|_1,$$
   so whenever $|\langle g_t, c_t\rangle| \ge \alpha \|L_t c_t\|_1$, **at least one** of the two pieces achieves positive length AND min-ratio **$\ge \frac{\alpha}{2 + 2\rho}$**:
   - **Core Piece ($c_t^{\text{core}}$):** Supported $100\%$ inside the uniform-scale $\Omega(\phi)$-expander $G_{\text{light}}[V_{\text{core}}]$ $\implies$ recovered in $O(\mathrm{polylog}\,n)$ time by Stage 2A Epoch Hodge Snapshot + Fresh RW-Cycle Extraction!
   - **External / Cross-Cut Piece ($c_t^{\text{ext}}$):** Supported on the small contracted graph $G_{\text{contract}}$ (size $O(|E_{\text{heavy}}|/\phi)$) lifted through $T_{\text{core}}$ $\implies$ recovered directly via shortest-length spanning tree on $G_{\text{contract}}$!

2. **Super-Scale Additive Stretch Closure (`superscale_no_multiplicative_blowup`, Thm 18.3):**
   Grouping lengths into super-scales spaced by $B \ge 2 D_{\text{core}} \log n$ ($\ell_e \in [B^s, B^{s+1})$ at super-scale $s$, $S = O(\frac{\log n}{\log\log n})$ super-scales total):
   $$\sum_{r=0}^{s-1} D_{\text{core}} B^r \le \frac{2 D_{\text{core}}}{B} B^s \le \frac{1}{\log n} \ell_e,$$
   eliminating **multiplicative $C^S$ stretch blowup across length scales** (total inter-scale overhead is $1 + O(\frac{1}{\log n})$, NOT $C^S = m^{o(1)}$!).

---

## 2. Direct Empirical Validation of Codex's 2-Vertex Cut & Reviewer's $K_4$ Counterexample (`verify_stage2B_core_cut_live_ipm.py`)

### Test 1: Codex's 2-Vertex Cut $\{u, v\}$ ($W = 10^4$, Weighted Conductance $O(10^{-8})$!)
| Graph | Peeling Result | Regime A (Core-Dominated) | Regime B (Cross-Cut-Dominated, Forced Across $W=10^4$!) |
|---|---|---|---|
| $n=120, 6$-reg | `|P|=2 (exact {u,v}=True)`, `|ext|=11` | `CORE`: `ratio=0.2075` vs exact `OPT=0.8215` (**`3.96x`**), `ops=205` | `CROSS/EXT`: **`ratio=2.4998` vs exact `OPT=2.4999` (`1.00x`!)**, `ops=213` |
| $n=400, 6$-reg | `|P|=2 (exact {u,v}=True)`, `|ext|=11` | `CORE`: `ratio=0.4568`, `ops=237` | `CROSS/EXT`: **`ratio=2.4994`** (`1.00x` of true cross-cut `2.500`!), `ops=236` |

### Test 2: Reviewer's $K_4$ Heavy-Star Counterexample Embedded in $6$-Regular Expander ($W = 10^4$)
- Local peeling **immediately** removes star center `r = 0` into `P = {0}`, keeping triangle $\{u, v, w\}$ inside $V_{\text{core}}$.
- Returned `CORE` cycle achieves `ratio = 1.8182` vs exact `OPT = 10.0000` (**`5.50x`** vs frozen-tree **`20,001x`** — **$3{,}636\times$ better**, `ops = 183`!).

### Test 3: Live Adaptive $\ell_1$-IPM Transition Driving Codex's Cut From $\ell=1$ to Saturation
- $n=120, m=355$, 200 live IPM steps: `cost: 2.54 -> -0.14 (drop 2.68)`, `max_ell = 289.1`, **`live_repairs = 4`**, `final |P| = 1, |heavy| = 4`, **`wins: CORE = 142, CROSS/EXT = 58`**, `median ratio = 16.10`.

---

## 3. Honest Remaining Gap & Exact Next Step for Multi-Scale Stage 2B

- **What Module 18 cleanly solves:**
  1. Any sparse heavy-edge set $|E_{\text{heavy}}| = O(\mathrm{polylog}\,n)$ (including Codex's 2-vertex cut with $W = \mathrm{poly}(n)$ and the $K_4$ heavy-star counterexample), with **zero dependence on $W$** and **exact witness-sensitive decomposition** without reading the hidden witness!
  2. **Inter-scale** contraction across $O(\frac{\log n}{\log\log n})$ length super-scales ($1 + O(\frac{1}{\log n})$ additive stretch, **zero** $C^S$ blowup!).
- **What remains open for dense multi-scale saturation ($|E_{\text{heavy}}| = \Theta(m)$):**
  1. When $|E_{\text{heavy}}|$ grows from $O(\mathrm{polylog}\,n)$ to $\Theta(m)$, the contracted external graph $G_{\text{contract}}$ itself has $\Theta(m)$ edges (requiring super-scale promotion to $G_{\text{contract}}^{(s+1)}$) AND **intra-super-scale** sparse cuts inside $G_{\text{contract}}^{(s+1)}$ (when a single super-scale embeds a non-expander like a 2D grid).
  2. Next step: Implement & test **Multi-Super-Scale Core/External Chaining** ($S = O(\frac{\log n}{\log\log n})$ super-scales with dynamic local peeling + Theorem 18.3 additive stretch) on a **full dense-saturation Stage 2B $\ell_1$-IPM trajectory** (driving $75\%$ of edges to $\ell_e > 10^3$, directly upgrading Module 16 Test 4!) to measure whether real IPM trajectories on expanders keep intra-scale sparse cuts small or trigger genuine dense non-expander decomposition!
