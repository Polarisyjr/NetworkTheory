# Stage R2-0 Closure & Stage R2-1 Sprint 1 Findings: MTPO Reduction (Lean 4) & First-Principles Diagnostics

**Isolated Workspace:** `/mnt/raid0/Jirong/icml/TCS_Network/route2/`  
**Reference Blueprint:** [Route2_Roadmap.md](file:///mnt/raid0/Jirong/icml/TCS_Network/ref/Route2_Roadmap.md)

---

## 1. Stage R2-0: CLOSED (Lean 4 Machine-Checked + Instrumented Benchmark Harness)

### 1.1 Lean 4 Formal Verification ([R2_0_MTPO_Reduction.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs/R2_0_MTPO_Reduction.lean))
Executed via [audit_route2.sh](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs/audit_route2.sh) — **7/7 theorems machine-checked, 0 `sorry`, 0 `admit`, 0 warnings, pure standard axioms `[propext, Classical.choice, Quot.sound]`**:

| Theorem | Mathematical Statement Verified |
| :--- | :--- |
| `mtpo_lemma1_edge_usage_bound` | $\delta = \frac{1}{2\alpha m}$ and $\delta \cdot 2^{k_e} \le 2$ with $4\alpha m \le 2^K \implies k_e \le K$ and $\sum_e k_e \le m K$. |
| `mtpo_lemma2_flow_lower_bound` | $W \le \frac{1}{2\alpha} + T$ and $W \ge \frac{F^*}{\alpha}$ ($F^* \ge 1, \alpha > 0$) $\implies T \ge \frac{F^*}{2\alpha}$. |
| `mtpo_lemma3_capacity_and_ratio` | Scaling $f = x / K$ gives $f_e \le 1$ and $|f| = T/K \ge \frac{F^*}{2\alpha K}$. |
| `mtpo_lemma4_edge_crossing_bound` | For any edge $(u,v)$ with $d_v \le d_u + \ell_e$, total crossing-interval width $\sum_{i \text{ crossed}} (r_{i+1} - r_i) \le \ell_e$. |
| `mtpo_lemma4_cut_sweep_existence` | Weighted cut average $\sum_i w_i c_i \le W \le \frac{1}{2\alpha} + T$ over $D > \frac{1}{\alpha}$ ($\alpha \ge 1, T \ge 1$) $\implies \exists i,\, c_i \le \frac{3}{2} \alpha K |f|$. |
| `residual_floor_convergence_step` | For $\beta \ge 1$ and $R \ge 2\beta$, integral push $\ge \lfloor R/\beta \rfloor$ gives $R' \le (1 - \frac{1}{2\beta}) R$. |
| `single_hop_label_bucket_barrier` | On length-$L$ paths, additive error $L\tau \le 1/2 \implies 1/\tau \ge 2L$, and multiplicative $(1+\varepsilon)^L \le \alpha \implies L\varepsilon \le \alpha - 1$ (Bernoulli). |

### 1.2 Instrumented Benchmark & Rounding Harness ([benchmarks.py](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/benchmarks.py))
- Built and verified **B1 (`G_zigzag`)**, **B2 (`G_cascading_zigzag`)**, **B3 (`G_bottleneck_layered_DAG`)**, **B3-Hard (`Serial-Diamond`)**, **B4 (`G_cyclic_residual`)**, and **B5 (`G_sparse_bipartite_mix`)**.
- Verified exact cycle-canceling **integral flow rounding** on all 6 benchmarks (`0` conservation error, rounded integral flow $\ge \lfloor |f| \rfloor$ in all cases) and deterministic **Lemma-4 cut sweep**.
- All runs log the full metric tuple from `ref/Route2_Roadmap.md` §6 (`queries`, `output_path_edges`, `scanned_edges`, `rescan_multiplier = scanned/m`, `update_ops`, `approx_ratio`, `cut_flow_ratio`, `peak_state_entries`).

---

## 2. Stage R2-1 Sprint 1: First-Principles Dissection of MTPO on Fixed DAGs

We analyzed and stress-tested **five MTPO mechanisms** across B1–B3, `Serial-Diamond` (up to $W=D=160, m=51{,}200$), `B3-Creep`, `B3-Poison-Ladder`, and `B3-Reason3-Chain` ([r2_1_mtpo_diagnostics.py](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/r2_1_mtpo_diagnostics.py), [r2_1_redteam_m3b.py](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/r2_1_redteam_m3b.py), [r2_1_adversarial_phase_test.py](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/r2_1_adversarial_phase_test.py)):

### 2.1 Theoretical Elimination #1: Naive Single-Hop Label Bucketing (Lean-Verified)
- **Additive label quantum $\tau$** (Even–Shiloach / Push-Relabel buckets): preserving total path accuracy $L\tau \le 1/2$ forces $\ge 2L = \Omega(\sqrt{n})$ relabels per vertex $\implies \Omega(m\sqrt{n})$ scans.
- **Multiplicative label factor $(1+\varepsilon)$** (geometric buckets): preventing $(1+\varepsilon)^L$ compounding beyond $\alpha = \mathrm{polylog}(n)$ forces $\varepsilon \le (\alpha - 1)/L$ (`single_hop_label_bucket_barrier`) $\implies \Omega(L/\alpha)$ buckets $\implies \tilde{\Omega}(m\sqrt{n})$ scans.

### 2.2 Empirical Head-to-Head Results (Rescan Multiplier = `scanned_edges / m`)

| Mechanism | B1 `G_zigzag` ($F=20$) | B2 `Cascading` ($F=20$) | B3 `Creep` ($K=10 \to 80$) | B3-Hard `Serial-Diamond` ($W=10 \to 160$) | Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **M1 (`StaticTopo`)** | `122.0` | `134.0` | `215.0` ($K=25$) | `251.0` ($W=25$) | Baseline $\Theta(F^* \log n)$ wall. |
| **M2 (`LazyExactDP`)** | `50.5` | `56.2` | `44.1 → 69.6 → 130.3 → 247.4` | `26.9 → 34.6 → 42.2 → 49.5` | **KILLED:** Exact $\Theta(\sqrt{n})$ blowup on `B3-Creep`. |
| **M3A (`ThreshDFS_LB`)** | `8.5` | `7.7` | `5.2 → 5.7 → 6.8 → 9.5` | `6.5 → 8.4 → 14.5 → 52.7` ($W=80$) | **KILLED:** Budget-creep backtracking explosion on `Serial-Diamond`. |
| **M3B (`PhaseBlock`)** | `10.4` (`ph=2`) | `9.5` (`ph=2`) | `7.1 → 8.8 → 7.9 → 10.1` (`ph=2–3`) | `9.3 → 14.7 → 18.5 → 25.3 → 38.0` (`ph=3→6→8→12→21`) | **HUGE WIN on B1/B2/Creep**, but **polynomially growing phases** on `Serial-Diamond`! |
| **M3C (`Guard 2*dist_s`)** | — | — | — | `43.2 → 61.4 → 102.5 → 163.8` (`ph=14→20→34→55`) | **KILLED:** Reason-3 positive-slack pruning fires `202,558` times at $W=160$. |

### 2.3 Exact Diagnosis of WHY `M3B_PhaseBlock` Needed `21` Phases on `Serial-Diamond(160, 160)`
Inspecting the per-phase trace on `Serial-Diamond(160, 160)` exposed the exact mathematical obstruction:
- Phases 1–7 pushed `1039 → 612 → 237 → 137 → 143 → 92 → 57` paths while `dist_t[s]` barely moved (`0.000786 → 0.000791 → 0.000840 → ... → 0.001851`).
- **Exact Mechanism — Heavy-Prefix Pointer Poisoning:**
  When DFS saturates column `i` near weight `1.0`, it spills diagonally into vertex `(l, i+1)` with a **heavy prefix `pref ≈ 0.99`**. That heavy prefix exhausts `ptr[(l, i+1)]` permanently for the rest of the phase — killing `(l, i+1)` **before** column `i+1`'s own light prefix (`pref ≈ 0.0005`) arrives!
- **Why Naive Prefix-Tightness Guard (`M3C`) Failed (The Reason-2 vs. Reason-3 Dichotomy):**
  - Enforcing `pref <= 2 * dist_s[v]` with phase budget `4 * D_p` **completely eliminates compounding** on the budget guard (**Reason 2**): any edge pruned by `pref_i + len(e_i) + dist_t[v_{i+1}] > 4 D_p` proves $2\ell^{\text{after}}(P^*) > 4 D_p \implies \ell^{\text{after}}(P^*) > 2 D_p$!
  - **However**, it introduces **Reason 3**: whenever `pref_i ≈ 2 * dist_s[v_i]` encounters a positive-slack edge (`dist_s[v_i] + len(e_i) > dist_s[v_{i+1}]`), `pref_i + len(e_i) > 2 * dist_s[v_{i+1}]` fires and prematurely advances `ptr[v_i]`, even when $e_i$ lies on an optimal post-phase path!

---

## 3. Sharpest Next Targets for Stage R2-1 Sprint 2

Sprint 1 narrowed the entire Stage R2-1 DAG MTPO problem down to **breaking Heavy-Prefix Pointer Poisoning without triggering Reason-3 Slack Pruning**:

1. **Candidate Mechanism M4 (Topological / Reduced-Cost Wavefront Batching — Track 2A):**
   - Instead of DFS (which lets a heavy prefix run all the way across columns and poison untouched vertices), process vertices in **topological order** (or **reduced-cost bucket order** using $\tilde{\ell}(e) = \ell(e) + \phi(u) - \phi(v) \ge 0$), pushing **concurrent fractional / multi-path wavefronts** that saturate edges smoothly without poisoning sibling paths!
   - **Critical Check:** Does a single $O(m)$ topological wavefront + doubling double $D_p$ in $O(\log n)$ phases on `Serial-Diamond` AND `B1/B2/B3` — OR can we construct an adversarial DAG where even topological wavefronts fail to advance $D_p$ by $(1 + 1/\mathrm{polylog})$?
2. **Candidate Mechanism M5 (Multi-Scale Edge-Rounding + Fixed-DAG Shortcutting / Weighted Push-Relabel — Connection to Bernstein et al. 2025 `arXiv:2510.17182`):**
   - Analyze exactly what happens when we coarsen edge weights at phase scale $D_p$ to $\tau_p = D_p / H$ (making every vertex relabel at most $O(H)$ times per phase) and ask: **what is the sharpest possible trade-off between hop-length $H$, DAG shortcut size, and total MTPO work on sparse DAGs ($m = O(n)$)?**
   - In particular, check whether **DAG Reachability Shortcut Lower Bounds** (Hesse 2003 / Bodwin–Hoppenworth) obstruct static sparse shortcutting, vs. whether **self-induced weight updates** allow **path-adaptive dynamic shortcutting** (contracting/shortcutting ONLY the edges that remain untouched across phases!).
