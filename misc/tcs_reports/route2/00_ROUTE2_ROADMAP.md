# Route 2 Master Roadmap (Aligned with `ref/Route2_Roadmap.md`)

**Isolated Workspace:** `/mnt/raid0/Jirong/icml/TCS_Network/route2/`  
**Reference Blueprint:** [Route2_Roadmap.md](file:///mnt/raid0/Jirong/icml/TCS_Network/ref/Route2_Roadmap.md)  
**Recap & External Review Archive:** [01_ROUTE1_AND_REF_RECAP.md](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/01_ROUTE1_AND_REF_RECAP.md)

---

## 0. Two-Tier Research Objectives

Achieve either of two high-impact breakthroughs **without relying on the $\ell_1$-IPM minimum-ratio cycle dynamic data structure**:
1. **Goal 1 (Strongest):** $O(m \cdot \mathrm{polylog}(n))$ exact directed maximum flow on general directed graphs.
2. **Goal 2 (Clean Independent Milestone):** $m^{1+o(1)}$ exact directed maximum flow completely independent of the existing minimum-ratio cycle IPM data structure (via audited oracle-based DAG projections, Haeupler–Jiang–Saranurak 2026, `arXiv:2604.04752`).

---

## 1. Master Proof Chain

```
[A] Self-Induced Monotone Threshold Path Oracle (MTPO) on Fixed DAG
        │  (MTPO → Approx Max-Flow & Cut Certificate: PROVEN & Lean-checked in R2-0)
        ▼
[B] Sparse Unit-Capacity DAG Approximate Max-Flow & Min-Cut (M2-1)
        │  (Capacity Generalization: R2-2)
        ▼
[C] General-Capacity DAG Approximate MFMC Oracle
        │  (R2-3A: Oracle-based DAG Projection [arXiv:2604.04752 Sec. 6] → m^{1+o(1)})
        │  (R2-3B: Compress Projection to polylog OR Direct General-Graph MTPO → Õ(m))
        ▼
[D] General Directed Approximate Max-Flow & Min-Cut
        │  (Residual Iteration + Near-Linear Integral Flow Rounding [arXiv:1507.08139])
        ▼
[E] Exact Directed Maximum Flow
```

---

## 2. Core Primitive: Monotone Threshold Path Oracle (MTPO)

Given a **fixed directed DAG** $G = (V, E)$, fixed terminals $(s, t)$, monotonically increasing positive edge weights $\ell_e$ (initialized to $\delta = \frac{1}{2\alpha m}$), and approximation parameter $\alpha \ge 1$:
- **`MTPO.query(s, t)`** returns either:
  1. A simple $s$-$t$ path $P$ with $\ell(P) \le 1$, **or**
  2. A valid certification that $\mathrm{dist}_\ell(s, t) > 1/\alpha$.
- **Self-induced update:** Every time `query` returns a path $P$, every edge $e \in P$ is updated by $\ell_e \leftarrow 2 \ell_e$.

### Exact Proven Reduction (Lemmas 1–4, Lean-Verified in `route2/lean_proofs/R2_0_MTPO_Reduction.lean`)
- **Total output & update volume:** Every edge doubles at most $K = \lceil \log_2(4\alpha m) \rceil$ times $\implies \sum_i |P_i| \le m K = O(m \log(\alpha m))$.
- **Flow guarantee:** Setting $f = x / K$ gives a feasible unit-capacity flow with $|f| \ge \frac{F^*}{2\alpha K}$.
- **Cut certificate:** One static DAG shortest-path + distance-threshold sort sweep gives a cut $(S_r, V \setminus S_r)$ with $c(S_r, V \setminus S_r) \le \frac{3}{2} \alpha K |f|$.
- **Exact outer loop (Section 5):** With any $\beta$-approximate flow oracle + near-linear integral flow rounding, $O(\beta \log(mU))$ rounds drop residual flow below $2\beta$, finished by $\le \lceil 2\beta \rceil$ standard augmenting paths.
- **THE TRUE BOTTLENECK (Stage R2-1):** Output path volume and number of edge doublings are ALREADY $O(m \log(\alpha m))$! The entire open problem of Stage R2-1 is **amortizing the search & rescanning work of MTPO to $O(m \cdot \mathrm{polylog}(n))$ (or $m^{1+o(1)}$ for Goal 2)**.

---

## 3. Six-Stage Execution Plan

| Stage | Core Task | Acceptance Criterion |
| :--- | :--- | :--- |
| **R2-0** | Lean-verify MTPO Lemmas 1–4 + Section 5 residual convergence; build instrumented B1–B5 benchmark suite + integral rounding harness; audit DAG projection interface. | 0 `sorry` Lean proof of outer reductions; verified B1–B5 harness logging queries, path edges, scanned edges, rescan multiplier, update cost, cut/flow ratio. |
| **R2-1** | **Core Offensive (Track 2C + 2A):** Attack near-linear total search work for **unit-capacity DAG MTPO** under self-induced $\times 2$ updates (covering ALL $F^*$ regimes, not just $\sqrt{n}$). | Concrete MTPO data structure + correctness + amortized work proof, **or** rigorous mathematical counterexamples/lower bounds eliminating candidate mechanisms. |
| **R2-2** | General-capacity DAG approximate MFMC (removing unit-capacity assumption to match DAG projection interface). | Exact interface match with `arXiv:2604.04752` general-capacity DAG MFMC oracle. |
| **R2-3A** | Audit & plug R2-2 into oracle-based DAG projection (`arXiv:2604.04752` Sec. 6). | Complete dependency audit confirming zero min-ratio cycle DS $\implies$ **Goal 2 ($m^{1+o(1)}$)**. |
| **R2-3B** | Compress DAG projection loss to $\mathrm{polylog}(n)$ OR lift MTPO directly to general cyclic directed graphs. | **Goal 1 ($O(m \cdot \mathrm{polylog}(n))$)**. |
| **R2-4** | End-to-end exact directed max-flow integration, Lean 4 library closure, scaling experiments, and bit-complexity / independence audit. | Full verified pipeline + final report. |

---

## 4. Track Priority & Benchmark Protocol

- **Track Priority:** `2C` (Monotone-weight MWU + MTPO, **Highest**) $>$ `2A` (Topological batching / concurrent wavefront as 2C implementation, **High**) $>$ `2B` (Directed cut certification / potential sparsification, **Medium**) $>$ `2D` (Directed $\ell_p$/softmax continuous optimization, **Fallback**).
- **Mandatory Benchmark Suite (B1–B5 + B3-Hard):**
  - **B1 (`G_zigzag`):** $F = \sqrt{n}$ parallel paths crossed by 1 shorter zig-zag decoy.
  - **B2 (`G_cascading_zigzag`):** $k = \Theta(\log n)$ nested cascading zig-zag decoys.
  - **B3 (`G_bottleneck_layered_DAG`):** General intermediate-$F^*$ layered DAGs ($\alpha \in \{1/3, 1/2, 2/3\}$) including **B3-Grid/Serial-Diamond** (adversarial to lazy exact distance labels!).
  - **B4 (`G_cyclic_residual`):** Residual graphs with backward edges and cycles after round 1 integral push.
  - **B5 (`G_sparse_bipartite_mix`):** Mixed sparse bipartite matching graphs.
- **Mandatory Instrumentation Metrics (per `ref/Route2_Roadmap.md` §6):**
  1. Query count; 2. Total output path edges ($\sum |P_i|$); 3. Actual scanned edges; 4. **Rescan multiplier** ($\text{scanned} / m$); 5. Update cost; 6. Cut/flow ratio; 7. Memory / peak state.

---

## 5. Directory Layout (`route2/`)

```
/mnt/raid0/Jirong/icml/TCS_Network/route2/
├── 00_ROUTE2_ROADMAP.md          # Aligned master roadmap (this file)
├── 01_ROUTE1_AND_REF_RECAP.md    # Archival recap of Route 1 + ref/1..17.png reviews
├── 02_R2_0_AND_R2_1_SPRINT1.md   # Stage R2-0 completion + Stage R2-1 Sprint 1 findings
├── experiments/
│   ├── benchmarks.py             # B1–B5 generators, exact flow, integral rounding, metrics
│   └── r2_1_mtpo_diagnostics.py  # MTPO candidate mechanisms & scaling stress-tests
└── lean_proofs/
    ├── audit_route2.sh           # Independent Lean 4 audit script for Route 2
    └── R2_0_MTPO_Reduction.lean  # Machine-checked MTPO Lemmas 1–4 & Residual Convergence
```
