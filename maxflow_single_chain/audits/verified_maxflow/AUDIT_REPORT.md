# Independent End-to-End Verification & Audit Report: Single-Chain Dual-Cut Directed Max-Flow

**Workspace**: `/mnt/raid0/Jirong/icml/TCS_Network/verified_maxflow/`  
**Scope**: Independent, zero-touch-on-source verification of the single-chain dual-cut $O(n) + m \exp(O(\sqrt{\log m \log \log m}))$ directed maximum-flow algorithm (read-only snapshot of `route1_cleanrepo/proofs/` + 4 new Lean 4 bridge modules + standalone adversarial end-to-end Python implementation & verifier).  
**Constraint Check**: `/mnt/raid0/Jirong/icml/TCS_Network/route1_cleanrepo/` was treated strictly read-only throughout.

---

## 1. Executive Verdict

1. **Lean 4 End-to-End Dependency DAG (154 modules, 672 public theorems + 1 private helper)**:
   - **100% single-sink connected DAG** rooted at [`B04_MainTheorem.lean`](lean/bridge/B04_MainTheorem.lean) (154/154 modules reachable, 0 unreachable modules).
   - **0 errors, 0 Lean warnings, 0 `sorry`, 0 `admit`, 0 custom `axiom` declarations**.
   - Every single theorem depends strictly on standard Lean 4 / Mathlib axioms: `[propext, Classical.choice, Quot.sound]`.
   - **Closed Gaps**: Four new bridge modules (`B01`–`B04`, 1,411 LOC, 29 new machine-verified theorems) close the previously disconnected links:
     - [`B01_MaxFlowReduction.lean`](lean/bridge/B01_MaxFlowReduction.lean): Arbitrary directed capacitated network `Network V E` $\to$ M101 transshipment reduction $\to$ `M260_Decode.success` $\implies$ **exact integer maximum flow + Ford–Fulkerson residual minimum $s$-$t$ cut** (`Flow G xf F ∧ Cut G cutS ∧ F = Certificate.cap G cutS`), proved completely from first principles (including the full simple augmenting-path theorem `maxflow_no_resPath`).
     - [`B02_DualBarrierLink.lean`](lean/bridge/B02_DualBarrierLink.lean): M102 truncated log-barrier $Q_\lambda(y)$ $\implies$ `slack_floor` ($V \le 1/S^{16}$), `Quiet.Input`, `Quiet.Remote`, `Endpoint.Stage`, and `stage_doubling` ($\lambda \mapsto 2\lambda$).
     - [`B03_AsymptoticSchedule.lean`](lean/bridge/B03_AsymptoticSchedule.lean): Wires `M248_Cutoff.group` ($3/8 \le 1/2$) into `M139_Deadline` doubling schedule ($S^{-16}$ failure probability after $16b$ fresh trials + expected work bound) and proves the exact non-asymptotic subpolynomial exponent bound $C^{\alpha r} \le C^\alpha \exp(\alpha \sqrt{\log S \cdot \log C})$ (`subpoly_exponent_bound`, `J_subpoly_bound`).
     - [`B04_MainTheorem.lean`](lean/bridge/B04_MainTheorem.lean): Exposes three unified top-level theorems:
       1. `exact_flow_cut_from_final_stage` (**ZERO data-structure assumptions**): any final-stage M102 dual potential yields a certified exact integer max-flow and min-cut on the original directed network `G`.
       2. `normal_leaf_on_maxflow_network`: directly instantiates `M276_NormalBill.leaf` on the M101 transshipment reduction of `G` using `B01`'s `trSupply_balanced` and `trCost_ints`.
       3. `main_single_chain_maxflow`: single unified high-probability + expected $m \cdot \exp(O(\sqrt{\log S \cdot \log C}))$ bound parameterized by a single, transparent, audited `DataStructureRealization` interface.

2. **Standalone Adversarial End-to-End Python Solver & Empirical Audit (30/30 instances across 8 families)**:
   - Built completely from scratch in [`solver_e2e.py`](python/solver_e2e.py) (1,352 LOC) with an independent exact Dinic reference oracle ([`oracle_dinic.py`](python/oracle_dinic.py)).
   - Combines **all** subsystems simultaneously in one live loop: M101 transshipment + jitter + co-shift/slack decoding, M102 exact integer-grid truncated log-barrier outer loop, M113/M160 Dijkstra cone tree + integer MWU family, M126/M162 local rooted forest with non-zero initial potential handoff, M151/M174/M152 diffusion + frozen-sample sparsifier, M154/M98 edge clocks, M183 terminal SAP oracle, and M125/M235 escalation coins.
   - **30/30 instances passed** in 226.10s (12-core parallel) with **3,274,522 dual steps** (including **356,588 strict `S^48`-grid steps** verifying live $32 J^2 \Delta Q \ge 1$ and $s_{\text{new}} \ge -1/S^{16}$), **12,138,220 M154 alerts**, **4,893,378 M98 cache updates**, **39,713 window overflows**, **45,481 non-zero initial-potential handoff layers**, **6,317 M151 diffusion clusters**, and **229 random-sampled sparsifier clusters ($p < 1$)**.
   - **Real Integration Bugs Caught & Verified During Adversarial Testing**:
     1. *M152 Frozen-Sample Violation*: Initially re-running random sparsification during `ForestLayer.sync()` violated `actual_cut_w <= C` on `counterex_N_r2` ($2.83\times$ overestimate). Implementing true M152 frozen-sample caching (sparsifier runs once at layer install; `sync()` maintains a persistent `delta_out_edges` buffer keyed by edge ID and propagates all modified endpoints into `next_req`) + upper-domination scaling (`2 * w * inv_p`) + M184 level distortion factor $2^{\text{lvl}}$ eliminated every single violation across all 3.27M steps.
     2. *Big-Int Capacity Cap in Terminal Oracle*: A hardcoded `1 << 200` initial push cap in `terminal_cut_oracle`'s DFS stalled when $T^2/\text{floor} > 2^{200}$ on instances with large isolation multiplier $A$; replacing it with exact `total_pos` yielded a $72\times$ speedup and handled $>1200$-bit `S^48` arithmetic cleanly.

---

## 2. Lean 4 Verification Coverage & Honest Boundary Audit

### 2.1 Machine-Checked Build & DAG Audit Statistics

Reproduce with:
```bash
source /mnt/raid0/Jirong/icml/lean_accel/env.sh
python3 -B /mnt/raid0/Jirong/icml/TCS_Network/verified_maxflow/scripts/build_lean.py
python3 -B /mnt/raid0/Jirong/icml/TCS_Network/verified_maxflow/scripts/audit_dag.py
```

| Metric | Verified Value |
| --- | --- |
| Total Lean 4 modules | **154** (150 core + 4 bridge) |
| Modules reachable from `B04_MainTheorem` | **154 / 154 (100%)** |
| DAG sink modules | **1** (`B04_MainTheorem`) |
| DAG leaf (source) modules | **23** |
| Public theorems verified (`#print axioms`) | **672** (643 core + 29 bridge) |
| Private helper theorems | **1** (`net_eq_sum` in `B01`) |
| `sorry` / `admit` occurrences | **0** |
| Custom `axiom` declarations | **0** |
| Lean compiler warnings | **0** |
| Axioms used across all 672 theorems | **`Classical.choice`, `Quot.sound`, `propext`** |

### 2.2 What Is Machine-Proved With ZERO Extra Assumptions

1. **Exact Reduction & Primal-Dual Certification (`B01` + `B02` + `B04.exact_flow_cut_from_final_stage`)**:
   - Starting from *any* finite directed capacitated network `G : Certificate.Network V E` with non-negative integer capacities `capN : E → ℕ`, the M101 transshipment graph `(trTail G, trHead G, trSupply G capN, trCost capN)` has balanced integer supply (`trSupply_balanced`), positive integer costs (`trCost_ints`, `trCost_pos`), and zero star-arc flow at any integer optimum (`opt_zero_star`).
   - Any final-stage M102 dual potential $y$ at $\lambda = S^8$ meeting the barrier gap bound $S^8 \cdot \text{opt} - Q_{1/S^{32}, S^8}(y) \le 48 b m$ produces `Endpoint.Stage` (`mkEndpointStage`) $\to$ `M257_Endpoint.last` $\to$ `M260_Decode.decode` $\to$ `B01.decode_exact_flow_and_cut`, certifying an exact integer flow $x$ and $s$-$t$ cut $S$ with `Flow G x F ∧ Cut G S ∧ F = cap G S`.
2. **Core Algorithmic Mathematics (`M101`–`M280`, 150 modules, 643 theorems)**:
   - Isolation lemma & perturbation uniqueness (`M130`–`M132`, `M255`–`M260`).
   - Truncated log-barrier shift progress $32 J^2 \Delta Q \ge 1$ & stage doubling (`M102_Shift`, `B02_DualBarrierLink`).
   - Local rooted forest & static subtree-sum selector (`M103`–`M104`, `M126`, `M162`).
   - Low-stretch cone tree & integer MWU tree family (`M113`, `M160`, `M175`–`M182`).
   - Self-contained diffusion decomposition, height pruning, weight-band packing, and frozen-sample sparsifier (`M136`, `M151`–`M152`, `M165`, `M174`, `M278`–`M280`).
   - Edge clocks, double-threshold cache, and dyadic boundary change detection (`M98`, `M154`).
   - Terminal SAP routing/cut oracle (`M183_Terminal`, `M146_Quiet`).
   - Single-chain escalation coins, prefix work accounting, normal leaf billing, node attachment, and single-trial cutoff $\le 3/8$ (`M125`, `M231`–`M253`, `M262`–`M276`, `M248_Cutoff`).
   - Doubling deadline schedule ($S^{-16}$ failure probability + expected work) and non-asymptotic subpolynomial exponent $C^{\alpha r} \le C^\alpha \exp(\alpha \sqrt{\log S \cdot \log C})$ (`M139_Deadline`, `B03_AsymptoticSchedule`).

### 2.3 Transparent Audit of the Remaining Interface (`DataStructureRealization`)

In [`B04_MainTheorem.lean`](lean/bridge/B04_MainTheorem.lean#L112-L125), `main_single_chain_maxflow` depends on a single explicit structure `DataStructureRealization` with **zero hidden fields**:

```lean
structure DataStructureRealization
    (G : Network V E) (capN : E → ℕ) (Q : Params) (rSeed : ℕ) (A : ℝ) where
  rPos : 0 < rSeed
  rRoom : 8 * Fintype.card (TE V E) ≤ rSeed
  tree : Seed (TE V E) rSeed → Route1.Experiment.Tree
  valid : ∀ z, Valid (budget Q)
    (tie (TransportTie.feasible (trTail G) (trHead G) (shift starV (trSupply G capN)))
      (fun j => A * trCost (V := V) capN j) z)
    (start Q) (tree z)
```

**What this honestly means (the exact remaining formalization boundary)**:
- Lean **does** machine-verify every mathematical lemma composing the execution tree:
  - internal escalation/rebuild nodes (`M253_NodeCall`, `M237_Fresh`, `M238_Phase`, `M231_Install`, `M233_StableLayer`),
  - normal leaves (`M276_NormalBill.leaf`, instantiated on `G` in `B04.normal_leaf_on_maxflow_network`),
  - outer cutoff (`M248_Cutoff.group`), deadline tail (`M139_Deadline`), and subpolynomial exponent (`B03_AsymptoticSchedule`).
- What Lean **does NOT** yet formalize inside the kernel is a **concrete imperative Word-RAM operational semantics / pointer-machine interpreter** showing that a specific C/Python/RAM program compiles to `R.tree z` and obeys the Word-RAM step count `out.work` and `Valid` inductively at every machine instruction (including exact pointer-based dynamic forest updates and `hOrd : ordinary Q + 1 ≤ mScale * C^(alpha * r)` instantiation of the `Params` tuple `Q` from concrete $(n, m, U)$).
- That operational correspondence is the exact gap our **standalone adversarial Python E2E solver** empirically stress-tests below across 3.27M live dual steps.

---

## 3. Adversarial End-to-End Python Solver Results

Reproduce with:
```bash
python3 -B /mnt/raid0/Jirong/icml/TCS_Network/verified_maxflow/python/test_adversarial_suite.py
```

### 3.1 Aggregate Telemetry (30/30 Cases Passed, 0 Assertion Failures)

| Metric | Verified Total |
| --- | --- |
| Instances passed (exact integer flow == min-cut == Dinic) | **30 / 30** (8 adversarial families) |
| Total wall-clock time (12 workers) | **226.10 s** |
| Total dual potential steps verified | **3,274,522** |
| — Level-0 rooted forest moves (`move_0`) | **2,909,468** |
| — Level-1 rooted forest moves (`move_1`) | **354,255** |
| — Level-2 terminal SAP moves (`move_2`) | **10,799** |
| Strict `S^48`-grid steps verifying live $32 J^2 \Delta Q \ge 1$ & $s_{\text{new}} \ge -1/S^{16}$ | **356,588** |
| M154 edge-clock alerts processed | **12,138,220** |
| M98 double-threshold cache updates | **4,893,378** |
| Window overflows & suffix rebuilds (`ovf`) | **39,713** |
| Layers installed with non-zero initial potential handoff (`nz`) | **45,481** |
| M151 diffusion clusters decomposed (`diff`) | **6,317** |
| M136/M165 random sparsifier clusters sampled with $p < 1$ (`sp`) | **229** |

### 3.2 Per-Instance Results Across All 8 Adversarial Families

| Family | Case | $n$ | $m$ | $F = \text{cut}$ | Steps | `ovf` | `mv=(L0,L1,L2)` | `nz` | `diff` | `sp` | Time |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 1. Edge Cases | `single_arc` | 2 | 1 | 3 | 5,959 | 87 | (5948, 0, 11) | 91 | 0 | 0 | 0.44s |
| 1. Edge Cases | `triangle_classic` | 3 | 3 | 3 | 13,059 | 192 | (12866, 193, 0) | 201 | 0 | 0 | 1.40s |
| 1. Edge Cases | `disconnected_zero` | 4 | 2 | 0 | 13,589 | 215 | (13548, 0, 41) | 238 | 0 | 0 | 1.46s |
| 1. Edge Cases | `zero_cap_arcs` | 4 | 4 | 3 | 18,636 | 290 | (18631, 5, 0) | 309 | 0 | 0 | 2.42s |
| 1. Edge Cases | `parallel_and_reverse` | 4 | 7 | 7 | 32,589 | 452 | (32582, 0, 7) | 462 | 0 | 0 | 5.43s |
| 1. Edge Cases | `diamond_antiparallel` | 4 | 6 | 20 | 29,054 | 431 | (29000, 0, 54) | 459 | 1 | 0 | 4.61s |
| 2. Counterex N | `counterex_N_r2` | 8 | 11 | 3 | 57,469 | 856 | (55198, 2153, 118) | 904 | 20 | 0 | 14.52s |
| 2. Counterex N | `counterex_N_r3` | 12 | 17 | 3 | 101,255 | 1,245 | (90526, 10495, 234) | 1,325 | 168 | 0 | 36.54s |
| 2. Counterex N | `counterex_N_r4` | 16 | 23 | 3 | 159,480 | 1,820 | (130646, 28652, 182) | 1,932 | 279 | 0 | 75.46s |
| 3. Serial DAG | `serial_dag_k3` | 8 | 12 | 5 | 71,423 | 995 | (69604, 1785, 34) | 1,062 | 41 | 0 | 19.85s |
| 3. Serial DAG | `serial_dag_k5` | 12 | 20 | 5 | 149,545 | 1,554 | (117953, 30637, 955) | 1,670 | 194 | 0 | 61.91s |
| 3. Serial DAG | `serial_dag_k7` | 16 | 28 | 5 | 263,291 | 2,515 | (190853, 71784, 654) | 2,776 | 1,504 | 20 | 150.99s |
| 4. Multi-Scale | `multiscale_6v` | 6 | 9 | 271 | 58,972 | 824 | (58969, 0, 3) | 857 | 0 | 0 | 14.15s |
| 4. Multi-Scale | `multiscale_8v` | 8 | 13 | 79 | 94,935 | 1,317 | (94924, 0, 11) | 1,422 | 125 | 1 | 31.56s |
| 5. Dense Bip. | `dense_bipartite_10v` | 10 | 24 | 30 | 175,615 | 1,935 | (138875, 36507, 233) | 2,056 | 671 | 0 | 79.71s |
| 6. Random | `random_digraph_0` | 7 | 14 | 2 | 92,371 | 1,055 | (64415, 27610, 346) | 1,235 | 717 | 0 | 27.30s |
| 6. Random | `random_digraph_1` | 9 | 21 | 20 | 132,658 | 1,403 | (108472, 23470, 716) | 1,587 | 480 | 4 | 55.08s |
| 6. Random | `random_digraph_2` | 7 | 13 | 0 | 67,504 | 1,003 | (67504, 0, 0) | 1,040 | 34 | 0 | 19.58s |
| 6. Random | `random_digraph_3` | 8 | 12 | 0 | 69,972 | 1,070 | (69972, 0, 0) | 1,083 | 7 | 0 | 19.92s |
| 6. Random | `random_digraph_4` | 5 | 7 | 1 | 36,905 | 518 | (36883, 0, 22) | 526 | 3 | 0 | 6.58s |
| 6. Random | `random_digraph_5` | 7 | 18 | 16 | 94,968 | 1,259 | (94099, 828, 41) | 1,353 | 184 | 1 | 33.94s |
| 6. Random | `random_digraph_6` | 7 | 18 | 21 | 476,693 | 6,485 | (476693, 0, 0) | 7,440 | 690 | 1 | 170.04s |
| 6. Random | `random_digraph_7` | 5 | 8 | 5 | 40,492 | 551 | (40492, 0, 0) | 599 | 1 | 0 | 8.01s |
| 6. Random | `random_digraph_8` | 6 | 10 | 18 | 51,274 | 684 | (51268, 0, 6) | 744 | 7 | 0 | 11.97s |
| 6. Random | `random_digraph_9` | 9 | 19 | 0 | 106,739 | 1,262 | (104981, 1605, 153) | 1,384 | 226 | 10 | 42.13s |
| 7. Strict `S^48` | `strict_grid_single` | 2 | 1 | 3 | 50,720 | 676 | (49642, 820, 258) | 1,276 | 0 | 0 | 7.83s |
| 7. Strict `S^48` | `strict_grid_triangle` | 3 | 3 | 3 | 94,755 | 1,289 | (90592, 0, 4163) | 2,405 | 0 | 0 | 24.94s |
| 7. Strict `S^48` | `strict_grid_diamond_4v` | 4 | 5 | 5 | 211,113 | 2,739 | (210774, 60, 279) | 3,873 | 36 | 0 | 72.33s |
| 8. Dense Spars. | `dense_multigraph_sparsifier` | 4 | 48 | 48 | 269,386 | 2,499 | (189374, 79126, 886) | 2,610 | 929 | 192 | 185.23s |
| 8. Dense Spars. | `dense_multigraph_exact_quot` | 4 | 48 | 48 | 234,101 | 2,492 | (194184, 38525, 1392) | 2,562 | 0 | 0 | 165.94s |

---

## 4. Artifact Inventory

| File | Purpose |
| --- | --- |
| [`lean/core/M*.lean`](lean/core/) | Read-only 150-module transitive closure of the core proof DAG |
| [`lean/bridge/B01_MaxFlowReduction.lean`](lean/bridge/B01_MaxFlowReduction.lean) | M101 transshipment reduction + Ford–Fulkerson residual min-cut (13 theorems) |
| [`lean/bridge/B02_DualBarrierLink.lean`](lean/bridge/B02_DualBarrierLink.lean) | M102 truncated log-barrier $\to$ `Quiet.Input`/`Remote`/`Endpoint.Stage` + stage doubling (9 theorems) |
| [`lean/bridge/B03_AsymptoticSchedule.lean`](lean/bridge/B03_AsymptoticSchedule.lean) | `M248_Cutoff` + `M139_Deadline` + exact non-asymptotic $\exp(\alpha\sqrt{\log S \log C})$ bound (4 theorems) |
| [`lean/bridge/B04_MainTheorem.lean`](lean/bridge/B04_MainTheorem.lean) | Single-sink top-level theorems + audited `DataStructureRealization` interface (3 theorems) |
| [`scripts/build_lean.py`](scripts/build_lean.py) | Cached parallel Lean 4 compiler enforcing 0 warnings, 0 `sorry`, standard axioms only |
| [`scripts/audit_dag.py`](scripts/audit_dag.py) | Static + manifest single-sink DAG reachability & axiom verifier |
| [`python/oracle_dinic.py`](python/oracle_dinic.py) | Independent exact Dinic max-flow oracle & certificate verifier |
| [`python/solver_e2e.py`](python/solver_e2e.py) | Standalone unified single-chain dual-cut max-flow solver (M101+M102+M113+M126+M151/152+M154+M183+M125) |
| [`python/test_adversarial_suite.py`](python/test_adversarial_suite.py) | 8-family, 30-case parallel adversarial verification suite |
| [`python/results_summary.json`](python/results_summary.json) | Machine-generated telemetry from the verified 30/30 run |
