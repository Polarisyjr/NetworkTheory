# Clean-SOTA Master Charter: Matching $m^{1+o(1)}$ Exact Max-Flow with Radically Cleaner New Data Structures

**Isolated Workspace:** `/mnt/raid0/Jirong/icml/TCS_Network/clean_sota/`  
**Strict Isolation:** Does not modify any root Route 1 files or any archived `route2/` files.  
**Scientific Standard:** Strict mathematical honesty. Every positive architecture is subjected to adversarial red-teaming, exact complexity & adaptivity auditing, Lean 4 formalization of core algebraic/structural lemmas (0 `sorry`, pure standard axioms), and live Python verification.

---

## Dual-Track Mission

| Track | Directory | Core Objective | What Legacy SOTA Complexity It Eliminates |
| :--- | :--- | :--- | :--- |
| **Track A** | `clean_sota/track_A_clean_ipm/` | Match $m^{1+o(1)}$ exact min-cost / max-flow inside the clean $\ell_1$-IPM outer loop via a **radically simpler, modular dynamic min-ratio cycle data structure**. | Targets eliminating **dynamic expander pruning** (Saranurak–Wang), **KMPG24 deterministic dynamic vertex sparsifiers**, and/or **complex dynamic core-graph edge maintenance**. |
| **Track B** | `clean_sota/track_B_dag_no_ipm/` | Match $m^{1+o(1)}$ exact directed max-flow **completely independent of $\ell_1$-IPM & min-ratio cycle data structures** (via $m^{1+o(1)}$ general-capacity DAG $n^{o(1)}$-approx MFMC + audited DAG Projection `arXiv:2604.04752`). | Eliminates the **entire IPM + dynamic cycle-oracle paradigm** via Flow-Shortcut Graphs / Weighted Push-Relabel / Recursive DAG Sparsification. |

---

## Mandatory Audit Checklist (Both Tracks)
1. **Recourse & Rebuild Accounting:** Track EVERY update, split, rebuild, and inner scan; verify $r^d \cdot \gamma^d = m^{o(1)}$ (never hide $\beta^d = m$ recourse blowup!).
2. **Adaptive Adversary Soundness:** Explicitly audit whether randomness is exposed to adaptive IPM / residual feedback, and prove exact de-adaptivization / epoch-freezing or deterministic guarantees.
3. **End-to-End Correctness:** Verify exact flow conservation, capacity feasibility, and witness/cut certificates on general sparse graphs (2D grids, expanders, `Serial-Diamond`, `Compound`, `H1_hidden_diam`, `H2_dir_asym`, `H5_fwd_rc_ladder`).
4. **Machine-Checked Core Theorems:** Independent Lean 4 audit scripts (`audit_trackA.sh` & `audit_trackB.sh`) verifying 0 `sorry`, 0 warnings, and pure standard axioms `[propext, Classical.choice, Quot.sound]`.
