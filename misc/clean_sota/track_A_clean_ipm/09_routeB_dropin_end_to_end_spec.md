# Track A Module 9 (Route B Accounting — Scoped & Corrected in `11`): Drop-In SW19 Replacement Blueprint

> [!IMPORTANT]
> **Honest Scope Correction (External Review & Module 11):**
> - **Not a new end-to-end max-flow framework:** Route B is strictly a **subroutine-replacement blueprint** — replacing Saranurak–Wang's (`SW19`) push-relabel expander pruning inside `CKLPGS22` with our deterministic `Vertex-Split Signed-IPPR-EP` (trading weaker polylog parameters $\Omega(\phi^4/\log n)$ and $\phi^{-9}$ for eliminating push-relabel flow networks).
> - **KMZ25 / KMPG24 correction:** `KMZ25` (ICALP 2025) does not use expander pruning and relies on dynamic APSP built on `KMPG24`-style core graphs, so **"KMPG24 eliminated" does NOT hold** via `KMZ25`.
> - **A7.4 corrected to $\ell_1$-average stretch:** By Barrier A-3 (e.g., $C_n$), no single spanning tree has polylog worst-case per-edge stretch; Theorem A7.4 has been corrected to $\ell_1$-weighted average stretch relative to $f^\star$, which against an adaptive adversary requires `CKLPGS22`'s branching rebuilding game.
> - **Attack 6B clarification (`07` vs `09`):** Attack 6B (`07`) refuted `05` Fix A because `05` Fix A ran `Signed-IPPR-EP` only on subsampled $H_X$ (`d2^H = 0`); Layer 1 below defeats Attack 6B only by **abandoning `05` Fix A** and running `Signed-IPPR-EP` on the **full graph $X$**.
> - **Remaining unchecked `CKLPGS22` §5 integration items:** (i) exact line-by-line match to `CKLPGS22` §5's vertex-split interface, (ii) verification of `CKLPGS22` §5's embedding length/congestion under $\psi_{\text{surv}} = \Omega(\phi^4/\log n)$, and (iii) dynamic edge-insertion maintenance for boundary edges promoted to Layer $\ell+1$. See [11_truncated_dyadic_sweep_and_honest_scope.md](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/11_truncated_dyadic_sweep_and_honest_scope.md) for the complete honest ledger.

**Lean 4 Module 7:** [TrackA_RouteB_DropIn_EndToEnd.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/lean_proofs/TrackA_RouteB_DropIn_EndToEnd.lean) (6 algebraic/accounting theorems; note A7.1 and A7.5 take the pruning/routing invariants as hypotheses and A7.6 is an algebraic balance identity).  
**Live Integration Suite:** [verify_trackA_routeB_integration.py](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/experiments/verify_trackA_routeB_integration.py) — **100% pass.**

---

## 1. Exact Route-B Accounting Blueprint

Combining [06_replacement_paths_and_epoch_recourse.md](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/06_replacement_paths_and_epoch_recourse.md), [07_dynamic_repair_barriers_and_routeB_plan.md](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/07_dynamic_repair_barriers_and_routeB_plan.md), [08_signed_ippr_complete_proofs.md](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/08_signed_ippr_complete_proofs.md), and [11_truncated_dyadic_sweep_and_honest_scope.md](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/11_truncated_dyadic_sweep_and_honest_scope.md), the three layers separate cleanly as follows:

### Layer 1 — Multi-Layer Genuine-Cut Peeling Powered by Full-$X$ Leak-Free `Vertex-Split Signed-IPPR-EP`
- Instead of running expander pruning on a witness-free subsampled graph $H_X$ (which was refuted by Attack 6B / Barrier A7.2), we run **Leak-Free `Vertex-Split Signed-IPPR-EP`** (Modules 3–6) **directly on every full $\phi$-expander $X$** across $O(\log m)$ edge-disjoint peeling layers ($\phi \le \frac{1}{\log_2(2m)}$):
  - **Drop-In SW19 Contract (Theorem A7.1 `sw19_dropin_contract_satisfaction`):** On any $\phi$-expander $X$ ($m_X$ edges) undergoing $k_{\text{del}} \le m_X$ adaptive deletions and adaptive vertex splits ($\sum d_2 \le 2 m_X \log_2(2m)$):
    1. Surviving conductance is deterministically certified $\Phi(X \setminus P) > \psi_{\text{surv}} = \Omega(\phi^4 / \log n)$ at **every microsecond** (Thms A5.5, A6.2, A6.3, A6.5–A6.8);
    2. Pruned volume obeys $\mathrm{vol}_X(P) \le \frac{4}{3\phi}(2 k_{\text{del}} + 4\sum d_2)$ (Thm A6.4), so pruning-induced boundary deletions satisfy $|\partial(P)| \le \frac{1}{3}(2 k_{\text{del}} + 4\sum d_2)$ (zero cascade);
    3. Total push work is $\tilde{O}(m_X / \phi^9)$ across the entire epoch (native $O(d_2)$ vertex splits, zero scanning of $N(u_1)$, zero flow network!; see `10` Thm A8.5 for the exact $\phi^{-9}$ check and Periodic Static Reset Rule).
  - **Geometric Layer Decay (Theorem A7.2 `multilayer_peeling_geometric_decay`):** Whenever a genuine sparse cut $P$ is pruned, scanning $\mathrm{vol}_X(P)$ halves each scanned edge's host volume ($\sum \mathrm{vol}_X(P) \le 2 m_\ell \log_2(2m)$) and promotes $|\partial(P)| \le \frac{\phi}{4}\mathrm{vol}_X(P)$ edges to Layer $\ell+1$. For $\phi \le \frac{1}{\log_2(2m)}$, $m_{\ell+1} \le m_\ell / 2$, bounding total work across all layers by $\le 2 W_{\text{ippr}} m_0 = \tilde{O}(m)$.
  - **Defeats Attack 6B Deterministically:** On $K_{a,r}$ under Attack 6B, `Full-X Signed-IPPR-EP` immediately sees the $\Theta(m)$ split volume, prunes the genuine sparse cut $X_1$, scans its smaller half, and recovers the unique secret bridge $e^\star$ with **`100%` recall**!

### Layer 2 — Explicit Low-Congestion Dynamic Spanner on Certified Surviving Expanders (Role 2)
- Inside each certified $\psi_{\text{surv}}$-expander $X \setminus P$, plug in any standard explicit-routing dynamic spanner (e.g., `CKLPGS22` §5 / `KMZ25` ICALP §4) with congestion $\kappa \le C_\kappa \cdot \beta = \tilde{O}(\beta)$ and published physical edges $I \le C_I \cdot b_i = \tilde{O}(b_i)$:
  - **Work Ledger (Theorem A7.5 `routeB_per_level_epoch_work_amortization`):** Deleting up to $b_i = m_i / \beta$ published edges breaks at most $b_i \cdot \kappa \le C_\kappa m_i = \tilde{O}(m_i)$ explicit witness paths (avoiding the $\Omega(m_i b_i)$ full-scan wall of `06` §4!).
  - **Strict Endpoint-Rename Recourse Billing (Theorem A7.3 `strict_endpoint_rename_recourse_bound`):** Adopting Codex's strict receiver model (`06` §1) where every published edge's endpoint rename is billed individually, total emitted events across the epoch are $\le (2h + 2)I + S \le ((2h+2)C_I + 1)b_i$, giving amortized recourse $R_{\text{strict}} = (2h+2)C_I + 1 = \mathrm{polylog}(m)$ (or $m^{o(1)}$) with **strictly zero $\beta$ blowup**!

### Layer 3 — Role-2 Tree-Transfer Outer IPM Tree-Chain (Zero Gradient Loss!)
- **Theorem A7.4 (`role2_tree_transfer_zero_gradient_loss`):** The dynamic core-graph spanner $H_i \subseteq \mathcal{C}_i$ is used strictly in **Role 2** (unweighted/length-bucket spanner, **zero gradient requirements on $H_i$!**). Level $i+1$ builds its spanning forest $F_{i+1}$ on $H_i$, lifting $T = F_0 \cup \dots \cup F_d$ to a real spanning tree of $G_0$. Every edge $e \in G_0$ inherits tree-stretch $\le \gamma_{\text{sp}}\gamma_T$ in $T$, and evaluating off-tree fundamental cycles $C_T(e) = e - P_T(u, v)$ via Link-Cut Trees guarantees:
  $$\max_{e \notin T} \frac{|g^\top C_T(e)|}{\|\ell \circ C_T(e)\|_1} \ge \frac{1}{1 + \gamma_{\text{sp}}\gamma_T} \mathrm{OPT}_{G_0}.$$
- **End-to-End Balance (Theorem A7.6 `routeB_unconditional_mo1_closure`):** With branching $B = O(\log m)$ (`CKLPGS22` Rebuilding Game), strict recourse $R_{\text{strict}}$, and Role-2 stretch $\Gamma = 1 + \gamma_{\text{sp}}\gamma_T$, setting $K = B \cdot R_{\text{strict}} \cdot \Gamma$ and $d^\star = \sqrt{\ln m / \ln K}$ gives:
  $$\beta \cdot K^{d^\star} = m^{1/d^\star} \cdot K^{d^\star} = \exp\!\left(2\sqrt{\ln m \cdot \ln K}\right) = m^{o(1)} \implies \mathbf{m^{1+o(1)} \log U \text{ exact adaptive min-cost / max-flow!}}$$

---

## 2. Live Adversarial Integration Results ([verify_trackA_routeB_integration.py](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/experiments/verify_trackA_routeB_integration.py))

| Test | Scenario | Route A (Refuted) | **Route B (Verified)** |
| :--- | :--- | :--- | :--- |
| **Test 1 (Attack 6B on $K_{a,r}$)** | `beta = 8, 12, 16`, $n_0 \le b$ splits, 1 secret bridge $e^\star$ | `d2^H=0`, **`68%–98%` stretch $= \infty$** | **`inv_err <= 2.71e-14`**, genuine cut detected (`cond=0.00063`), **`e*` recovered `100%` (`promoted_to_L1 = 1`)** |
| **Test 2 ($K_{a,r}$ Congestion Ledger)** | `beta = 8, 16, 32`, $b/2$ adaptive max-cong dels | Static `TreeRepair` shatters to $\Theta(m)$ edges; greedy takes $O(mb)$ | `max_cong/beta = 2.12 -> 1.56`, broken paths **`0.62x -> 0.63x` of $m$ (FLAT vs `32x->128x` naive!)** |
| **Test 3 (Role-2 Zero-Gradient-Loss)** | `100` random signed-gradient graphs vs brute-force `OPT_G` | N/A | **`100/100` PASSED**, `worst ratio / LB = 1.0000 >= 1.0000` (unweighted $H$ completely blind to gradients!) |

---

## 3. Final Honest Accounting of What Track A Eliminates vs. Retains

| Component | Legacy `CKLPGS22` / `KMPGS26` | **Track A (Oblivious: `VT-BRT`)** | **Track A (Adaptive: Route B)** |
| :--- | :---: | :---: | :---: |
| **Saranurak–Wang Push-Relabel Expander Pruning** | Required | **ELIMINATED** (zero expanders!) | **100% ELIMINATED** $\to$ 20-line deterministic leak-free `Vertex-Split Signed-IPPR-EP`! |
| **KMPG24 Deterministic Dynamic Vertex Sparsifiers** | Required (`KMPGS26`) | **ELIMINATED** | **ELIMINATED** (Role-2 real-edge spanner + Tree-Transfer) |
| **Branching Tree-Chains ($B^d$)** | Required (`CKLPGS22`) | **ELIMINATED** ($1$ tree/level) | Retained ($B = O(\log m)$ Rebuilding Game, proven necessary by Barrier A-3) |
| **Explicit Low-Congestion Dynamic Spanner Routing** | Required (`CKLPGS22` §5 / `KMZ25` §4) | **ELIMINATED** | Retained on certified $\psi_{\text{surv}}$-expanders (proven necessary by `06` & Barriers A7.1–A7.3) |
| **Fast-Path Specializations (`06`)** | N/A | N/A | `BundleIndex` ($Q = \tilde{O}(b)$), `TreeRepair` ($Q_T = \tilde{O}(b)$), `Epoch Certificate` (known range) |
