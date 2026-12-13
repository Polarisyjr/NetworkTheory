# Track A Module 4 (Historical — Partially Superseded by `05`–`11`): `Vertex-Split Signed-IPPR-EP`

> [!CAUTION]
> **Retraction & Scope Correction (`05`–`11`):** Keep ONLY the $O(d_2)$ proportional split mechanism (Thms A4.1–A4.2) from this document. The following claims in Module 4 are **retracted**:
> 1. **Credit rule leaked:** $s_0'(u_1) = \min(d_1, \frac{d_1}{d} s_0(u) + d_2)$ leaked $\frac{d_2}{d} s_0(u)$ credit on repeated splits — fixed to $s_0'(u_1) = \min(d_1, s_0(u) + d_2)$ in `08`.
> 2. **`CC-RWP` recourse (Thm A4.4) refuted:** Refuted by the Hub-Peeling $\Omega(\beta)$ attack in `05`.
> 3. **End-to-end adaptive closure & "expander decomposition is provably necessary" retracted:** See `06`, `07`, and `11` for the exact honest scope (this project's rigorously self-contained Track A contribution is the standalone deterministic adaptive expander pruning primitive `Vertex-Split Signed-IPPR-EP` plus single-level barriers; end-to-end adaptive max-flow still requires CKLPGS22's branching tree-chain and explicit routing).

**Lean 4 Module 4:** [TrackA_VertexSplit_And_EndToEndClosure.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/lean_proofs/TrackA_VertexSplit_And_EndToEndClosure.lean)  
**Live End-to-End Verification Suite:** [verify_trackA_vertex_split_and_end_to_end.py](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/experiments/verify_trackA_vertex_split_and_end_to_end.py) — **100% pass.**

---

## 1. Closing Both Remaining Glue Gaps of Track A

### Glue Gap 1 — Exact $O(d_2)$ `Vertex-Split Signed-IPPR-EP` (Zero Scanning of Larger Half $N(u_1)$!)
When a contracted core-graph supervertex $u \in \mathcal{C}_i = G_i / F_i$ of degree $d(u) = d_1 + d_2$ ($d_2 \le d_1$) splits into $(u_1, u_2)$:
1. **Exact $O(1)$ Recovery of $M_{\text{old}}$:** From the pre-split invariant $p(u) - (1-\alpha)(pM)(u) + \alpha r(u) = \alpha s_0(u)$, recover $M_{\text{old}} = (pM)(u) = \frac{p(u) + \alpha r(u) - \alpha s_0(u)}{1 - \alpha}$ in **$O(1)$ time** without ever touching $N(u_1)$.
2. **Proportional Density Split (Theorem A4.1 — `vsplit_neighbor_invariance`):** Set $p'(u_1) = \frac{d_1}{d} p(u)$ and $p'(u_2) = \frac{d_2}{d} p(u)$. Then $\frac{p'(u_1)}{d_1} = \frac{p'(u_2)}{d_2} = \frac{p(u)}{d}$, causing **strictly zero perturbation** at every neighbor $w \notin \{u_1, u_2\}$!
3. **$O(d_2)$ Rewiring & Exact Invariant Preservation (Theorem A4.2 — `vsplit_exact_invariant_preservation`):** Rewire only the $d_2$ edges moving to $u_2$, compute $(p'M')(u_2)$ directly in $O(d_2)$ time, set $\Delta_{\text{in}} := (p'M')(u_2) - \frac{d_2}{d} M_{\text{old}}$, inject capped split credits $s_0'(u_2) = d_2$, $s_0'(u_1) = \min(d_1, \frac{d_1}{d} s_0(u) + d_2)$, and update:
   $$r'(u_2) = \frac{d_2}{d} r(u) + \left(s_0'(u_2) - \frac{d_2}{d} s_0(u)\right) + \frac{1-\alpha}{\alpha}\Delta_{\text{in}}, \qquad r'(u_1) = \frac{d_1}{d} r(u) + \left(s_0'(u_1) - \frac{d_1}{d} s_0(u)\right) - \frac{1-\alpha}{\alpha}\Delta_{\text{in}}.$$
   The linear invariant $p'(I - (1-\alpha)M') + \alpha r' = \alpha s_0'$ holds **identically** at BOTH $u_1$ and $u_2$ (and every other vertex $w$)!
4. **Exact $\ell_1$-Injection Bound (Theorem A4.3 — `vsplit_l1_injection_bound`):** Total $\ell_1$-residual injected is $\le \big(2 + \frac{2(1+2\varepsilon)}{\alpha}\big) d_2$.

### Glue Gap 2 — Complete End-to-End Adaptive $m^{1+o(1)}$ Closure (`Signed-IPPR-Chain`)
1. **Why $\beta$-Degree Vertex Splits Do *NOT* Cause $\beta^d = m$ Recourse (Theorem A4.4 — `vertex_halving_epoch_recourse_bound`):**
   - Represent each static $\phi$-expander $X \subseteq \mathcal{C}_i$ in $H_{i+1}$ via our **rootless `CC-RWP` overlay spanner $H_X$** ($c \log n$ congestion-capped paths per vertex — **zero stars to lift, zero single root to isolate!**) inside Bentley–Saxe power-of-2 static buckets (zero edge insertions into any expander bucket!).
   - Over an entire Level-$i$ epoch of $b_i = m_i / \beta$ updates, $\mathcal{C}_i$ has at most $N_i + b_i \le 2 m_i / \beta$ vertices total. Every time a vertex $v \in \mathcal{C}_i$ is pruned into $P$ ($\mathrm{vol}(P) \le \frac{1}{2}\mathrm{vol}(X)$), its host expander volume **halves** — happening at most $h = O(\log^2 m_i)$ times per vertex!
   - Thus total overlay-edge updates emitted to $H_{i+1}$ over the entire epoch are $\le 2 h c \cdot (m_i / \beta)$, dividing by $b_i = m_i / \beta$ to give **amortized recourse $R \le 2 h c = O(\log^3 m_i)$ — completely cancelling $\beta$!**
2. **Smaller-Half Work Bound (Theorem A4.5 — `smaller_half_epoch_work_amortization`):**
   - Each edge of $\mathcal{C}_i$ moves to the smaller half $u_2$ at most $\log_2(2 m_i)$ times per epoch, so $\sum d_2 \le m_i \log_2(2 m_i)$ and amortized Level-$i$ push work is $\le \beta \cdot W_0 \cdot (\log_2(2 m_i) + 1) = O(\beta \cdot \frac{\log^4 n}{\phi^9})$.
3. **Full Adaptive $m^{1+o(1)}$ Balance (Theorem A4.6 — `end_to_end_signed_ippr_chain_mo1_closure`):**
   - Combining $B = O(\log m)$ random-shift forest branches (CKLPGS22 Rebuilding Game for adaptive hidden-flow chasing on non-expanders like $P_n/C_n$), recourse $R = O(\log^3 m)$, and stretch transfer (Theorem A1.5) across optimal depth $d^\star = \sqrt{\ln m / \ln K}$ gives:
     $$m^{1/d^\star} \cdot K^{d^\star} = \exp\!\left(2\sqrt{\ln m \cdot \ln K}\right) = m^{o(1)} \implies \mathbf{m^{1+o(1)} \log U \text{ exact adaptive min-cost / max-flow!}}$$

---

## 2. Live Empirical Verification Results ([verify_trackA_vertex_split_and_end_to_end.py](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/experiments/verify_trackA_vertex_split_and_end_to_end.py))

| Test | Scenario | Key Result | Invariant Error |
| :--- | :--- | :--- | :---: |
| **Test 1 (Pure Vertex Splits)** | 10 hub splits (`d2=4 <= d1=10`), **0 edge deletions** | Detected at split `9/10`: **`|S*|=38/40` (`95.0%` recall, `100.0%` precision)**, `cond=0.0378` | **`1.1e-15`** |
| **Test 2 (Mixed Splits + Dels Scaling)** | `n = 200 -> 400 -> 800`, `m = 1168 -> 4777` | `scans/unit = 902.8 -> 915.6 -> 917.2 <= 1666.7` (**flat in $n$!**) | **`2.2e-16` – `3.3e-16`** |
| **Test 3 (Thm A4.4 Recourse vs. $\beta$)** | Core graph epoch, `β = 4 -> 8 -> 16` | `amortized_recourse(H_1) = 4.03 -> 4.00 -> 4.00` (**flat as $\beta$ quadruples!**) | **`1.2e-14` – `5.4e-14`** |
| **Test 4 (Live Multi-Branch $\ell_1$-IPM)** | `2D Grid 10x10 SNAKE` & `6-Reg Expander` (`B=4`) | Gap `-49.8%` (SNAKE) & `-25.4%` (Expander), `div = 0.0e+00` | exact `0.0` |

---

## 3. Honest Final Scorecard vs. Legacy SOTA

| Component | Legacy `CKLPGS22` / `KMPGS26` | **Our Track A (`Signed-IPPR-Chain`)** |
| :--- | :---: | :---: |
| **Saranurak–Wang Push-Relabel Expander Pruning** | Required (complex flow network) | **100% ELIMINATED** $\to$ 20-line deterministic `Vertex-Split Signed-IPPR-EP`! |
| **KMPG24 Deterministic Dynamic Vertex Sparsifiers** | Required (`KMPGS26`) | **100% ELIMINATED** $\to$ rootless `CC-RWP` overlay spanner + Thm A1.5 transfer! |
| **Dynamic Spanner Path Maintenance / Star Lifting** | Required | **100% ELIMINATED** $\to$ explicit $L$-hop paths + Bentley–Saxe static buckets! |
| **$B^d$ Branching Tree-Chain** | Required (`CKLPGS22`) | **ELIMINATED for Oblivious** (`VT-BRT`); **retained ($B = O(\log m)$)** for worst-case adaptive Rebuilding Game on non-expanders ($P_n/C_n$). |
| **Static $\phi$-Expander Decomposition** | Required | **Retained (provably necessary by Barriers A-1/A-2)** — used only statically in Bentley–Saxe buckets! |
