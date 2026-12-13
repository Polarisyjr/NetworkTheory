# Stage R2-1 Sprint 3 Evaluation: Multi-Pass 2A+2C Balancing on Compound DAGs & Lean 4 Closures

**Responding Directly To:** [WHITEBOARD.md](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/WHITEBOARD.md)  
**Isolated Workspace:** `/mnt/raid0/Jirong/icml/TCS_Network/route2/`  
**Lean 4 Status:** 3 Route-2 modules, **15 machine-checked theorems**, 0 `sorry`, 0 warnings, pure `[propext, Classical.choice, Quot.sound]` ([audit_route2.sh](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs/audit_route2.sh))

---

## 1. Executive Verdict (Answering `WHITEBOARD.md` Decision Gate)

We executed the exact Sprint 3 experiment prescribed in [WHITEBOARD.md](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/WHITEBOARD.md): testing **2A+2C multi-pass balancing** (`A3_ResWave`, `A4_SupDem`) and **wavefront+DFS hybridization** (`A5_Hybrid_W+DFS`) against controls (`A1_M3B_DFS`, `A2_M4_BiDir`) across `Serial-Diamond` (fixed $W=20$, $D=20\to 160$), `B3_sym_nemesis` (fixed $F=20$, $R=2\to 16$), and their **series concatenation `Compound(W=20, D, R)`**, counting **100% of inner and outer edge scans** and logging per-block progress per round.

**Unambiguous Verdict:**
1. **None of the 2A+2C multi-pass balancing or hybrid schemes achieves $\tilde{O}(m)$ on the compound DAG:**
   - `A3_ResWave(J = log m)` confirms Codex's exact warning: outer rounds appear flat (`11 → 12 → 13 → 19`), **yet total inner + outer scans still grow linearly in $R$** (`InSw = 40 → 66 → 120 → 179`, `Scan/m = 103.0 → 160.8 → 261.9 → 352.8`) because inner waves merely move block-by-block clearing inside the inner loop.
   - `A4_SupDem(J = 4)` is strictly worse than $J=1$ (`Scan/m = 223.8 → 733.3`).
   - `A1_M3B_DFS` suffers a **live correctness deadlock (`phase_pushed == 0`, `STALL!`)** at $D=80$ on both `Serial-Diamond(W=20, D=80)` (`Cut/Fl = 9.38`) and `Compound(W=20, D=80, R=8)`.
   - `A5_Hybrid_W+DFS` looks flat when only $R$ grows at fixed $D=40$, **but blows up linearly in $D$ on `Compound(W=20, R=8, D = 20 → 40 → 80 → 160)`** (`OutR = 9 → 16 → 37 → 62`, `Scan/m = 37.3 → 77.7 → 186.5 → 332.4`) because the back-half `B3_sym_nemesis` chokes the `M4_BiDir` wave while the deep front-half `Serial-Diamond` poisons the DFS sweep.
2. **Both Lean 4 formalization gaps flagged in `WHITEBOARD.md` are now closed** ([R2_2_Fractional_MWU_And_GraphStarvation.lean](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs/R2_2_Fractional_MWU_And_GraphStarvation.lean)):
   - **Direct Fractional-Flow MWU Reduction:** Proved $2^u - 1 \le u$ on $[0, 1]$ (`two_rpow_sub_one_le_self`), single-round potential bound $\Delta W \le V_t$ (`fractional_mwu_weight_increment`), and cumulative congestion bound $x_e \le K$ (`fractional_mwu_edge_congestion`), showing fractional-flow updates $\ell_e \leftarrow \ell_e 2^{f_e}$ deliver the exact M2-1 flow+cut interface without path decomposition.
   - **Explicit Graph-to-Lemma Block-Progress Bridge:** Proved `graph_block_progress_to_rounds`, explicitly defining block progress as cumulative trap-exit flow $x_r = \sum_t f_t(e_r)$, deriving $x_r \ge K_{\text{block}}$ from $\delta 2^{x_r} \ge D_{\text{exit}}$, and yielding $T \ge R K_{\text{block}} / (2 C_{\text{act}})$.
3. **Strategic Trigger Activated:** Following the decision branch in `WHITEBOARD.md`, **2A+2C multi-pass wavefront balancing is closed**, and **Sprint 4 pivots to Track 2B (direct flow-cut / directed cut-matching / recursive sparse-cut on DAGs)**, with Track 2D (coarse $\ell_p$/softmax continuous optimization) retained as fallback.

---

## 2. Full Experimental Tables ([r2_1_sprint3_multipass_and_compound.py](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/r2_1_sprint3_multipass_and_compound.py) & [r2_1_redteam_hybrid_a5.py](file:///mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/r2_1_redteam_hybrid_a5.py))

### Table 1: Test 3A — Compound (`Serial-Diamond -> Sym-Nemesis`), Fixed $W=20, D=40$, Varying $R = 2 \to 4 \to 8 \to 16$

| Algorithm | $R=2$ (`OutR/InSw`, `Scan/m`, `BlkAvg`) | $R=4$ | $R=8$ | $R=16$ | Cut/Fl | Verdict vs. $R$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`A1_M3B_DFS`** | `13/13`, `20.7`, `1.00` | `10/10`, `15.3`, `2.44` | `14/14`, `18.9`, `3.77` | `12/12`, `15.3`, `5.00` | `1.37–1.43` | Flat in $R$ (killed by $D$ in Table 2!) |
| **`A2_M4_BiDir(J=1)`** | `27/26`, `136.8`, `1.04` | `42/41`, `210.7`, `1.78` | `67/66`, `322.1`, `2.32` | `85/84`, `401.7`, `3.17` | `1.43–1.52` | **Linear blowup in $R$** |
| **`A4_SupDem(J=4)`** | `22/84`, `223.8`, `1.05` | `33/128`, `323.5`, `1.88` | `58/228`, `533.5`, `2.49` | `79/312`, `733.3`, `3.31` | `1.38–1.45` | **Linear blowup in $R$ (worse than $J=1$)** |
| **`A3_ResWave(J=4)`** | `11/40`, `103.0`, `1.90` | `17/60`, `164.1`, `2.44` | `27/104`, `264.5`, `3.92` | `37/144`, `349.9`, `5.08` | `1.45–1.52` | **Linear blowup in $R$** |
| **`A3_ResWave(J=log m)`** | `11/40`, `103.0`, `1.90` | `12/66`, `160.8`, `3.73` | `13/120`, `261.9`, `6.92` | `19/179`, `352.8`, `8.06` | `1.42–1.50` | **Outer flat, total `InSw` & `Scan/m` STILL linear in $R$!** |
| **`A5_Hybrid_W+DFS`** | `16/30`, `79.3`, `1.40` | `16/30`, `76.7`, `2.80` | `16/30`, `77.7`, `5.07` | `14/26`, `67.2`, `6.77` | `1.33–1.44` | Flat in $R$ at $D=40$ (killed by $D$ in Table 2!) |

### Table 2: Test 3B — Compound (`Serial-Diamond -> Sym-Nemesis`), Fixed $W=20, R=8$, Varying $D = 20 \to 40 \to 80 \to 160$

| Algorithm | $D=20$ (`OutR/InSw`, `Scan/m`, `BlkAvg`) | $D=40$ | $D=80$ | $D=160$ | Cut/Fl | Verdict vs. $D$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`A1_M3B_DFS`** | `7/7`, `10.0`, `5.17` | `14/14`, `18.9`, `3.77` | **`STALL!` (`17/17`, `23.8`, `2.53`)** | `50/50`, `68.7`, `1.14` | `1.35–1.58` | **Deadlocks at $D=80$; linear blowup in $D$** |
| **`A2_M4_BiDir(J=1)`** | `66/65`, `312.1`, `2.40` | `67/66`, `322.1`, `2.32` | `67/66`, `334.2`, `2.44` | `70/69`, `363.9`, `2.33` | `1.46–1.52` | Flat in $D$, stuck at $\Omega(R)$ floor |
| **`A3_ResWave(J=log m)`** | `12/110`, `234.9`, `6.82` | `13/120`, `261.9`, `6.92` | `13/120`, `275.8`, `6.92` | `13/120`, `291.6`, `7.00` | `1.42–1.55` | Flat in $D$, stuck at $\Omega(R)$ floor |
| **`A5_Hybrid_W+DFS`** | `9/16`, `37.3`, `5.12` | `16/30`, `77.7`, `5.07` | `37/72`, `186.5`, `4.31` | `62/122`, `332.4`, `3.02` | `1.31–1.44` | **EXACT LINEAR BLOWUP IN $D$!** |

*(Control A on `Serial-Diamond(W=20, D=80)` also reproduced the `A1_M3B_STALL!` deadlock with `Cut/Fl = 9.38`; Control B on `B3_sym_nemesis` matched Table 1 identically. Simultaneous scaling `(W,D,R) = (20,40,4) → (40,80,8) → (60,120,12)` confirmed `A5_Hybrid_W+DFS` climbing `Scan/m = 76.7 → 144.9 → 153.1`.)*

---

## 3. Pivot Plan for Sprint 4: Track 2B (Direct Flow-Cut & Directed Cut-Matching on DAGs)

With all local/single-pass/multi-pass wavefront and pointer-DFS variants cleanly eliminated on the compound DAG, Sprint 4 will directly evaluate **Track 2B**:
1. **Can we construct an $O(\mathrm{polylog}(n))$-approx (or $n^{o(1)}$-approx for Goal 2) DAG MFMC directly via a Directed Cut-Matching Game / Directed Expander Decomposition without MTPO path search?**
   - Key technical audit: In Round 2 we proved the **Directed LC-Expander Dilution Barrier** (`directed_lc_expander_dilution_barrier`, `F * φ ≤ F^2 / (4Cm)` = $O(1)$ at $F = \sqrt{m}$) for *global unweighted* $(h,\phi)$-expander decomposition.
   - **Track 2B Core Question:** What if we instead run **Demand-Weighted / Vertex-Capacitated Directed Cut-Matching** (Louis 2010 / Khandekar–Rao–Vazirani / Peng 2016 / Saranurak–Wang directed cut-matching) on the DAG — does the matching player in a directed cut-matching game *itself* reduce back to our exact **Approximate Long-Path Packing** problem (creating a circular dependency!), OR can a **single-scale / hierarchical cut-player** break the circle?
2. **Track 2D Fallback Audit (if Track 2B proves circular):** Benchmark coarse-accuracy ($1/\mathrm{polylog}$) directed $\ell_p$ / softmax Mirror-Prox & PDHG on `G_zigzag`, `Serial-Diamond`, and `Compound` to measure exact iteration scaling vs. $\sqrt{n}$.
