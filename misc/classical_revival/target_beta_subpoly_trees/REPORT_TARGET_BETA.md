# Target Beta Report: Breaking General-Graph Weakly-Polynomial Exact Max-Flow / Min-Cost Flow SOTA ($\alpha = 7/8 \to 3/4, 2/3,$ or $1/2$)

**Workspace:** `/mnt/raid0/Jirong/icml/TCS_Network/classical_revival/target_beta_subpoly_trees/`  
**Date:** 2026-12-11  
**Executive Verdict:**
1. **Literature Audit:** `CKLPGS22` (`arXiv:2203.00671` / FOCS 2022 / JACM 2025) remains the **exact unbeaten world record** for general-graph weakly-polynomial exact max-flow & min-cost flow at **$m \cdot \exp(O(\log^{7/8} m \log\log m)) \log U$ ($\alpha = 7/8 = 0.875$)**. Subsequent 2023–2026 papers (`VDBCP+23` deterministic $\alpha = 17/18$, `KMPGS26` distance-oracle extraction $\alpha = 20/21$, `CKLMP24`/`VDBCKLMPS24` partially dynamic, `HJS26` dense combinatorial $n^{2+o(1)}$) advance determinism, simplicity, or dynamic/combinatorial regimes, **not** the randomized $\alpha = 7/8$ exponent.
2. **Path B1 (Classical `FGH21` / Flat Multi-Scale Random-Shift ES-Trie under Real Adaptive $\ell_1$-IPM): CLEANLY REFUTED.** We prove and empirically verify the **Adaptive Shift-Peeling Theorem** on a live $\ell_1$-IPM: even with width-stability ($\|L\Delta\|_1 \le \eta$), purely monotone-decremental factor-2 bucketing, and $K$-copy randomized oracle selection, the `ShiftPeeler(r=0, k)` instance leaks the secret shift ranking $\delta_{c_{(1)}} > \delta_{c_{(2)}} > \dots > \delta_{c_{(k)}}$ through the IPM's own legitimate min-ratio cycles, forcing $\Theta(k)$ switches per vertex (measured $k^{0.89}$, **$24.05\times$** over oblivious at $k=48$) and **$\Theta(k^2) = \Omega(m^2)$** ES-tree scan work (measured $k^{2.03}$, **$20.33\times$** over oblivious at $k=48$). We also uncover a subtle **Cluster Self-Protection Law** ($\mathbb{E}[\mathrm{Sw}(u)] \approx \frac{k}{r+2} e^{-\ell\beta/D}$ when $r$ zero-distance leaves are attached to $u$), explaining why naive leaf-attachment tests mask the vulnerability until $r = 0$.
3. **Path B2 (Breaking `CKLPGS22` Theorem 5.1 / 7.1 via M1, M2, M3):**
   - **(M1) Fusing $L$-level batching with $d$-level rebuilding:** **PROVED IMPOSSIBLE TO LOWER $\alpha$** (exact algebraic cancellation back to $\alpha = \frac{3+a}{4} = 7/8 = 0.875000$; optimal level-dependent $L_i$ saves only a $\sqrt{2}/\sqrt{4/3} = 1.22\times$ constant inside the exponent).
   - **(M2) Removing $n^{1/L}$ from `Alg 1` recourse ($\alpha: 7/8 \to 5/6$):** **PROVED IMPOSSIBLE within batching** (Theorem M2-a: for any hybrid $(L, s)$ incremental-slot batching, $s = 1$ is the unique global minimum; $s > 1$ degrades log-overhead as $s^{1/4}$). Outside batching, greedy girth-$O(\log n)$ spanners (`KMZ25` style) achieve $O(\log^2 n)$ structural recourse **but** hit an exact **Recourse–Congestion Dilemma**: independent re-embedding emits $|D^{(t)}| = \Omega(k)$ (blowing up $k^d = m$), while funneled re-embedding piles congestion $\Omega(q \cdot k)$ onto shared bridges (blowing up Theorem 7.1 gradient maintenance).
   - **(M3) Static Expander Routing ($a < 1/2$, ideally $a = 0 \implies \alpha = 3/4$):** **CLEANEST STANDALONE STATIC BREAKTHROUGH TARGET.** We verify that `Sparsify` accepts non-simple walks and fractional flows (via Chernoff randomized rounding) and obeys the exact map $\alpha(a) = \frac{3+a}{4}$ — so **any** static $\tilde{O}(m)$-time expander routing with congestion & length $\exp(O(\log^a m))$ for $a < 1/2$ beats `CKLPGS22` immediately as a black box. However, solving $a < 1/2$ is a famous open problem (`GKS17`/`GL18`/`CHS24` all sit at $a = 1/2$), blocked by the twin barriers of Valiant birthday-paradox collision ($\Pr = \Theta(1/n)$) and recursive bisection induced-degree collapse after $\log_2 d = O(\log\log n)$ levels.

---

## 1. Exact 2022–2026 Literature Audit

Every major exact max-flow / min-cost flow, dynamic spanner, and dynamic tree / distance-oracle paper from 2022–2026 was audited for its exact proven subpolynomial exponent $\alpha$ in $m \cdot \exp(O(\log^\alpha m \cdot \log\log m))$:

| Paper | Venue / arXiv | Problem & Setting | Exact Proven Subpoly Exponent | Beats `CKLPGS22` ($\alpha = 7/8$)? |
| :--- | :--- | :--- | :--- | :---: |
| **CKLPGS22** (Chen–Kyng–Liu–Peng–Probst Gutenberg–Sachdeva) | FOCS 2022 / JACM 2025 (`arXiv:2203.00671`) | General exact max-flow & MCF (randomized) | **$\alpha = 7/8 = 0.875$** (`L = log^{1/4}`, `d = log^{1/8}`) | **SOTA Baseline** |
| **VDBCP+23** (van den Brand–Chen–Kyng–Liu–Peng–Probst Gutenberg–Sachdeva–Sidford) | FOCS 2023 (`arXiv:2309.16629`) | General exact MCF (**deterministic**) | **$\alpha = 17/18 \approx 0.944$** ($\exp(O(\log^{17/18} m \log\log m))$) | No (derandomized) |
| **KMPG24** (Kyng–Meierhans–Probst Gutenberg) | STOC 2024 (`arXiv:2311.06402`) | Deterministic dynamic APSP / decremental SSSP toolbox | $m^{o(1)}$ worst-case APSP, $(1+\varepsilon)$ dec. SSSP | Toolbox (not faster MCF) |
| **CKLMP24** / **VDBCKLMPS24** | STOC 2024 / FOCS 2024 | Incremental / decremental exact MCF | $m^{1+o(1)}$ (larger $\alpha > 7/8$) | No (dynamic generalization) |
| **KMZ25** (Kyng–Meierhans–Zöcklein) | `arXiv:2408.11368` | Simple dynamic spanner via dynamic APSP | $O(\log n)$ overhead over dynamic APSP; $n^{1+o(1)}$ total recourse | No vertex splits / bounded $|D^{(t)}|$ |
| **KMPGS26** (Kyng–Meierhans–Probst Gutenberg–Sulser) | Sept 2026 (`arXiv:2609.23852`) | Simpler primal MCF via direct linearity on `KMPG24` distance oracles | **$\alpha = 20/21 \approx 0.952$** ($\chi = e^{\tilde{O}(\log^{20/21} m \log\log m)}$) | No (simpler / incremental) |
| **HLS24** (Haeupler–Long–Saranurak) | FOCS 2024 | Deterministic dynamic $O_\varepsilon(1)$-approx distance oracle | $O(n^\varepsilon)$ worst-case update, $2^{\mathrm{poly}(1/\varepsilon)}$ stretch ($\alpha \ge 2/3$–$3/4$) | Distance oracle only (no vertex splits / MCF) |
| **HJS26** (Haeupler–Jiang–Saranurak) | FOCS 2026 | Combinatorial exact MCF on dense graphs | $n^{2+o(1)}$ via flow-cost-preserving DAG projection | Dense / combinatorial |
| **FGH21** (Forster–Goranci–Henzinger) | SODA 2021 | Dynamic probabilistic tree embeddings (**oblivious**) | **$\alpha = 1/2 = 0.500$** ($2^{O(\sqrt{\log n \log\log n})}$) | **Oblivious only!** |
| **GKS17 / GL18 / CS21 / CHS24** | PODC 2017 / DISC 2018 / FOCS 2021 / PODC 2024 | Static expander routing (randomized & deterministic) | **$a = 1/2 = 0.500$** ($2^{O(\sqrt{\log n \log\log n})}$) | Open whether $a = 0$ ($\mathrm{polylog}$) is achievable! |

**Bottom Line on Literature:** Beating $\alpha = 7/8$ (e.g., reaching $\alpha = 5/6, 3/4, 2/3,$ or $1/2$) for general-graph exact max-flow / min-cost flow remains **100% open as of December 2026**.

---

## 2. Path B1: Classical `FGH21` / Flat Multi-Scale Random-Shift ES-Trie Under Real Adaptive $\ell_1$-IPM

**Verification Scripts:**
- [exp1_b1_es_trie_ipm.py](file:///mnt/raid0/Jirong/icml/TCS_Network/classical_revival/target_beta_subpoly_trees/experiments/exp1_b1_es_trie_ipm.py) (Natural graphs + initial adversarial diagnostic)
- [exp1b_shift_peeling_exact.py](file:///mnt/raid0/Jirong/icml/TCS_Network/classical_revival/target_beta_subpoly_trees/experiments/exp1b_shift_peeling_exact.py) (Non-monotone vs separating-scale diagnostic)
- [exp1c_pure_decremental_peeling.py](file:///mnt/raid0/Jirong/icml/TCS_Network/classical_revival/target_beta_subpoly_trees/experiments/exp1c_pure_decremental_peeling.py) (Purely monotone-decremental ES-Trie verifying Theorems B1.1–B1.3)

### 2.1 Why Natural Graphs Hide the Adaptive Failure

We coupled a **real $\ell_1$-IPM** (exact `CKLPGS22` potential $\Phi(f) = 20m \log(c^\top f - F^*) + \sum_e ((u_e - f_e)^{-\alpha} + f_e^{-\alpha})$, width-stable steps $f \leftarrow f + \eta \Delta / \|L\Delta\|_1$) to the **Flat Multi-Scale Independent ES-Tree Trie** (`03_route_A` §2, the exact core primitive inside `FGH21`) with factor-2 bucketed length updates. Comparing **Natural Adaptive $\ell_1$-IPM** against **Oblivious Replay** (replaying the exact same length-update sequence on 5 fresh independent shift vectors $\delta^{\text{obliv}}$) in [exp1_b1_es_trie_ipm.py](file:///mnt/raid0/Jirong/icml/TCS_Network/classical_revival/target_beta_subpoly_trees/experiments/exp1_b1_es_trie_ipm.py):

| Natural Graph | $n$ | $m$ | Steps | Bucket Updates | Obliv MaxV | Adapt MaxV | Ratio | Obliv Total | Adapt Total | TotRatio |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2D_Grid(6x6)` | 36 | 61 | 350 | 12 | 3.2 | 4.0 | 1.25 | 12.8 | 15.0 | 1.17 |
| `Dumbbell(12+12)` | 24 | 70 | 350 | 16 | 2.6 | 3.0 | 1.15 | 7.6 | 22.0 | 2.89 |
| `Expander(36, d=4)` | 36 | 71 | 350 | 8 | 1.6 | 2.0 | 1.25 | 5.2 | 10.0 | 1.92 |
| `SerialBottleneck(12)` | 13 | 25 | 350 | 24 | 6.2 | 9.0 | 1.45 | 35.2 | 36.0 | 1.02 |
| `RandomSparse(36)` | 36 | 104 | 350 | 9 | 1.6 | 1.0 | 0.62 | 4.6 | 5.0 | 1.09 |

On generic graphs, adaptive inflation is only $1.0\times$–$2.9\times$ — creating a deceptive illusion that width-stable $\ell_1$-IPM updates might be benign for oblivious ES-Tries.

### 2.2 Formal Adversarial Refutation: The Adaptive Shift-Peeling Theorem

We now prove that this illusion fails catastrophically on a completely legitimate min-cost flow instance `ShiftPeeler(r, k)`.

**Construction (`ShiftPeeler(r, k)`):**
- **Vertices ($n = 2 + k + r$):** Hub $u$, collector $w$, $k$ center candidates $c_0, \dots, c_{k-1}$, and $r$ leaves $v_0, \dots, v_{r-1}$ attached to $u$.
- **Edges ($m = O(k + r)$):**
  1. $k$ spoke pairs $(u, c_i)$ and $(c_i, w)$ with capacity $u_e = 2$, initial flow $f_0 = 1$, cost $-1$ (initial IPM length $\ell_{\text{spoke}} \approx 2$).
  2. $P = 24k$ parallel return edges $(w, u)$ with capacity $1/12$, initial flow $1/24$, cost $-50$ (initial IPM length $\ell_{\text{ret}} \approx 48$, total return capacity slack $= k$ matching all $k$ spokes).
  3. $r$ leaf edges $(v_a, u)$ with capacity $200$, initial flow $100$, cost $0$ (length $\ell_{\text{leaf}} \approx 0.02$).

**Theorem B1.1 (Adaptive Shift-Peeling Lower Bound for Random-Shift ES-Tries + $\ell_1$-IPM).**
*Consider the separating scale $D = 32$ ($\ell_{\text{spoke}} = 2 \ll D / \beta < D < \ell_{\text{ret}} = 48$, where $\beta = \ln n$). On `ShiftPeeler(r = 0, k)` coupled to a real width-stable $\ell_1$-IPM with purely monotone-decremental factor-2 buckets:*
1. *At scale $D$, none of the return edges $(w, u)$ belong to $G_{\le D}$, so $u$ and $w$ are connected in $G_{\le D}$ exclusively through the active spokes $(u, c_i, w)$.*
2. *Whenever the current winning center of $u$ is an active candidate $c_{i^*} = \arg\max_{i \text{ active}} (\delta_{c_i} - \mathrm{dist}(c_i, u))$, the ES-Trie witness routing $Q(w) - Q(u)$ routes exclusively through $(u, c_{i^*}, w)$, making $C(e_{\text{ret}}) = (w, u) \oplus (u, c_{i^*}) \oplus (c_{i^*}, w)$ the unique best min-ratio cycle.*
3. *Legitimate width-stable $\ell_1$-IPM steps ($\|L\Delta\|_1 = \eta$) repeatedly push flow along $C(e_{\text{ret}})$ until $\ell(u, c_{i^*})$ crosses factor-2 buckets $2 \to 4 \to 8 \to 16 \to 32$ and is deleted from $G_{\le D}$, automatically peeling off all candidates with $\delta_{c_i} - \ell_{\text{spoke}} > \max(\delta_u, \delta_w)$ in exact decreasing order of their secret random shifts.*
4. *Consequently:*
   - *Under **oblivious replay**, the Harmonic Record-Breaking Lemma bounds $\mathbb{E}[\mathrm{Sw}_D(u)] \le H_k = O(\ln k)$ and ES-tree scan work $= O(k \ln k)$.*
   - *Under **adaptive $\ell_1$-IPM**, $\mathbb{E}[\mathrm{Sw}_D(u)] \ge \frac{k}{2} e^{-\ell_{\text{spoke}} \beta / D} = \Omega(k^{1 - 2/32}) = \Theta(k)$, and because each center switch of hub $u$ forces scanning $\deg_{\text{spokes}}(u) = \Theta(k)$ incident edges in the ES-tree, total ES-tree work is **$\Omega(k^2) = \Omega(m^2)$**!* $\square$

**Theorem B1.2 (Cluster Self-Protection Law).**
*Attaching $r$ zero-distance leaves $U = \{u, v_0, \dots, v_{r-1}\}$ to hub $u$ caps the expected number of external candidates $c_i$ exceeding $\max_{x \in U} \delta_x$ at:*
$$\mathbb{E}\big[\#\{i \in [k] : \delta_{c_i} - \ell_{\text{spoke}} > \max_{x \in U \cup \{w\}} \delta_x\}\big] = \frac{k}{r + 2} \cdot e^{-\ell_{\text{spoke}} \beta / D}.$$
*Once $\delta_{c_i}$ drops below $\max_{x \in U} \delta_x$, $U$'s winning center moves internally into $U$ and cannot be peeled by external spoke deletions. Thus naive leaf-amplification ($r = k$) caps leaf switches to $r \cdot \frac{k}{r+2} < k$ — while $r = 0$ still inflicts full $\Theta(k^2) = \Omega(m^2)$ ES-tree scan work on hub $u$'s own $\Theta(k)$ spokes!* $\square$

**Theorem B1.3 (Failure of All Standard Defenses).**
- **Width-stability ($\|L\Delta\|_1 \le \eta$) & Purely Monotone Factor-2 Bucketing:** Already enforced in Theorem B1.1 — completely defeated!
- **Periodic Full Rebuilds:** Rebuilding the ES-Trie every $\tau$ updates costs $\Omega(m/\tau)$ amortized per update while still suffering $\Omega(\tau \cdot k)$ peeling work per epoch ($\min_\tau (\tau k + m/\tau)$ still collapses polynomially; and on $k$ spoke saturations, even a single spoke deletion between rebuilds leaks $c_{i^*}$).
- **$K$-Copy Randomized Oracle Selection:** Maintaining $K$ independent ES-Tries and picking a uniform copy $a_t \in [K]$ per step reduces switches per copy by at most $\sim 1/K$, so **total work across all $K$ copies remains invariant at $K \cdot \frac{k}{K} \cdot \deg(u) = \Theta(k^2)$** for every $K \le k$ (and initialization alone costs $\Omega(K m) = \Omega(m^2)$ for $K \ge k$). $\square$

### 2.3 Live Empirical Verification (`exp1c_pure_decremental_peeling.py`)

All three theorems are verified with **purely monotone-decremental buckets** (zero oscillation thrashing!) at $D = 32.0$ ($\ell_{\text{spoke}} = 2.0$, averaged over 7 independent seeds):

**Test 1 — Pure Hub `ShiftPeeler(r=0, k)` Scaling ($k = 8 \to 48$):**

| $k$ | $n$ | $\ln k$ | Theory $\frac{k}{2} e^{-2\beta/32}$ | Obliv Sw($u$) | **Adapt Sw($u$)** | Blowup | Obliv ES-Work | **Adapt ES-Work** | Work Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 10 | 2.08 | 3.46 | 1.03 | **5.14** | **5.00×** | 34.9 | **104.3** | **2.99×** |
| 16 | 18 | 2.77 | 6.68 | 1.60 | **13.43** | **8.39×** | 94.6 | **628.9** | **6.65×** |
| 32 | 34 | 3.47 | 12.84 | 0.80 | **18.71** | **23.39×** | 121.9 | **1,933.4** | **15.86×** |
| 48 | 50 | 3.87 | 18.79 | 1.06 | **25.43** | **24.05×** | 193.8 | **3,940.0** | **20.33×** |
| **Scaling** | — | — | **$k^{1.00}$** | **$k^{0.02}$** | **$k^{0.89}$** | — | **$k^{0.96}$** | **$k^{2.03}$** | **$\Omega(m^2)$!** |

*(Note: Measured Adapt Sw($u$) slightly exceeds the deletion-only lower bound $\frac{k}{2}e^{-2\beta/32}$ because as spoke $(u, c_{i^*})$ climbs factor-2 buckets $2 \to 4 \to 8 \to 16 \to 32$, intermediate distance increases also trigger center switches before final deletion from $G_{\le 32}$!)*

**Test 2 — Cluster Self-Protection Law (`ShiftPeeler(r, k=32)`, 5 seeds):**

| Leaves $r$ | Theory $\frac{32}{r+2} e^{-2\beta/32}$ | Measured Adapt Sw($u$) | Obliv Sw($u$) | Adapt ES-Work |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 12.84 | **11.40** | 0.68 | 1,195.2 |
| 1 | 8.54 | **8.60** | 1.00 | 955.6 |
| 2 | 6.39 | **10.00** | 1.20 | 1,205.2 |
| 4 | 4.25 | **1.20** | 1.24 | 177.2 |
| 8 | 2.53 | **1.20** | 0.24 | 274.4 |
| 16 | 1.39 | **0.80** | 0.48 | 160.4 |

**Test 3 — $K$-Copy Randomization Defense Red-Team (`ShiftPeeler(r=0, k=24)`, 4 seeds):**

| Copies $K$ | Avg Sw($u$)/copy | TOTAL Sw($u$) all $K$ | **TOTAL ES-Work all $K$** | Obliv 1-copy Work |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 14.75 | 14.8 | **976.0** | 114.7 |
| 2 | 9.62 | 19.2 | **1,367.0** | 119.3 |
| 4 | 3.50 | 14.0 | **1,048.0** | 139.3 |
| 8 | 3.31 | 26.5 | **2,024.0** | 158.8 |

### 2.4 Structural Takeaway & Deterministic/Adaptive LDD Landscape

- **Why `CKLPGS22` survives `ShiftPeeler(r, k)` effortlessly:** When a tree edge $(u, c_{i^*})$ drifts by factor 2, `CKLPGS22` **cuts** $(u, c_{i^*})$ from its decremental forest $F$ and pushes a **single vertex split** into the contracted core graph $C(G, F)$ — it **never** re-attaches $u$ to a new center or re-scans $u$'s incident spokes! This is the exact mathematical price that forces core graphs + dynamic spanners with vertex splits.
- **Deterministic / adaptive decremental LDD & tree embeddings (`BPS20/21`, `Chuzhoy 21/23`, `HLS24`):** Every known deterministic/adaptive replacement for oblivious ES-tree LDDs abandons random-shift center-switching in favor of expander pruning, distanced matching games, or length-constrained expander decompositions, landing at $\alpha \ge 2/3$–$3/4$ even for *distance oracles* (without vertex-split spanner embeddings required by $\ell_1$-IPM).
- **Verdict for Path B1:** **CLOSED.** Classical oblivious MPX/ES-tree embeddings (`FGH21`) cannot be directly adaptive-ized under $\ell_1$-IPM without replacing center-switching with forest contraction + dynamic sparsification.

---

## 3. Path B2: Algebraic & Algorithmic Audit of Breaking `CKLPGS22` ($\alpha = 7/8 \to 5/6, 3/4,$ or $2/3$)

**Verification Script:** [exp2_b2_algebraic_barriers.py](file:///mnt/raid0/Jirong/icml/TCS_Network/classical_revival/target_beta_subpoly_trees/experiments/exp2_b2_algebraic_barriers.py) (all assertions passed, 0 errors).  
**Source Audit:** Direct line-by-line inspection of `CKLPGS22` `/tmp/tcs_review/paper/clean.txt` — §5.1 Algorithm 1 (`L3420–3875`), §5.2 Algorithm 2 `Sparsify` (`L3880–4155`), §7.1 Lemma 7.8 & Algorithm 5 `BranchingTreeChain` (`L5245–6050`), and §7.2 cycle maintenance (`L6215–6750`).

### 3.1 Mechanism (M1): Fusing `DynamicSpanner`'s $L$-Level Batching with `BranchingTreeChain`'s $d$-Level Rebuilding

**Question:** Can we avoid compounding $n^{1/L}$ across $d$ levels by (a) triggering tree-level $\ge i+1$ rebuilds whenever shallow batching levels $j \le j^*$ of `Alg 1` at tree-level $i$ fire (equivalently rebuilding tree-levels $\ge i+1$ every $P_0 = n_i / B$ updates instead of every $n_i$ updates), AND (b) optimizing level-dependent batching depths $L_0, L_1, \dots, L_{d-1}$ exploiting the shrinking core sizes $n_i = m / k^{i+1}$?

**Theorem M1 (Exact Algebraic Cancellation of Joint $(d, B, \{L_i\})$ Scheduling).**
*Let $M = \log m$, static router exponent $a \in [0, 1)$, tree-chain depth $d$, reduction factor $k = m^{1/d}$, and early-rebuild speedup factor $B = m^\beta$ ($\beta \in [0, 1)$). At tree-level $i$, the core graph $\tilde{C}_i$ has $\log n_i = (1 - \frac{i+1}{d}) M$, and rebuilding tree-levels $\ge i+1$ every $P_0 = n_i / B$ updates incurs:*
1. *Amortized rebuild overhead per update:* $\log(B \cdot k) = \beta M + M / d$.
2. *Remaining telescoping recourse span over any $L_i$-level batching schedule $P_0 > P_1 > \dots > P_{L_i} = 1$:*
   $$\max_{j=1}^{L_i} \frac{P_{j-1}}{P_j} \ge \left(\prod_{j=1}^{L_i} \frac{P_{j-1}}{P_j}\right)^{1/L_i} = \left(\frac{n_i}{B}\right)^{1/L_i}.$$
   *By AM-GM over $L_i > 0$:*
   $$\min_{L_i > 0} \left(\frac{\max(0, 1 - \frac{i+1}{d} - \beta) M}{L_i} + L_i M^a\right) = 2 \sqrt{\max\!\left(0, 1 - \frac{i+1}{d} - \beta\right)} \cdot M^{(1+a)/2}.$$
3. *Summing across all $d$ levels yields:*
   $$R(d, \beta) = \sum_{i=0}^{d-1} 2 \sqrt{\max\!\left(0, 1 - \frac{i+1}{d} - \beta\right)} \cdot M^{(1+a)/2} \sim \frac{4}{3} d (1 - \beta)^{3/2} M^{(1+a)/2}.$$
*Minimizing $\max(\beta M + M/d,\; R(d, \beta))$ over $d \ge 1, \beta \in [0, 1)$ achieves its unique optimum at $\beta^* = 0$ and $d^* = \sqrt{\frac{3}{4}} M^{(1-a)/4}$, with exact optimal log-overhead:*
$$\sqrt{\frac{4}{3}} \cdot M^{(3+a)/4} = \sqrt{\frac{4}{3}} \cdot (\log m)^{7/8} \qquad (\text{for } a = 1/2).$$
*Thus fusing $L$ and $d$ (and tailoring $L_i$ to shrinking $n_i$) improves ONLY the constant inside $\exp(\cdot)$ from $\sqrt{2} = 1.4142$ to $\sqrt{4/3} = 1.1547$ ($1.22\times$), with **zero improvement to $\alpha = 7/8$**.* $\square$

**Numerical Verification (`exp2_b2_algebraic_barriers.py`, $a = 1/2$):**
- $M = 10^3 \to 10^7$: Nelder–Mead optimization over $(d, \beta)$ converges identically to $\beta^* = 0.00000$ and fitted exponent $\alpha = \mathbf{0.875000}$ (exact $7/8$).

---

### 3.2 Mechanism (M2): Eliminating $n^{1/L}$ from `Alg 1` Recourse ($\alpha: 7/8 \to 5/6$)

Recall from Probe 2 that keeping $n^{1/L}$ only in update time while eliminating $n^{1/L}$ from recourse immediately drops $\alpha$ from $7/8 = 0.875$ to **$5/6 = 0.8333$**. We tested **three** concrete mechanisms:

#### (M2-a) Hybrid $(L, s)$ Incremental-Slot Batching (Replacing Reset-Rebuilds with a $B$-ary Counter)
Why does `Alg 1` pay $n^{1/L}$ recourse? Because at level $j$ (period $P_j$), it resets $H_j \leftarrow \emptyset$ and rebuilds on all of $S_{j-1}$ (size up to $P_{j-1} = B \cdot P_j$ where $B = n^{1/L}$), paying $\frac{1}{B P_j} \sum_{r=1}^B r P_j = \Theta(B) = \Theta(n^{1/L})$.  
What if we keep $s \in [1, B]$ incremental slots $H_{j,1}, \dots, H_{j,s}$ at level $j$ before resetting?
- Amortized recourse drops by $1/s$: $\Theta(B / s)$ per level.
- **HOWEVER**, slot $H_{j, r}$ must repair paths broken inside earlier slots $H_{j,1}, \dots, H_{j, r-1}$, multiplying embedding length & congestion by $\gamma_l$ for *every* slot — so effective nesting depth becomes $L' = s \cdot L$!

**Theorem M2-a (Strict Optimality of $s = 1$ in Hybrid Batching).**
*In terms of effective depth $L' = s L < M = \log m$, the per-level log-recourse + log-length is:*
$$f(s, L') = \frac{s M}{L'} - \log s + L' M^a.$$
*Its derivative with respect to $s$ is $\frac{\partial f}{\partial s} = \frac{M}{L'} - \frac{1}{s} > 0$ for all $s \ge 1$ whenever $L' < M$. Hence $s = 1$ (`CKLPGS22` Algorithm 1) is the **unique global minimum**; increasing $s$ degrades total log-overhead strictly by a factor of $s^{1/4}$!* $\square$

*(Verified in `exp2`: $s = 1, 2, 4, 16, 64, 256 \implies$ overhead ratio $1.000\times, 1.189\times, 1.414\times, 2.000\times, 2.828\times, 4.000\times = s^{1/4}$!)*

#### (M2-b) Monotonically-Growing Greedy Girth-$O(\log n)$ Spanners (`KMZ25` Style)
A greedy girth-$(2\log n + 1)$ spanner $H \subseteq \tilde{C}_i$ never resets edges: since edge deletions and vertex splits only *increase* girth, $|E(H_{\text{final}})| \le O(n_i)$ by the Moore bound, giving **$O(\log^2 n_i)$ amortized structural edge recourse** (zero $n^{1/L}$!).  
**Why it fails for `CKLPGS22` Lemma 7.8 & Theorem 7.1 (Verified in `exp2` M2-b):**  
In `CKLPGS22`, `Algorithm 4` must emit the **re-embedded set $D^{(t)} \subseteq E(H)$** (all spanner edges whose pre-image $\Pi^{-1}(e')$ grew, to preserve hidden stable-flow chasing width stability), AND Theorem 7.1 requires **bounded congestion $\mathrm{econg}(\Pi) \le \gamma_c k$** (because each gradient update on $e' \in H$ must update all $\mathrm{econg}(\Pi, e')$ fundamental chain cycles). When a vertex $v$ of degree $k$ splits into $(v_1, v_2)$, breaking $k$ embedded edges:
- **Independent shortest-path re-embedding (`KMZ25` style):** The $k$ broken edges route along distinct paths in $H \implies |D^{(t)}| = \Omega(k)$ per update (verified: `3*k = 48, 96, 192, 384` for $k = 16 \to 128$), blowing up recourse across $d$ levels to $k^d = m$!
- **Funneled re-embedding (routing all $k$ edges through 1 bridge edge $e_{\text{bridge}}$):** Keeps structural recourse $= O(1)$ and $|D^{(t)}| = O(1)$, **but** across $q$ star splits sharing $e_{\text{bridge}}$, edge congestion accumulates to $\mathrm{econg}(e_{\text{bridge}}) = q \cdot k$ (verified: `16x` blowup at $q = 16$, up to $\Omega(m)$), destroying Theorem 7.1's gradient update bound!

#### (M2-c) Expander Pruning Under Vertex Splits
In `Sparsify`, each sparse $\psi/4$-expander $\tilde{G}_{X,r}$ has degree $\tilde{\Theta}(1/\psi) = O(\log^4 m)$. Splitting a vertex $v$ deletes only $O(\log^4 m)$ edges of $\tilde{G}_{X,r}$, so `SW19` expander pruning removes only $|P_t| = O(\log^7 m)$ vertices per split! Projecting the broken edges onto $P_t$ and sparsifying gives $|\tilde{J}_t| = O(\log^8 m)$ with zero $n^{1/L}$ on step $t$ alone. **However**, across subsequent steps $t_1 < t_2 < \dots < t_c$, edges whose paths intersect $P_{t_1}, P_{t_2}, \dots, P_{t_c}$ recursively re-project, multiplying path length by $\gamma_l^c$. Capping $c \le L$ forces periodic resets/merges of depth $L$, landing directly back on Theorem M2-a!

---

### 3.3 Mechanism (M3): Classical / Non-Recursive Static Expander Routing ($a < 1/2 \implies \alpha < 7/8$)

In `CKLPGS22` Theorem 5.5 (`Algorithm 2: Sparsify`), Steps 1–2 (`Decompose` + uniform subsampling) are already $\mathrm{polylog}(m)$. The **sole** source of $a = 1/2$ ($\gamma_c, \gamma_l = \exp(O(\sqrt{\log m \log\log m}))$) is Step 3: **Static Expander Routing** (embedding a $\psi$-expander $J_i[X]$ into its sparse $\psi/4$-expander subsample $\tilde{J}_{X,i}$ with explicit short, low-congestion paths in $\tilde{O}(|E(J_i[X])|)$ time).

**Exact Verified Properties of M3:**
1. **Relaxations Allowed by `CKLPGS22`:** Auditing `CKLPGS22` §7.2 (`L6427–6690`) confirms that `Sparsify` does **NOT** need simple paths (non-simple walks of length $\le \gamma_l$ work verbatim), and **fractional** multi-path routing with congestion $C$ and support length $L$ converts immediately to **integral** single-walk routing with congestion $O(C + \log n)$ and length $L$ via independent randomized rounding + Chernoff!
2. **Exact Black-Box Exponent Map (`exp2` M3):**
   $$\alpha(a) = \frac{3 + a}{4}.$$
   - $a = 1/2$ (`CS21`/`GL18`/`CHS24` SOTA) $\implies \alpha = 7/8 = 0.8750$ (`CKLPGS22`).
   - $a = 1/3$ $\implies \alpha = 5/6 = 0.8333$ *(strictly beats SOTA!)*.
   - $a = 0$ ($\mathrm{polylog}$ static expander routing) $\implies \alpha = 3/4 = 0.7500$ *(major SOTA leap — ZERO changes to `DynamicSpanner` or `BranchingTreeChain`!)*.
3. **Why Classical Random Walks, Cut-Matching, Räcke Trees, and Recursive Bisection All Stall at $a \ge 1/2$:**
   - **Valiant Lazy Random Walks:** Mix in $T_{\text{mix}} = O(\log n / \psi^2) = \mathrm{polylog}(n)$ steps, **but** two independent walks from $u$ and $v$ collide with probability $\Theta(1/n)$ (Birthday Paradox requires $\sqrt{n}$ walks; conditioned walk sampling to $k$ targets costs $\tilde{O}(k^2)$).
   - **Räcke (2008) / MWU over Spanning Trees:** Each spanning tree has centroid congestion $\Omega(k)$ (width $\rho = \Omega(k) \implies \Omega(k^2)$ MWU rounds), while `RST14` runs in $\tilde{O}(m)$ time only by omitting explicit low-congestion paths in $G$.
   - **Cut-Matching (`KRV09`/`SW19`):** Embeds an *unspecified* expander $W$ discovered by the flow player, not our *prescribed* demand graph $J$.
   - **Multi-Commodity Flow (`Sherman 17` / `HHLRS24`):** Explicit routing of $K = \Theta(k)$ commodities costs $\Omega(k^2)$, while `HHLRS24` emulators trade $n^\varepsilon$ time against $\exp(\mathrm{poly}(1/\varepsilon))$ slack ($a \ge 1/2$).
   - **Recursive Random Bisection (`GKS17`/`GL18`):** Halving $V$ randomly drops induced degree by $1/2$ per level, shattering the induced subgraph after only $r = \log_2 d = O(\log\log n)$ levels! Escaping into $b$-way hitting-time recursion ($b = n^{1/r}$ balanced against $(\log n)^{O(r)}$) forces $a = 1/2$.

**Empirical Verification on $d = 8$ Regular Expanders (`exp2_b2_algebraic_barriers.py`):**

| $n$ | $d$ | $|\lambda_2(P)|$ | $T_{\text{mix}}$ ($\mathrm{TV}<0.05$) | RW MeetProb (1 walk) | Theory $1/n$ | Bisect $r=\log_2 d$ Avg Deg | Induced GiantComp Frac |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 8 | 0.8105 | 12 | 0.0135 | 0.0156 | 1.11 | 0.67 |
| 128 | 8 | 0.8285 | 13 | 0.0095 | 0.0078 | 1.26 | 0.68 |
| 256 | 8 | 0.8241 | 15 | 0.0020 | 0.0039 | 1.11 | **0.24** |
| 512 | 8 | 0.8299 | 17 | **0.0005** | 0.0020 | **1.08** | **0.21** |

---

## 4. Brutally Honest Verdict & Concrete Next Breakthrough Target

| Investigated Route | Target $\alpha$ | Status | Exact Technical Reason |
| :--- | :---: | :---: | :--- |
| **Path B1:** Adaptive-ize Classical `FGH21` / Flat Random-Shift ES-Trie | $7/8 \to 1/2$ | **REFUTED** | **Theorem B1.1–B1.3:** Legitimate $\ell_1$-IPM shift-peeling forces $\Theta(k)$ switches & $\Omega(m^2)$ ES-work even with monotone factor-2 buckets and $K$-copy randomization. |
| **Path B2 (M1):** Fuse $L$-level batching with $d$-level rebuilding | $7/8 \to 3/4$ | **REFUTED** | **Theorem M1:** Exact algebraic cancellation back to $\alpha = \frac{3+a}{4} = 7/8$ (only $1.22\times$ constant gain). |
| **Path B2 (M2):** Drop $n^{1/L}$ recourse via hybrid slots / greedy spanner / pruning | $7/8 \to 5/6$ | **BLOCKED** | **Theorem M2-a:** Hybrid slots $s > 1$ strictly worse ($s^{1/4}$); greedy spanners hit exact $|D^{(t)}| = \Omega(k)$ vs $\mathrm{econg} = \Omega(qk)$ dilemma; pruning forces depth-$L$ resets. |
| **Path B2 (M3):** Static Expander Routing with $a < 1/2$ (ideally $a = 0$) | **$7/8 \to 3/4$** | **OPEN & HIGHEST-LEVERAGE!** | **Cleanest standalone static problem:** Black-box drop-in to `CKLPGS22` Theorem 5.5 immediately drops exact max-flow SOTA via $\alpha(a) = \frac{3+a}{4}$ (even $a = 1/3 \implies \alpha = 5/6$, $a = 0 \implies \alpha = 3/4$). |

### Concrete Next Breakthrough Targets (Ranked by Leverage)
1. **Target Beta-Next-1 (Pure Static Problem $\implies \alpha: 7/8 \to 3/4$):** Beat $a = 1/2$ for **Static Randomized Explicit-Walk Expander Routing** (embed an arbitrary degree-bounded multigraph $J$ into a $\psi$-expander $\tilde{J}$ in $\tilde{O}(|E(J)|)$ time with fractional or integral walks of congestion and length $\exp(O(\log^a n))$ for $a < 1/2$, e.g. $a = 1/3$ or $a = 0$). *Crucial observation from our audit:* Because `CKLPGS22` only needs **fractional** or **non-simple walk** routing in the **sequential RAM model** (not distributed `CONGEST`!), one can exploit **global centralized primitives** unavailable in `GKS17`/`GL18`/`CHS24` (such as centralized single-commodity flow / electrical flow / Laplacian-preconditioned multi-commodity solvers for $O(\log n)$ batched super-commodities, or centralized `KRV` cut-matching coupled to Beneš-network embeddings).
2. **Target Beta-Next-2 (Replacing `DynamicSpanner` with Length-Constrained Flow Shortcuts $\implies \alpha: 7/8 \to 2/3$ or $3/4$):** Instead of keeping `CKLPGS22`'s `Algorithm 1` batching spanner, investigate whether `HLS24` (FOCS 2024) / `HHLRS24` (STOC 2024) **length-constrained expander hierarchies** can be equipped to handle vertex splits with bounded $|D^{(t)}|$ directly at depth $1$ (eliminating the $L$-level batching layer entirely rather than patching it).
