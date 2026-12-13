# Track A Module 7: Route-A Dynamic Repair Barriers & Route-B Airtight Closure Plan

**Verification Suite:** [verify_trackA_routeA_attacks.cpp](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/experiments/verify_trackA_routeA_attacks.cpp) (`g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic`, 100% pass).  
**Companion Report:** [06_replacement_paths_and_epoch_recourse.md](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/06_replacement_paths_and_epoch_recourse.md) (Codex audit of single-level replacement paths, repair work, and recourse).

---

## 1. Summary Verdict on Route A (Can We Bypass Explicit Low-Congestion Embeddings / Dynamic Routing?)

Following [06_replacement_paths_and_epoch_recourse.md](file:///mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_A_clean_ipm/06_replacement_paths_and_epoch_recourse.md), we tested the two cleanest candidates for solving the general online dense core-graph problem ($\tilde{O}(m)$ work, $\tilde{O}(b)$ output recourse including endpoint renames, polylog stretch) **without** maintaining explicit low-congestion witness paths / dynamic APSP (as in KMZ25 ICALP §4):

1. **Candidate A1 (`DynamicTreeRepair`):** Upgrading `06` §2's static-forest `TreeRepair` by reconnecting broken tree components via random/local cross-cut edge sampling on an expander.
2. **Candidate A2 (`Subsampled-H_X` + `Signed-IPPR-EP` + Live-Array Resampling):** Upgrading `05` Fix A by sampling $d_H = \tilde{O}(1)$ live incident edges for pruned/split vertices without maintaining explicit witness paths for unselected edges.

**Verdict: BOTH Route-A candidates are cleanly refuted by constructive adaptive attacks.**

---

## 2. Three Verified Adaptive Counterexamples

### Barrier A7.1 — High-Tree-Degree Shredder Kills `DynamicTreeRepair` ($\Omega(\sqrt{n})$ Diameter Blowup)
When `DynamicTreeRepair` repairs a cut tree edge by sampling a random surviving cross-cut edge (so work is $\tilde{O}(1)$ per cut and recourse is $O(1)$ per cut), an adaptive adversary that repeatedly deletes tree edges incident to maximum tree-degree vertices ($\deg_T(u) \ge 3$, destroying branching) drives the tree diameter to $\Omega(\sqrt{n})$ within $\le b$ deletions — even on a 6-regular expander and on $K_{a,r}$:

| Graph Family | Scale | Initial BFS Diam | Adaptive Cuts ($\le b$) | Final Diam | Ratio to $\sqrt{n}$ | Blowup |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **6-Regular Expander** | `n = 500 -> 4000` | `10 -> 13` | `499 -> 3999` | **`155 -> 645`** | **`5.66–10.20 * sqrt(n)`** | **`49.6x`** |
| **Dense Expander $K_{a,r}$** | `beta = 8 -> 64` (`n = 80 -> 640`) | `3 -> 3` | `128 -> 1024` | **`26 -> 70`** | **`2.46–2.91 * sqrt(n)`** | **`23.3x`** |

Rebuilding the smaller side by BFS to restore $O(\log n)$ diameter on balanced cuts would instead cost $\Omega(m)$ work and $\Omega(b)$ recourse per cut, while restricting reattachments to a tiny shallow core either has no crossing edges in bounded-degree expanders or re-exposes Barrier A-1 (Root Isolation).

### Barrier A7.2 — Equal-Half $H_X$-Free Split Attack Kills `05`'s `Subsampled-H_X` + Resampling (Stretch $= \infty$)
This directly refutes the completeness of `05` Fix A (`Subsampled-H_X` + `Vertex-Split Signed-IPPR-EP` on $H_X$) under adaptive vertex splits — even for a **pure unweighted length-spanner** (zero gradient requirement):

- Start with $X = K_{a,r}$ ($a = 2\beta, r = 4\beta, n_0 = 6\beta \le b = 8\beta, m = 8\beta^2$, conductance $\ge 1/2$) and initial `Subsampled-H_X` $H_0$ ($|E(H_0)| \approx d_H \cdot n_0 \ll m/4$).
- Color all of $E(H_0)$ plus a balanced subset of non-$H_0$ edges **RED**, color $\approx 40\%$ of non-$H_0$ edges **BLUE** (so BLUE is strictly $\le \deg_X(u)/2$ at every vertex), and designate **one** BLUE edge $e^\star = (u^\star, v^\star) \notin E(H_0)$ whose $v^\star$-half stays RED.
- Execute $n_0 \le b$ valid smaller-half splits (first all $L$, then all $R$): move BLUE half-edges to the fresh vertex, keeping RED half-edges (including 100% of $E(H_0)$ and $e^\star$'s $v^\star$-half) on the original vertex.
- **Exact Result:**
  - `d2^H_total = 0` across all $n_0$ splits: **0 deletions and 0 moved $H_X$-edges** — `Signed-IPPR-EP` on $H_X$ sees **zero** non-trivial updates!
  - `secret_in_last_slots = 0`: on the final disconnecting split of $v^\star$, $e^\star$ is **not even in the moved half-edge list `slots`**!
  - $X'$ is now two $\Theta(m)$-edge subgraphs bridged by the **unique** surviving edge $e^\star$. Resampling $d_H = 8$ live edges per new vertex misses $e^\star$ (leaving $H$ **disconnected**, stretch $= \infty$) with rate rising to **`98%`** at $\beta = 128$:

| $\beta$ | $m$ | $|E(H_0)|$ | Moved $H_X$ Half-Edges (`d2^H_total`) | $e^\star$ in Final `slots` | Disconnected / $\infty$-Stretch Rate (`200` trials) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `16` | `2048` | `703` | `0` | `0` | `68.0%` |
| `32` | `8192` | `1470` | `0` | `0` | `87.5%` |
| `64` | `32768` | `3003` | `0` | `0` | `90.5%` |
| `128` | `131072` | `6076` | `0` | `0` | **`98.0%`** |

**Root Cause:** When $e^\star$ was in `slots` during the earlier split of $u^\star$, $e^\star$ was still well-connected via unselected edges; when a later split broke those unselected connections, $e^\star$ did not appear in `slots`, and without an **explicit witness path** $\Pi(e^\star)$ indexing which vertices/edges $e^\star$ depended on, no $H_X$-only monitor can detect that $e^\star$ became the sole surviving bridge!

### Barrier A7.3 — Clique $K_q$ Orientation Lower Bound for Explicit Tree-Reconnect Gradient Heaps
Even if a dynamic spanning tree stayed shallow, reconnecting a disconnected vertex $v$ changes its tree potential $\pi(v)$ and shifts reduced gradients $z_e = g_e - \pi(v) + \pi(u)$ on incident edges. On a clique $K_q$ ($q = \sqrt{2m}$), under **any** orientation assigning each edge to one endpoint's heap, some vertex has out-degree $\ge (q-1)/2$. Repeatedly disconnecting/reconnecting that vertex across $b = m/\beta$ updates forces $\ge b \cdot (q-1)/2 = \Omega(m^{3/2}/\beta)$ heap updates (`8x -> 16x -> 32x` of $m$ for `q = 64 -> 128 -> 256` at $\beta = 4$).

---

## 3. Clean Separation of Roles & Concrete Route-B Plan

These three barriers cleanly establish **why** an unconditional adaptive $m^{1+o(1)}$ theorem requires explicit low-congestion witness/routing maintenance (or expander star-routing) for dense core graphs — and clarify the exact, honest scope of Track A's genuine contributions:

### Honest Scope Summary (See `11` for Final Ledger)
1. **Oblivious Adversary (`01`–`02`):** `VT-BRT` gives an oblivious-adversary min-ratio cycle oracle (does not imply adaptive max-flow, overlaps with `FGH21` for oblivious LDD).
2. **Adaptive Expander Pruning (`03`–`05`, completed in `08`, `10`, `11`):** **`Vertex-Split Signed-IPPR-EP`** — a 20-line deterministic zero-flow-network replacement for Saranurak–Wang's push-relabel pruning (trading weaker $\phi$ exponents $\Omega(\phi^4/\log n)$ and $\phi^{-9}$ for simplicity).
3. **Single-Level Core-Graph Sparsification Slices & Exact Obstructions (`06`–`07`):**
   - Online directed-bundle extrema (`BundleIndex`), online shallow-tree component quotient (`TreeRepair`), known-refinement epoch certificate,
   - Barriers A7.1–A7.3 proving why neither single-tree reconnection (`DynamicTreeRepair`) nor $H_X$-only subsampled monitoring (`05` Fix A, where `d2^H = 0`) suffices on general adaptive core graphs.

### Concrete Route-B Direction (Scoped as SW19 Subroutine Replacement Inside `CKLPGS22`)
1. Complete the standalone proofs of `Vertex-Split Signed-IPPR-EP` (completed in `08`, `10`, and `11` — including leak-free vertex splits, non-regular symmetric entropy maximum principle, Periodic Static Reset Rule, and large-to-small truncated dyadic sweep).
2. To build an end-to-end adaptive min-cost flow solver using `Signed-IPPR-EP`, plug it strictly into the SW19 expander-pruning slot of `CKLPGS22` (note: `KMZ25` does not use expanders and relies on dynamic APSP on `KMPG24`-style core graphs, so `KMZ25` does not eliminate `KMPG24`), after completing the remaining `CKLPGS22` §5 interface checks listed in `11`.

---

## 4. Verification Command
```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic experiments/verify_trackA_routeA_attacks.cpp -o /tmp/trackA_routeA_attacks
/tmp/trackA_routeA_attacks
```
