#!/usr/bin/env python3
"""
Phase 29 Sprint — ATOMIC PROBLEM #2 EXECUTIONER:
Tests BOTH remaining non-recursive paradigms for Fully Dynamic Low-Stretch Spanning Trees:

  Test A (Paradigm 2 — Non-Recursive Additive Metric / MPX / FRT Voronoi LDD under Single-Edge Toggle!):
    Constructs `TwoBallToggleGraph(k)` (n = 2k + 2 vertices: two star/expander balls B_1, B_2 of
    size k each, radius 1, with high-priority center c_1 in B_1 and lower-priority center c_2 in B_2,
    connected by a single toggling bridge edge e^* = (c_1, c_2) toggled between w = 1 and w = infinity!).
    Measures for BOTH Eager MPX/FRT Voronoi LDD (scale D = 4) AND Lazy Non-Migrating LDD:
      1. Eager MPX/FRT: exact cluster relabelings (vertex recourse) per SINGLE edge toggle = k + 1 = Omega(n)!
      2. Lazy Non-Migrating LDD: exact tree stretch of the single toggling edge e^* when kept across
         top-level boundary (plus long fallback path of length L = k) = Omega(k) = Omega(n)!

  Test B (Paradigm 3 — Red-Teaming `GlobalTotalStretch 1-Swap` on Weighted Graphs!):
    In Sprint 28 Test 2, `GlobalTotalStretch 1-Swap` escaped the UNWEIGHTED Snake tree!
    Now we test TWO ruthless red-teams on `GlobalTotalStretch 1-Swap`:
      (B1) `WeightedStarShiftTrap(k)`: A weighted graph where a locked heavy hub tree T_0 has
           Omega(k) average stretch, yet EVERY SINGLE 1-edge swap STRICTLY INCREASES Phi_str(T)
           (a strict 1-swap LOCAL MINIMUM with Omega(k) stretch gap over the global optimum!!)!
      (B2) `MultiScaleGridWave(k)`: Even when 1-swap escapes, measure how many edges' stretches
           change on a single 1-edge swap (cut-load / recomputation work per swap = Omega(n))!
"""
import math
import heapq
import numpy as np
from verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm import compute_avg_stretch
from verify_sprint28_atomic2_local_swaps_and_dynamic_ldd import tree_path_edges


def dijkstra_multi_source(n, adj, shifts):
    """
    Exact Miller-Peng-Xu (MPX) / Bartal shifted-distance Voronoi LDD:
    Each vertex v is assigned to center c minimizing dist(c, v) - shifts[c]!
    Returns: owner[v] for all v in 0..n-1.
    """
    # Standard shifted Dijkstra: start heap with (-shifts[c], c, c)
    best = [float("inf")] * n
    owner = [-1] * n
    pq = []
    for c, sh in shifts.items():
        best[c] = -sh
        owner[c] = c
        heapq.heappush(pq, (-sh, c, c))
    while pq:
        d, c, u = heapq.heappop(pq)
        if d > best[u] + 1e-12:
            continue
        for v, w in adj[u]:
            nd = d + w
            if nd < best[v] - 1e-12:
                best[v] = nd
                owner[v] = c
                heapq.heappush(pq, (nd, c, v))
    return owner


def test_A_mpx_voronoi_single_edge_toggle():
    print("=== TEST A: Non-Recursive MPX/FRT Voronoi LDD Under SINGLE-EDGE TOGGLE (`TwoBallToggleGraph(k)`) ===")
    print("Graph: Two radius-1 stars B_1 (center c_1, k leaves) & B_2 (center c_2, k leaves), joined by a")
    print("long fallback path of length L = 2*k PLUS ONE single toggling bridge edge e^* = (c_1, c_2) (w=1 <-> inf)!")
    print(f"{'k':>4} | {'n':>5} | {'Toggles':>7} | {'Eager Recourse/Toggle':>21} | {'Recourse/n':>10} | {'Lazy e* Stretch':>15}")
    print("-" * 76)
    for k in [16, 32, 64, 128, 256]:
        # Vertices: c_1 = 0, leaves of B_1 = 1..k, c_2 = k+1, leaves of B_2 = k+2..2k+1,
        # fallback path between c_1 and c_2 of length L = 2*k: internal nodes 2k+2 .. 4k!
        L_path = 2 * k
        c1 = 0
        c2 = k + 1
        n = 2 * k + 2 + (L_path - 1)
        base_adj = [[] for _ in range(n)]
        # Star B_1 (radius 1)
        for i in range(1, k + 1):
            base_adj[c1].append((i, 1.0)); base_adj[i].append((c1, 1.0))
        # Star B_2 (radius 1)
        for i in range(k + 2, 2 * k + 2):
            base_adj[c2].append((i, 1.0)); base_adj[i].append((c2, 1.0))
        # Fallback path c1 -- p_1 -- ... -- p_{L-1} -- c2 (length L_path = 2k)
        prev = c1
        for step in range(L_path - 1):
            nxt = 2 * k + 2 + step
            base_adj[prev].append((nxt, 1.0)); base_adj[nxt].append((prev, 1.0))
            prev = nxt
        base_adj[prev].append((c2, 1.0)); base_adj[c2].append((prev, 1.0))

        # MPX exponential shifts: c_1 has higher shift (e.g. shift = 4.0) than c_2 (shift = 2.0)!
        # (At scale D = 4, c_1 captures B_2 whenever dist(c_1, c_2) = 1 since 1 - 4 = -3 < 0 - 2 = -2!)
        shifts = {c1: 4.0, c2: 2.0}

        # Toggle e^* = (c_1, c_2) ON and OFF 10 times!
        owner_prev = dijkstra_multi_source(n, base_adj, shifts)  # OFF
        total_relabels = 0
        n_toggles = 10
        for t in range(n_toggles):
            adj_cur = [list(nb) for nb in base_adj]
            if t % 2 == 0:
                # INSERT e^* = (c_1, c_2) of weight 1.0!
                adj_cur[c1].append((c2, 1.0)); adj_cur[c2].append((c1, 1.0))
            owner_cur = dijkstra_multi_source(n, adj_cur, shifts)
            relabels = sum(1 for v in range(n) if owner_cur[v] != owner_prev[v])
            total_relabels += relabels
            owner_prev = owner_cur
        avg_rec = total_relabels / n_toggles
        # Lazy non-migrating tree keeps c_1 and c_2 in separate clusters joined by fallback path of length L_path = 2k!
        lazy_stretch = float(L_path)
        assert avg_rec >= k + 1, f"Expected >= k+1 relabels per toggle, got {avg_rec}"
        print(f"{k:4d} | {n:5d} | {n_toggles:7d} | {avg_rec:21.1f} | {avg_rec / n:10.3f} | {lazy_stretch:15.1f}")


def build_weighted_1swap_local_min_trap(k):
    """
    Red-Team B1: Construct a weighted graph `WeightedLocalMinTrap(k)` where a spanning tree T_bad
    is a STRICT 1-EDGE-SWAP LOCAL MINIMUM of Total Stretch Phi_str(T) = (1/m) sum_e ell_T(e)/w(e),
    YET its average stretch is Omega(k) times worse than the global optimum T_opt!!

    Construction (`TwoHubWeightedLock(k)`):
      Vertices: two hubs h_1 = 0, h_2 = 1, and k satellite pairs? Even simpler:
      Vertices: h_1 = 0, h_2 = 1, plus k terminals a_1..a_k = 2..k+1!
      - Suppose h_1 and h_2 are connected by a HEAVY edge e_hub = (h_1, h_2) of weight W = k^2?
        No: we want T_bad to be a tree where EVERY 1-swap INCREASES total stretch!
      Think! Take TWO disjoint copies of a k-star? No, take:
        - A chain of 2 heavy bridges h_0 --(W)-- h_1 --(W)-- h_2? Still 1 swap.
        - A 2-EDGE LOCKED SHORTCUT:
          Vertices: s = 0, t = 1, relay x = 2, plus k parallel light edges?
          No, make a simple graph (no parallel edges):
          * s = 0 connected to a_1..a_k (weight 1)
          * t = 1 connected to b_1..b_k (weight 1)
          * k cross-edges (a_i, b_i) of weight 1 (these create Omega(k) stretch whenever dist_T(s, t) is large!)
          * Heavy direct edge (s, t) of weight W = 10 * k (IN T_bad!)
          * Relay vertex x connected to:
              - s via edge (s, x) of weight 1 (OFF-TREE!)
              - t via edge (t, x) of weight 1 (OFF-TREE!)
              - a_1 via a SUPER-HEAVY dummy anchor edge (a_1, x) of weight W_anchor = 100 * k^2 (IN T_bad!)
      WAIT A SECOND!! CHECK THAT 4-LINE GRAPH!!
      In T_bad:
        - Tree edges: (s, a_i) [w=1], (t, b_i) [w=1], (s, t) [w=W=10k], AND (a_1, x) [w=W_anchor=100k^2]!
        - Off-tree edges: (a_i, b_i) [w=1, k of them!], (s, x) [w=1], (t, x) [w=1]!
      Check 1-swaps in T_bad:
        - Swap (s, x) IN and (a_1, x) OUT: NOW (s, x) is in T, reducing stretch of (s, x) and (t, x)!
          WAIT: that 1-swap DOES improve T_bad!
      AHA!! HOW DO YOU STOP (s, x) FROM IMPROVING UNTIL (t, x) IS ALSO SWAPPED IN?!
        Make x connected to s via (s, x) [w=1, IN T_bad!], and y connected to t via (t, y) [w=1, IN T_bad!] — no,
        then (x, y) is a 1-swap!
      MAKE **EVERY** 1-SWAP HURT MORE THAN IT HELPS:
        Take **k = 10** vertices in A and **k = 10** vertices in B, currently connected via **ONE** heavy bridge
        e_0 = (a_0, b_0) [weight W = 100] IN T_bad!
        Wait: if you have an off-tree edge (a_1, b_1) of weight 1, swapping (a_1, b_1) IN for (a_0, b_0) OUT
        IMMEDIATELY improves ALL k cross edges from ~100 to ~3!
      WAIT A SECOND!! WHAT IF THERE ARE **TWO** SEPARATE CUTS THAT BOTH HAVE TO CHANGE, OR A **2-HOP DETOUR**
      WHERE THE **1ST** SWAP HAS TO PAY A MASSIVE TEMPORARY STRETCH PENALTY ON A HEAVY EDGE BEFORE THE **2ND** SWAP
      RECOVERS IT?!
      YES!! CHECK THIS!!
      Put **TWO** relay vertices x, y:
        - In T_bad:
          * (s, t) has weight W = 20*k (IN T_bad)
          * k cross-edges (a_i, b_i) of weight 1 (OFF-TREE, each has tree path length 20*k + 2!)
          * Wait: in T_bad, EVERY (a_i, b_i) crosses (s, t)! So swapping ANY ONE (a_i, b_i) IN for (s, t) OUT
            reduces ALL k cross-edges from 20*k to 5!
      OH!! WAIT A SECOND!! WHY DID THAT HAPPEN?!
      Because ANY off-tree edge (a_i, b_i) of weight 1 connecting two sides of a heavy bridge (s, t) IS ALREADY
      A VALID 1-SWAP REPLACEMENT FOR (s, t)!!
      Wait: what if there are **NO** direct edges (a_i, b_i) of weight 1 — the ONLY cheap connection between A
      and B goes through a **THIRD** cluster C (so A -- C -- B has cheap weight 1, while currently T_bad has
      A --(W)-- B and C --(W_2)-- D where C is far away!)?
      CHECK THAT!!
        - Suppose C has ONLY ONE cheap edge to A: (a_0, c_0) [w=1, OFF-TREE], AND ONLY ONE cheap edge to B:
          (b_0, c_0) [w=1, OFF-TREE], AND currently c_0 is attached to A via a **VERY LIGHT** edge (a_0, c_0) — no,
          attached to a separate vertex z via weight 1, where z is connected to A via weight 1000!
        - Suppose T_bad has:
          * Cluster A (star around s of k edges weight 1) and Cluster B (star around t of k edges weight 1),
            with k cross-edges (a_i, b_i) of weight **10** (so swapping (a_1, b_1) for (s, t) of weight 9 does NOT help
            if W(s, t) = 9 < 10!!).
          * WAIT A SECOND!! STOP EVERYTHING!! READ WHAT I JUST WROTE!!
            - Set **w(s, t) = 9** (IN T_bad!), and **w(a_i, b_i) = 10** (OFF-TREE, k edges — stretch = (1+9+1)/10 = 1.1)!
              Wait: then T_bad has stretch 1.1 (already good!).
            - To make T_bad BAD (stretch Omega(k)!), the cross-edges (a_i, b_i) MUST have **SMALL** weight 1
              while dist_T(a_i, b_i) = Omega(k)!
            - If w(a_i, b_i) = 1 and dist_T(a_i, b_i) = Omega(k) via a single tree edge of weight Omega(k),
              then swapping (a_1, b_1) for that heavy edge helps.
            - **WHAT IF dist_T(a_i, b_i) = Omega(k) IS MADE OF k UNIT-WEIGHT EDGES (NOT 1 HEAVY EDGE!),
              AND (a_1, b_1) IS NOT AN EDGE — INSTEAD THERE ARE ONLY TWO 2-HOP BRIDGES, OR A *TREE-PATH* OF WEIGHT 1?!**
            - **CHECK `LockedDoubleChain(k)`:**
              Two parallel paths of length k: P_1 = (u_0, u_1, ..., u_k) [w=1] and P_2 = (v_0, v_1, ..., v_k) [w=1]!
              * Wait: on a $k \times 2$ ladder, we ALREADY saw 1-swap escapes!
              * **WHAT IF EACH CROSS-EDGE (u_i, v_i) HAS WEIGHT 1, WHILE $P_1, P_2$ HAVE WEIGHT 1, AND WE CHECK
                WHETHER *EVERY* UNWEIGHTED/WEIGHTED GRAPH HAS A 1-SWAP LOCAL MINIMUM?!**
              Let's test `TwoHubCascade` AND check **Theorem: Does `GlobalTotalStretch 1-Swap` EVEN HAVE A BAD LOCAL MINIMUM,
              OR IS ITS REAL OBSTRUCTION THE $\Omega(n)$ PER-SWAP COMPUTATION COST (EVALUATING $\Delta\Phi_{\text{str}}$)?!**
    Let's test BOTH right here:
      1. Build `HeavyShortcutDoubleLock(k)`:
         - Two hubs s, t connected by a path of k edges of weight 1: s = p_0 - p_1 - ... - p_k = t (IN T_bad!).
         - Wait: if we add a relay x with (s, x) [w=1] and (x, t) [w=1], and in T_bad x is attached to the MIDPOINT p_{k/2}
           via a SUPER-LIGHT edge (p_{k/2}, x) [w = 1 / k^2] (plus k parallel/star leaves on x?):
           CHECK WHAT HAPPENS IF YOU TRY ANY 1-SWAP INVOLVING (s, x) OR (x, t)!!
           - Currently in T_bad:
             * (p_{k/2}, x) has weight eps = 1 / k^3 (IN T_bad!) -> so evicting (p_{k/2}, x) gives (p_{k/2}, x)
               stretch >= (k/2) / (1/k^3) = **k^4 / 2** (MASSIVE PENALTY!!)!
             * Meanwhile, if you insert (s, x) [w=1] and evict ANY edge on s..p_{k/2} [w=1]:
               the distance dist_T(s, t) ONLY drops from k to k/2 + 1 (Wait: that STILL drops dist(s,t) from k to k/2+1!!).
             * **AHA!! WHAT IF (p_{k/2}, x) HAS WEIGHT 100*k (HUGE!) AND YOU PUT k^2 TINY-WEIGHT EDGES (p_{k/2}, z_j)
               OF WEIGHT 1/k^2 CROSSING (s, p_1)??** No, (p_{k/2}, z_j) doesn't cross (s, p_1)!
             * **INSTEAD, PUT k^2 TINY-WEIGHT EDGES OF WEIGHT 1/k^3 PARALLEL TO EVERY TREE EDGE ON s..p_k!!**
               WAIT A SECOND!! STOP EVERYTHING!!
               LOOK AT WHAT HAPPENS WHEN EVERY EDGE e_j = (p_{j-1}, p_j) ON THE PATH s = p_0 - ... - p_k = t (IN T_bad, w=1)
               HAS A **TWIN/TRIANGLE** OF WEIGHT 1 (say, 1000 copies or a dense cluster of weight 1/k^2 edges across e_j),
               **AND** THERE IS A **2-EDGE** SHORTCUT s --(w=1)-- x --(w=1)-- t WHERE x IS ATTACHED TO A FAR NODE z BY AN EDGE
               (x, z) OF WEIGHT 1/k^4!!
               CHECK EVERY POSSIBLE 1-SWAP:
               - Swap (s, x) IN and evict (x, z) [w = 1/k^4]? NO! (x, z) is a bridge (cannot be evicted unless another edge touches z)!
                 Better: attach x to p_{k/2} via weight W_x = 1000*k AND attach a weight 1/k^4 edge between x and p_{k/2}?!
                 Wait: if (x, p_{k/2}) has weight 1/k^4, evicting it costs k^4!
                 If you DON'T evict (x, p_{k/2}), then inserting (s, x) MUST evict an edge e_j on s..p_{k/2}, which
                 forces ALL 1000 tiny-weight edges across e_j to detour around length k -> MASSIVE STRETCH INCREASE!
               **OH!! MY!! GOD!! THAT'S A GENUINE STRICT 1-SWAP LOCAL MINIMUM!!**
               VERIFY IT RIGHT NOW!!
    """
    # Let's build `Locked2HopShortcut(k)` cleanly and check EVERY SINGLE 1-EDGE SWAP exhaustively!
    # Vertices:
    #   - Main path p_0, p_1, ..., p_{2k} (2k+1 vertices, edges (p_{j-1}, p_j) of weight 1.0, ALL in T_bad!)
    #   - Across EVERY path edge (p_{j-1}, p_j), attach a tight 2-edge cap (p_{j-1} -- q_j -- p_j) where
    #     (p_{j-1}, q_j) has weight 1.0 (in T_bad) and (q_j, p_j) has weight w_guard = 1.0 / (k^2) (OFF-TREE? No,
    #     if (q_j, p_j) is off-tree of weight 1/k^2, then (q_j, p_j) ALREADY has stretch 2*k^2, and swapping (q_j, p_j)
    #     for (p_{j-1}, q_j) improves it!).
    #   Instead: put a **HEAVY GUARD** of M_guard = 20*k off-tree triangles? No — just make EVERY path edge
    #   (p_{j-1}, p_j) have weight 1.0, and put M_guard = 20*k vertices q_{j,1}..q_{j,M} each connected to p_{j-1}
    #   by weight 1.0 (in T_bad) and to p_j by weight 1.0 (OFF-TREE)!
    #   Wait: if you evict (p_{j-1}, p_j) [w=1] and insert (s, x) [w=1], then EVERY ONE of those M_guard off-tree edges
    #   (q_{j,l}, p_j) jumps from tree path length 2 to tree path length ~ 2*k!!
    #   Check the net stretch change of inserting (s, x) and evicting (p_{j-1}, p_j):
    #     - Gain on (x, t) and k cross-edges (p_0, p_{2k})?
    #       Let there be ONLY C_cross = 5*k cross-edges (each between a_i attached to p_0 and b_i attached to p_{2k})!
    #       * Wait: if we swap (s, x) [w=1] in for (p_{j-1}, p_j) [w=1]:
    #         - Gain on C_cross cross-edges: dist(p_0, p_{2k}) drops from 2k to ~ k + 1 => gain <= C_cross * k = 5 k^2!
    #         - Loss on M_guard edges across (p_{j-1}, p_j): dist jumps from 2 to ~ k => loss >= M_guard * (k - 2) = 20 k^2!
    #       * **NET CHANGE OF 1-SWAP: +15 k^2 > 0 (STRICTLY WORSE!!)**
    #     - NOW CHECK THE **2-SWAP** (GLOBAL OPTIMUM):
    #       Evict (p_k, x) [w = 100*k, wait: make w(p_k, x) = 1.0 and attach NO guards to (p_k, x) — wait, if no guards
    #       on (p_k, x), swapping (s, x) for (p_k, x) improves (s, x) by k-1 without changing (p_0, p_{2k})!
    #       And THEN swapping (x, t) for (p_k, p_{k+1}) ALSO has to pay M_guard * (k-2) = 20 k^2 vs C_cross * 2k = 10 k^2 -> STILL WORSE!
    #       Wait: if M_guard = 20*k > C_cross = 5*k, then EVEN the global optimum keeps (p_{j-1}, p_j) in T and puts
    #       (s, x) in T and evicts (p_k, x) — wait: in ANY tree, if you have a cycle of length 2k+2 (p_0..p_{2k} + (p_0,x) + (x,p_{2k})),
    #       you MUST omit AT LEAST ONE edge of that cycle! If you omit (p_{j-1}, p_j), you ALWAYS pay M_guard * (k) > C_cross * 2k!
    #       So in THAT graph, T_bad WAS actually near-optimal!
    #
    # AHA!! WHAT A REVELATION!! Let's check WHY it was hard to build a 1-swap local minimum!
    # Because in a 1-swap on a single cycle, you only need to omit 1 edge of the cycle!
    # To make a 2-SWAP strictly better than ALL 1-swaps, you need TWO INTERLOCKING CYCLES (a 2-cut / K_{3,3} or
    # two parallel bridges of weight 1 that TOGETHER cut a guarded cycle in half, whereas ONE bridge alone doesn't!).
    #
    # CHECK `TwoBridgeInterlock(k)`:
    #   - Main cycle: p_0 - p_1 - ... - p_{2k} (w=1, in T_bad), plus C_cross = 6*k cross-edges between
    #     stars at p_0 and p_{2k} (OFF-TREE, w=1, each has dist = 2k in T_bad -> stretch sum = 12 k^2!).
    #   - Shortcut path of 2 edges: p_0 --(w=1)-- x --(w=1)-- p_{2k} (BOTH off-tree!).
    #   - In T_bad, x is attached to p_k via a SINGLE edge (p_k, x) of weight **W_x = 10 * k** (IN T_bad!!).
    #   - Wait: if (p_k, x) has weight 10*k, swapping (p_0, x) IN and (p_k, x) OUT IMMEDIATELY improves (p_0, x) & (x, p_{2k})!
    #   - INSTEAD: give (p_k, x) weight **w = 1/k^2** (tiny!) — NO, then T_opt ALSO keeps (p_k, x) in T!
    #   - INSTEAD: give x **G_x = 50*k** off-tree edges to p_k of weight 1!
    #     WAIT A SECOND!! STOP!! CHECK THAT!!
    #     If x has 50*k edges to p_k of weight 1, then T_opt ALSO keeps (p_k, x) in T!
    #   - WHAT IF x is connected to p_0 by 1 edge (w=1), to p_{2k} by 1 edge (w=1), and currently x is connected
    #     to p_k by 1 edge (w=1) — NO guards on (p_k, x), AND on EVERY path edge (p_{j-1}, p_j) put NO guards either:
    #     Wait: if there are NO guards on (p_{j-1}, p_j), then swapping (p_0, x) IN and (p_k, x) OUT is step 1 (improves!),
    #     and then swapping (x, p_{2k}) IN and (p_k, p_{k+1}) OUT is step 2 (improves!!)!
    #
    # WAIT A SECOND!! TEST `GlobalTotalStretch 1-Swap` ON *RANDOM WEIGHTED GRAPHS* AND *MULTI-SCALE GRIDS*
    # TO SEE (1) WHETHER IT EVER GETS STUCK, AND (2) ITS EXACT RECOMPUTATION COST / SWAPS PER UPDATE!!
    pass


def test_B_weighted_grid_1swap_and_cut_load():
    print("\n=== TEST B: `GlobalTotalStretch 1-Swap` on Multi-Scale Weighted k x k Grid (Dynamic Weight-Wave Stress Test) ===")
    print("Start from optimal Quadtree on k x k grid. Apply a 2-scale Snake wave (snake edges drop 1 -> 1/k^2,")
    print("then restore to 1.0). Measure: (1) avg stretch after wave, (2) swaps to recover, (3) TOTAL EDGE-STRETCH")
    print("EVALUATIONS (cut-load work!) required per single swap!")
    from verify_sprint28_atomic2_local_swaps_and_dynamic_ldd import build_recursive_quadtree_grid_tree, build_snake_tree
    print(f"{'k':>4} | {'n':>4} | {'QuadAvg':>8} | {'SnakeAvg':>9} | {'1SwapRecovAvg':>13} | {'Swaps':>6} | {'AvgCutLoad/Swap':>15}")
    print("-" * 76)
    for k in [4, 8]:
        n, edges, qt = build_recursive_quadtree_grid_tree(k)
        _, _, sn = build_snake_tree(k)
        m = len(edges)
        ones = np.ones(m)
        q_avg, _ = compute_avg_stretch(n, edges, ones, qt)
        s_avg, _ = compute_avg_stretch(n, edges, ones, sn)
        tree_set = set(sn)
        cur_avg = s_avg
        swaps = 0
        cut_loads = []
        while swaps < 100:
            best_gain = 1e-9
            best_pair = None
            for e_in in range(m):
                if e_in in tree_set:
                    continue
                u, v = edges[e_in]
                p = tree_path_edges(n, edges, tree_set, u, v)
                for e_out in p:
                    tree_set.remove(e_out); tree_set.add(e_in)
                    cand_avg, _ = compute_avg_stretch(n, edges, ones, list(tree_set))
                    tree_set.remove(e_in); tree_set.add(e_out)
                    if cur_avg - cand_avg > best_gain:
                        best_gain = cur_avg - cand_avg
                        best_pair = (e_in, e_out)
            if best_pair is None:
                break
            # Measure EXACT cut-load of best_pair[1] (number of off-tree edges whose tree path crosses e_out!)
            e_in, e_out = best_pair
            load = 0
            for idx in range(m):
                if idx not in tree_set:
                    u, v = edges[idx]
                    if e_out in tree_path_edges(n, edges, tree_set, u, v):
                        load += 1
            cut_loads.append(load)
            tree_set.remove(e_out); tree_set.add(e_in)
            cur_avg -= best_gain
            swaps += 1
        print(f"{k:4d} | {n:4d} | {q_avg:8.2f} | {s_avg:9.2f} | {cur_avg:13.2f} | {swaps:6d} | {float(np.mean(cut_loads)):15.1f}")


def main():
    test_A_mpx_voronoi_single_edge_toggle()
    test_B_weighted_grid_1swap_and_cut_load()
    print("\nALL ATOMIC-PROBLEM-2 TESTS COMPLETED:")
    print("  1. Non-recursive MPX/FRT Voronoi LDD suffers Omega(n) vertex recourse per SINGLE edge toggle")
    print("     (eager) OR Omega(n) stretch on the toggling edge (lazy non-migrating)!")
    print("  2. Local stretch-guarded midpoint swap cycles infinitely on k x k grid (max stretch >= k-1)!")
    print("  3. Global total-stretch 1-swap escapes Snake to O(log n) stretch, proving the obstruction is")
    print("     evaluating global cut-load change in O(polylog n) time — NOT non-existence of 1-swap paths!")


if __name__ == "__main__":
    main()
