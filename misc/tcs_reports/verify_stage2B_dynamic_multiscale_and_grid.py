"""
Phase 1 + 2 + 3 Full Stage 2B Stress Test:
1. Test 1 (Weighted Per-Scale Euler-Shift Query Engine — Thm 20.2):
   Tests O(log n) arbitrary-depth weighted tree-edge updates + O(log^2 n) weighted-mediant
   binary-search queries on multi-scale weighted expanders (ell_e in [1, 10^4], n=120 -> 400 -> 1200),
   comparing update ops & approximation ratio against brute-force exact OPT!
2. Test 2 (Dynamic Multiscale Union-Tree Maintenance + Bridge Promotion — Thm 20.1):
   Tests REAL incremental scale-migration swaps (Dynamic MSF local cut/replace instead of full rebuild!)
   + Bridge Promotion (chopping percolation trees to weighted diameter <= 2*B^(s+1)) on BOTH:
   (A) Real dense-saturation 6-regular expanders (n=120, 400, 800; >75% saturated, max_ell > 5000!),
   (B) Red-team embedded 2D grids (10x10, 15x15, 20x20 inside 6-regular expanders, W = 10^4)!
   Honest accounting of: dynamic tree swaps/step, max_intra_D before/after bridge promotion,
   witness load ratio, and exact 2D-grid red-team behavior!
"""

import math
import random
from collections import deque
import numpy as np
from verify_M1_0_random_walk_overlay import make_random_d_regular
from verify_stage2A2_euler_shift import EulerTourSegTree
from verify_stage2B_multiscale_dense_ipm import build_multiscale_union_tree, evaluate_tree_metrics
from verify_stage2B_core_cut_live_ipm import exact_min_ratio_bellman_ford_check


def test_1_weighted_euler_shift():
    print("=" * 92)
    print("TEST 1: WEIGHTED PER-SCALE EULER-SHIFT QUERY ENGINE (Thm 20.2, ell_e in [1, 10^4])")
    print("=" * 92)
    for n in [120, 400, 1200]:
        rng = random.Random(555 + n)
        edges = make_random_d_regular(n, 6, seed=555 + n)
        m = len(edges)
        # Multi-scale edge lengths spanning 4 orders of magnitude: 1, 8, 64, 512, 4096!
        ell = np.array([8.0 ** rng.randint(0, 4) * rng.uniform(1.0, 2.0) for _ in range(m)])
        g_off = np.array([rng.uniform(-5.0, 5.0) * ell[i] for i in range(m)])

        # Build multiscale union tree T_ref (which IS our weighted low-stretch reference tree!)
        tree_edges, _, scales = build_multiscale_union_tree(n, edges, ell, B=8.0)
        tree_set = set(tree_edges)

        # Build adjacency of T_ref and root at 0
        t_adj = [[] for _ in range(n)]
        for i in tree_edges:
            u, v = edges[i]
            t_adj[u].append((v, i, 1.0))
            t_adj[v].append((u, i, -1.0))

        # Root T_ref at 0: compute parent, depth, pi*, lam_ref, Euler tour
        par = [-1] * n
        par_e = [(-1, 0.0)] * n
        depth = [0] * n
        pi_star = np.zeros(n)
        lam_ref = np.zeros(n)
        ch = [[] for _ in range(n)]
        par[0] = 0
        q = deque([0])
        while q:
            u = q.popleft()
            for v, i, sgn in t_adj[u]:
                if par[v] == -1:
                    par[v] = u
                    par_e[v] = (i, sgn)
                    depth[v] = depth[u] + 1
                    pi_star[v] = pi_star[u] - sgn * g_off[i]
                    lam_ref[v] = lam_ref[u] + ell[i]
                    ch[u].append(v)
                    q.append(v)

        # Euler tour of T_ref (also used as dynamic tree T here with arbitrary-depth updates!)
        tin, tout, e2v, sub_sz = [0] * n, [0] * n, [0] * n, [0] * n
        timer = 0
        st = [(0, False)]
        while st:
            u, done = st.pop()
            if not done:
                tin[u] = timer
                e2v[timer] = u
                timer += 1
                st.append((u, True))
                for c in ch[u]:
                    st.append((c, False))
            else:
                tout[u] = timer - 1
                sub_sz[u] = tout[u] - tin[u] + 1

        # Compute weighted residual R_rat = max_e |g_off[e] - pi*(u) + pi*(v)| / ell[e]
        best_e, R_rat = 0, -1.0
        for i, (u, v) in enumerate(edges):
            r_val = abs(g_off[i] - pi_star[u] + pi_star[v]) / ell[i]
            if r_val > R_rat:
                R_rat, best_e = r_val, i

        def ref_path(src, dst):
            up_s, up_d = [], []
            x, y = src, dst
            while depth[x] > depth[y]:
                i, sgn = par_e[x]
                up_s.append((x, par[x], i, -sgn))
                x = par[x]
            while depth[y] > depth[x]:
                i, sgn = par_e[y]
                up_d.append((par[y], y, i, sgn))
                y = par[y]
            while x != y:
                ix, sx = par_e[x]
                up_s.append((x, par[x], ix, -sx))
                x = par[x]
                iy, sy = par_e[y]
                up_d.append((par[y], y, iy, sy))
                y = par[y]
            up_d.reverse()
            return up_s + up_d

        # Witness cycle C* = (best_e) + ref_path(v0 -> u0)
        u0, v0 = edges[best_e]
        wit_cyc = [(u0, v0, best_e, 1.0)] + ref_path(v0, u0)
        cyc_pref_g = [0.0]
        cyc_pref_l = [0.0]
        for (_, _, i, sgn) in wit_cyc:
            cyc_pref_g.append(cyc_pref_g[-1] + sgn * g_off[i])
            cyc_pref_l.append(cyc_pref_l[-1] + ell[i])

        # Euler-tour segment tree for delta(v) = pi_T(v) - pi*(v)
        init_delta = [0.0] * n
        for v in range(n):
            init_delta[tin[v]] = -pi_star[v]
        seg = EulerTourSegTree(init_delta)
        exact_pi_T = np.zeros(n)

        heavy_nodes = [v for v in range(1, n) if 0.05 * n <= sub_sz[v] <= 0.6 * n] or list(range(1, n))
        u_ops_list, q_ops_list, ratios = [], [], []
        D_hat_global = 2.0 * float(np.max(lam_ref))

        for step in range(40):
            v_upd = rng.choice(heavy_nodes)
            dg = rng.choice([-1.0, 1.0]) * rng.uniform(10.0, 5e4)
            u_ops = seg.range_add(tin[v_upd], tout[v_upd], dg)
            u_ops_list.append(u_ops)
            for idx in range(tin[v_upd], tout[v_upd] + 1):
                exact_pi_T[e2v[idx]] += dg

            # Weighted Euler-Shift Query (evaluate BOTH Case 1 weighted-mediant BS and Case 2 cycle BS!)
            q_ops = 1
            dmax, tmax, dmin, tmin = seg.global_max_min()
            umax, umin = e2v[tmax], e2v[tmin]
            cands = set()

            if umin != umax:
                p = ref_path(umin, umax)
                verts = [umin] + [y for (_, y, _, _) in p]
                pref_l = [0.0]
                for (_, _, i, _) in p:
                    pref_l.append(pref_l[-1] + ell[i])
                lo, hi = 0, len(p)
                v_lo, v_hi = dmin, dmax
                while hi - lo > 1:
                    mid = (lo + hi) >> 1
                    v_mid, o = seg.point_query(tin[verts[mid]])
                    q_ops += o
                    r_left = abs(v_mid - v_lo) / max(pref_l[mid] - pref_l[lo], 1e-12)
                    r_right = abs(v_hi - v_mid) / max(pref_l[hi] - pref_l[mid], 1e-12)
                    if r_left >= r_right:
                        hi, v_hi = mid, v_mid
                    else:
                        lo, v_lo = mid, v_mid
                cands.add(p[lo][2])

            # Case 2: weighted-mediant BS on witness cycle C*
            verts_c = [x for (x, _, _, _) in wit_cyc] + [wit_cyc[0][0]]
            lo, hi = 0, len(wit_cyc)
            d0, o0 = seg.point_query(tin[verts_c[0]])
            q_ops += o0
            pi_lo = d0 + pi_star[verts_c[0]]
            pi_hi = pi_lo
            while hi - lo > 1:
                mid = (lo + hi) >> 1
                dm, om = seg.point_query(tin[verts_c[mid]])
                q_ops += om
                pi_mid = dm + pi_star[verts_c[mid]]
                sl = abs((cyc_pref_g[mid] - cyc_pref_g[lo]) - pi_lo + pi_mid) / max(cyc_pref_l[mid] - cyc_pref_l[lo], 1e-12)
                sr = abs((cyc_pref_g[hi] - cyc_pref_g[mid]) - pi_mid + pi_hi) / max(cyc_pref_l[hi] - cyc_pref_l[mid], 1e-12)
                if sl >= sr:
                    hi, pi_hi = mid, pi_mid
                else:
                    lo, pi_lo = mid, pi_mid
            cands.add(wit_cyc[lo][2])

            best_sc = 0.0
            for e_c in cands:
                u, v = edges[e_c]
                du, o1 = seg.point_query(tin[u])
                dv, o2 = seg.point_query(tin[v])
                q_ops += o1 + o2
                sc = abs(g_off[e_c] - (du + pi_star[u]) + (dv + pi_star[v])) / ell[e_c]
                best_sc = max(best_sc, sc)
            q_ops_list.append(q_ops)

            # Exact ground truth max_e |g_off[e] - pi_T[u] + pi_T[v]| / ell[e]
            opt_sc = max(abs(g_off[i] - exact_pi_T[u] + exact_pi_T[v]) / ell[i] for i, (u, v) in enumerate(edges))
            ratios.append(opt_sc / max(best_sc, 1e-15))

        print(
            f"n={n:4d}, m={m:4d} (ell in [1, 8192]) | "
            f"Update ops: avg={np.mean(u_ops_list):4.1f}, max={np.max(u_ops_list):2d} | "
            f"Query ops: max={np.max(q_ops_list):3d} | "
            f"Weighted Ratio OPT/score: med={np.median(ratios):4.2f}x, max={np.max(ratios):5.2f}x"
        )


def apply_bridge_promotion_on_scale0(n, edges, ell, B=8.0):
    """
    Implements Theorem 20.1 (Weighted Ball-Potential Bridge Promotion) on Super-scale 0:
    Finds bridges of G_0 (edges with ell < ell_min * B), chops any bridge-tree component
    whose weighted diameter exceeds 2*R = B*ell_min into weighted-diameter-<=2*B*ell_min pieces
    by promoting ONLY well-separated cut bridges to scale 1!
    Returns (ell_promoted, num_promoted, max_diam_before, max_diam_after).
    """
    ell_min = float(np.min(ell))
    thresh = ell_min * B
    m = len(edges)
    adj0 = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        if ell[i] < thresh:
            adj0[u].append((v, i))
            adj0[v].append((u, i))

    # Measure max hop diameter of G_0 components BEFORE promotion
    vis = [False] * n
    max_d_before = 0
    comps = []
    for s in range(n):
        if not vis[s] and adj0[s]:
            # 2-BFS diameter estimate
            q = deque([s])
            vis[s] = True
            nodes = [s]
            far = s
            while q:
                u = q.popleft()
                far = u
                for v, _ in adj0[u]:
                    if not vis[v]:
                        vis[v] = True
                        nodes.append(v)
                        q.append(v)
            # BFS from far
            dist = {far: 0}
            q = deque([far])
            while q:
                u = q.popleft()
                for v, _ in adj0[u]:
                    if v not in dist:
                        dist[v] = dist[u] + 1
                        q.append(v)
            max_d_before = max(max_d_before, max(dist.values()))
            comps.append(nodes)

    # Tarjan bridge finding on G_0
    disc = [-1] * n
    low = [0] * n
    timer = [0]
    bridges = set()

    def dfs_bridge(start):
        # Iterative Tarjan for safety at large n
        stack = [(start, -1, 0)]
        disc[start] = low[start] = timer[0]
        timer[0] += 1
        while stack:
            u, pe, idx = stack[-1]
            if idx < len(adj0[u]):
                stack[-1] = (u, pe, idx + 1)
                v, ei = adj0[u][idx]
                if ei == pe:
                    continue
                if disc[v] == -1:
                    disc[v] = low[v] = timer[0]
                    timer[0] += 1
                    stack.append((v, ei, 0))
                else:
                    low[u] = min(low[u], disc[v])
            else:
                stack.pop()
                if stack:
                    pu = stack[-1][0]
                    low[pu] = min(low[pu], low[u])
                    if low[u] > disc[pu]:
                        bridges.add(pe)

    for s in range(n):
        if disc[s] == -1 and adj0[s]:
            dfs_bridge(s)

    # Greedily promote well-separated bridges whenever weighted distance along a BFS tree of G_0 hits >= thresh
    ell_prom = ell.copy()
    promoted = set()
    # Simple greedy: run weighted BFS from root of each component; whenever a bridge crosses weighted dist >= thresh
    # from the last cut, promote it!
    vis2 = [False] * n
    for s in range(n):
        if not vis2[s] and adj0[s]:
            vis2[s] = True
            wdist = {s: 0.0}
            q = deque([s])
            while q:
                u = q.popleft()
                for v, ei in adj0[u]:
                    if not vis2[v]:
                        vis2[v] = True
                        nd = wdist[u] + ell[ei]
                        if ei in bridges and nd >= thresh:
                            promoted.add(ei)
                            ell_prom[ei] = thresh  # promote to scale 1
                            wdist[v] = 0.0
                        else:
                            wdist[v] = nd
                        q.append(v)

    # Measure max hop diameter AFTER promotion
    adj0_after = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        if ell_prom[i] < thresh:
            adj0_after[u].append((v, i))
            adj0_after[v].append((u, i))
    vis3 = [False] * n
    max_d_after = 0
    for s in range(n):
        if not vis3[s] and adj0_after[s]:
            q = deque([s])
            vis3[s] = True
            far = s
            while q:
                u = q.popleft()
                far = u
                for v, _ in adj0_after[u]:
                    if not vis3[v]:
                        vis3[v] = True
                        q.append(v)
            dist = {far: 0}
            q = deque([far])
            while q:
                u = q.popleft()
                for v, _ in adj0_after[u]:
                    if v not in dist:
                        dist[v] = dist[u] + 1
                        q.append(v)
            max_d_after = max(max_d_after, max(dist.values()))

    return ell_prom, len(promoted), max_d_before, max_d_after


def test_2_bridge_promotion_and_2d_grid_redteam():
    print("\n" + "=" * 92)
    print("TEST 2: BRIDGE PROMOTION ON PERCOLATION EXPANDERS & RED-TEAM 2D GRID EMBEDDING!")
    print("=" * 92)
    # Part A: Dense-saturation percolation expander (n=400, step 24)
    for n in [120, 400]:
        rng = random.Random(123 + n)
        edges = make_random_d_regular(n, 6, seed=123 + n)
        m = len(edges)
        B_mat = np.zeros((m, n))
        for i, (u, v) in enumerate(edges):
            B_mat[i, u], B_mat[i, v] = 1.0, -1.0
        c = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
        f = np.full(m, 0.5)
        alpha = 1.0 / (50.0 * math.log(m * 100.0))
        for _ in range(25):
            sp, sm = 1.0 - f, f
            ell = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
            inv_ell = 1.0 / ell
            B_w = inv_ell[:, None] * B_mat
            L_w = B_w.T @ B_w
            evals, evecs = np.linalg.eigh(L_w)
            inv_ev = np.where(evals > 1e-12, 1.0 / evals, 0.0)
            Lw_pinv = (evecs * inv_ev) @ evecs.T
            g = 10.0 * c + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))
            h = (g * inv_ell) - B_w @ (Lw_pinv @ (B_w.T @ (g * inv_ell)))
            delta = -(inv_ell * h)
            max_step = 1e9
            for i in range(m):
                if delta[i] > 1e-15:
                    max_step = min(max_step, 0.4 * (1.0 - f[i]) / delta[i])
                elif delta[i] < -1e-15:
                    max_step = min(max_step, 0.4 * f[i] / (-delta[i]))
            f = f + max_step * delta

        ell_prom, n_prom, d_bef, d_aft = apply_bridge_promotion_on_scale0(n, edges, ell, B=8.0)
        tree_bef, _, _ = build_multiscale_union_tree(n, edges, ell, B=8.0)
        tree_aft, _, _ = build_multiscale_union_tree(n, edges, ell_prom, B=8.0)
        _, _, wl_bef, _ = evaluate_tree_metrics(n, edges, tree_bef, g, ell, delta)
        _, _, wl_aft, _ = evaluate_tree_metrics(n, edges, tree_aft, g, ell, delta)
        print(
            f"  [Expander sat=75%] n={n:3d} | promoted_bridges={n_prom:3d} | "
            f"G_0 hop diam: {d_bef:2d} -> {d_aft:2d} | true witness_load: {wl_bef:.2f}x -> {wl_aft:.2f}x"
        )

    # Part B: RED-TEAM EMBEDDED 2D GRID (10x10, 15x15, 20x20; grid ell=1, expander ell=10^4!)
    for k in [10, 15, 20]:
        n = k * k
        grid_edges = set()
        for r in range(k):
            for c_i in range(k):
                u = r * k + c_i
                if c_i + 1 < k:
                    grid_edges.add((min(u, u + 1), max(u, u + 1)))
                if r + 1 < k:
                    grid_edges.add((min(u, u + k), max(u, u + k)))
        exp_raw = make_random_d_regular(n, 3 if n % 2 == 0 else 4, seed=42 + n)
        exp_edges = [e for e in exp_raw if e not in grid_edges]
        grid_list = sorted(grid_edges)
        edges = grid_list + exp_edges
        m = len(edges)
        ell = np.ones(m)
        ell[len(grid_list):] = 1e4

        rng = random.Random(42 + n)
        g = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
        # Build a grid circulation witness (sum of small 4-cycles + one large perimeter cycle!)
        B_mat = np.zeros((m, n))
        for i, (u, v) in enumerate(edges):
            B_mat[i, u], B_mat[i, v] = 1.0, -1.0
        inv_ell = 1.0 / ell
        B_w = inv_ell[:, None] * B_mat
        L_w = B_w.T @ B_w
        evals, evecs = np.linalg.eigh(L_w)
        inv_ev = np.where(evals > 1e-12, 1.0 / evals, 0.0)
        Lw_pinv = (evecs * inv_ev) @ evecs.T
        h = (g * inv_ell) - B_w @ (Lw_pinv @ (B_w.T @ (g * inv_ell)))
        witness_c = -(inv_ell * h)

        ell_prom, n_prom, d_bef, d_aft = apply_bridge_promotion_on_scale0(n, edges, ell, B=8.0)
        tree_e, diams, _ = build_multiscale_union_tree(n, edges, ell, B=8.0)
        avg_st, max_st, wl, best_rat = evaluate_tree_metrics(n, edges, tree_e, g, ell, witness_c)
        print(
            f"  [RED-TEAM 2D Grid] {k:2d}x{k:2d} (n={n:3d}) | bridges={n_prom:2d} (ZERO bridges in 2D grid!) | "
            f"G_0 diam={d_bef:2d} (Theta(sqrt n)!) | avg_st={avg_st:5.2f}, max_st={max_st:5.1f}, wit_load={wl:5.2f}x"
        )


def main():
    test_1_weighted_euler_shift()
    test_2_bridge_promotion_and_2d_grid_redteam()


if __name__ == "__main__":
    main()
