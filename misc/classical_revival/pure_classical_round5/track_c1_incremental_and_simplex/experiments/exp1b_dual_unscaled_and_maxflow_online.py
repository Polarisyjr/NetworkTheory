"""
Track C1 — Part I Supplement:
  1. Complete Dual-Space Monotonicity Check on ALL edge classes of G_K (not just trap edge e0)
     and exact scaling of unscaled s_plus(mu) reversal on SerialBottleneck(r = 8..96).
  2. Online Edge-Arrival Exact s-t Max-Flow (non-bipartite directed graphs: 3D Grid, DinicTower,
     SerialBottleneck) verifying residual arc deletions and BFS scan work vs O(m log n).
"""

import math
import random
from collections import deque
import numpy as np
from scipy.optimize import minimize, linprog
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve

from exp1_part1_incremental_excavation import (
    analyze_trajectory_reversals,
    build_3d_grid_flow,
    build_dinic_tower_flow,
    build_serial_bottleneck,
    dinic_max_flow,
    highs_max_flow,
    solve_general_central_path,
)


def check_all_gk_edges():
    print("=" * 98)
    print("PART I.1-SUPP A: ALL EDGE CLASSES OF G_K — UNSCALED DUAL SLACKS s+(mu), s-(mu) & SCALED RATIOS")
    print("=" * 98)
    print(f"{'K':>5} | {'e0 s+(UD)':>10} {'e1 s+(UD)':>10} {'ec s+(UD)':>10} {'e1 s-(DU)':>10} {'ec s-(DU)':>10} | {'max s+':>9} {'max s-':>9}")
    print("-" * 98)

    Ks = [10, 40, 160, 640, 2560]
    max_sp_list, max_sm_list = [], []
    for K in Ks:
        def phi_bip(vars_vec, mu):
            x0, x1, xc, xw = vars_vec
            fa0 = x0 + x1
            fa1 = x1 + K * xc
            fc = xc + xw
            fw = xw
            F = x0 + 2.0 * x1 + 2.0 * K * (xc + xw)
            vals = [x0, 1 - x0, x1, 1 - x1, xc, 1 - xc, xw, 1 - xw,
                    fa0, 1 - fa0, fa1, 1 - fa1, fc, 1 - fc, fw, 1 - fw]
            if any(v <= 1e-15 for v in vals):
                return 1e30

            def lb(z):
                return -(math.log(z) + math.log(1.0 - z))

            barrier = (
                1.0 * lb(x0) + 2.0 * lb(x1) + 2.0 * K * lb(xc) + 2.0 * K * lb(xw)
                + 2.0 * lb(fa0) + 2.0 * lb(fa1) + 2.0 * K * lb(fc) + 2.0 * K * lb(fw)
            )
            return -F / mu + barrier

        mus = np.geomspace(1e2, 1e-5, 90)
        x_cur = np.array([0.4, 0.1, 0.3 / K, 0.4])
        # Track s_plus = mu / (1 - f) and s_minus = mu / f for ALL 8 edge classes!
        sp_all = [[] for _ in range(8)]
        sm_all = [[] for _ in range(8)]
        for mu in mus:
            res = minimize(phi_bip, x_cur, args=(mu,), method="Nelder-Mead",
                           options={"xatol": 1e-13, "fatol": 1e-13, "maxiter": 15000})
            res = minimize(phi_bip, res.x, args=(mu,), method="BFGS",
                           options={"gtol": 1e-12, "maxiter": 3000})
            x_cur = res.x
            x0, x1, xc, xw = x_cur
            fs = [x0, x1, xc, xw, x0 + x1, x1 + K * xc, xc + xw, xw]
            for idx, fv in enumerate(fs):
                sp_all[idx].append(mu / (1.0 - fv))
                sm_all[idx].append(mu / fv)

        sp_revs = [max(analyze_trajectory_reversals(sp_all[i])) for i in range(8)]
        sm_revs = [max(analyze_trajectory_reversals(sm_all[i])) for i in range(8)]
        max_sp_list.append(max(sp_revs))
        max_sm_list.append(max(sm_revs))
        print(f"{K:>5} | {sp_revs[0]:>9.2f}x {sp_revs[1]:>9.2f}x {sp_revs[2]:>9.2f}x "
              f"{sm_revs[1]:>9.2f}x {sm_revs[2]:>9.2f}x | {max(sp_revs):>8.2f}x {max(sm_revs):>8.2f}x")

    slope_sp = np.polyfit(np.log(Ks), np.log(max_sp_list), 1)[0]
    slope_sm = np.polyfit(np.log(Ks), np.log(max_sm_list), 1)[0]
    print(f"Scaling over ALL edges of G_K: max unscaled s_plus ~ K^{slope_sp:.3f}, max unscaled s_minus ~ K^{slope_sm:.3f}")


def check_serial_bottleneck_dual_scaling():
    print("\n" + "=" * 98)
    print("PART I.1-SUPP B: UNSCALED DUAL SLACK s_plus(mu) REVERSAL SCALING ON SerialBottleneck(r=8..96)")
    print("=" * 98)
    mus = np.geomspace(1e2, 1e-5, 75)
    rs = [8, 16, 32, 64, 96]
    sp_maxs, sm_maxs = [], []
    for r_val in rs:
        n, edges, s, t = build_serial_bottleneck(r_val)
        res = solve_general_central_path(n, edges, s, t, mus)
        m = len(edges)
        max_sp = max(max(analyze_trajectory_reversals(res["sp"][:, e])) for e in range(m))
        max_sm = max(max(analyze_trajectory_reversals(res["sm"][:, e])) for e in range(m))
        sp_maxs.append(max_sp)
        sm_maxs.append(max_sm)
        print(f"SerialBottleneck(r={r_val:>2}): n={n:>3}, m={m:>3} | max unscaled s+ rev = {max_sp:>6.2f}x | "
              f"max unscaled s- rev = {max_sm:>6.2f}x | KKT={res['max_kkt']:.1e}")
    slope = np.polyfit(np.log(rs), np.log(sp_maxs), 1)[0]
    print(f"Unscaled s_plus(mu) reversal on SerialBottleneck scales as r^{slope:.3f} (UNBOUNDED poly(n)!)")


def run_online_maxflow_edmonds_karp(n, ordered_edges, s, t):
    """
    Maintain exact s-t max-flow under online directed edge insertions.
    Whenever arc (u, v, cap) arrives:
      - Add arc to residual network.
      - Run BFS augmenting paths in residual graph G_f until no s-t path exists.
    Tracks: exact max-flow, total BFS edge scans, total augmenting-path length,
    and exact count of residual arc deletions (= saturating arc flips in G_f).
    """
    adj = [[] for _ in range(n)]
    flow = 0.0
    total_scans = 0
    total_aug_len = 0
    res_deletions = 0

    for u, v, cap in ordered_edges:
        adj[u].append([v, float(cap), len(adj[v])])
        adj[v].append([u, 0.0, len(adj[u]) - 1])

        # Augment via shortest paths in G_f until no s-t path remains
        while True:
            parent = [(-1, -1)] * n
            parent[s] = (s, -1)
            q = deque([s])
            found = False
            while q:
                curr = q.popleft()
                for idx, (nxt, rcap, _) in enumerate(adj[curr]):
                    total_scans += 1
                    if rcap > 1e-12 and parent[nxt][0] == -1:
                        parent[nxt] = (curr, idx)
                        if nxt == t:
                            found = True
                            q.clear()
                            break
                        q.append(nxt)
            if not found:
                break
            # Find bottleneck & push
            bn = 1e18
            plen = 0
            cur = t
            while cur != s:
                p, idx = parent[cur]
                bn = min(bn, adj[p][idx][1])
                cur = p
                plen += 1
            cur = t
            while cur != s:
                p, idx = parent[cur]
                e = adj[p][idx]
                e[1] -= bn
                adj[cur][e[2]][1] += bn
                if e[1] <= 1e-12:
                    res_deletions += 1  # forward residual arc DELETED from G_f!
                cur = p
            flow += bn
            total_aug_len += plen

    return {
        "flow": flow,
        "scans": total_scans,
        "aug_len": total_aug_len,
        "res_deletions": res_deletions,
    }


def check_online_directed_maxflow():
    print("\n" + "=" * 98)
    print("PART I.2-SUPP: ONLINE EDGE-INSERTION DIRECTED s-t MAX-FLOW (3D Grid & DinicTower)")
    print("=" * 98)
    print(f"{'Instance':<22} {'n':>4} {'m':>5} {'Order':<10} | {'Flow':>6} {'HiGHS':>6} | "
          f"{'BFS Scans':>9} {'Scans/(m log n)':>15} {'AugLen':>7} {'ResDel':>7}")
    print("-" * 98)

    instances = [
        ("3D Grid(L=4, unit)", build_3d_grid_flow(4, False)),
        ("3D Grid(L=5, unit)", build_3d_grid_flow(5, False)),
        ("3D Grid(L=5, rand)", build_3d_grid_flow(5, True)),
        ("DinicTower(k=12)", build_dinic_tower_flow(12)),
        ("DinicTower(k=24)", build_dinic_tower_flow(24)),
    ]
    for name, (n, edges, s, t) in instances:
        f_opt = highs_max_flow(n, edges, s, t)
        m = len(edges)
        mlogn = m * math.log2(max(2, n))
        for mode in ["random", "geometric", "reverse"]:
            ord_e = list(edges)
            if mode == "random":
                random.Random(11).shuffle(ord_e)
            elif mode == "reverse":
                ord_e.reverse()
            r = run_online_maxflow_edmonds_karp(n, ord_e, s, t)
            assert abs(r["flow"] - f_opt) < 1e-9
            print(f"{name:<22} {n:>4} {m:>5} {mode:<10} | {r['flow']:>6.1f} {f_opt:>6.1f} | "
                  f"{r['scans']:>9d} {r['scans']/mlogn:>15.2f} {r['aug_len']:>7d} {r['res_deletions']:>7d}")


if __name__ == "__main__":
    check_all_gk_edges()
    check_serial_bottleneck_dual_scaling()
    check_online_directed_maxflow()
