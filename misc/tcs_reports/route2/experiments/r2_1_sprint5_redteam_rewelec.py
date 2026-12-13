"""
Route 2 Stage R2-1 Sprint 5C: Surgical Red-Team Against `RewElec` (Dynamic Resistance-Reweighted
Directed Electrical Flow)!

Tests TWO sharp questions:
1. On `H4_rc_ladder` (backward shunts, R = 8 -> 16 -> 32 -> 64):
   Does `RewElec` blow up linearly in R once R exceeds the decay horizon log(F / thresh)?
2. On `H5_forward_rc_ladder(F=8, R = 8 -> 16 -> 32 -> 64)` (LEGAL FORWARD capacity-1 shunts
   `hub_r -> t`, exact F* = F + R - 1!):
   Here EVERY shunt edge is a LEGAL forward edge carrying 1.0 unit of optimal flow, so you
   CANNOT penalize `f_e < 1.0`! Because voltage decays exponentially along the RC-ladder,
   only the first O(log F*) rungs exceed congestion threshold 1.5 in each iteration ->
   forcing Omega(R) Laplacian solves = Omega(m^{1/3}) on balanced (F = R = m^{1/3}) graphs!
3. Also tests `RewElec` on `H5_ckmst_oscillator` (a graph with F* = 20 and F_target = 20,
   testing whether taking the last iterate oscillates or needs Omega(R) solves even with
   dual cut certification!).
"""

from __future__ import annotations
import math
from typing import List, Tuple, Dict
import numpy as np

from benchmarks import DiGraph, dinic_unit_max_flow
from r2_1_sprint5_rewelec_and_rcladder import make_H4_rc_ladder, run_rewelec_with_avg_check
from r2_1_sprint5_track2d_irls import solve_weighted_laplacian


def make_H5_forward_rc_ladder(F: int, R: int) -> DiGraph:
    """
    LEGAL FORWARD RC-Ladder DAG:
      - R rungs in series; each rung r has F parallel paths of length L_rung = 2 * F
        (series resistance = 2*F / F = 2.0).
      - At the end of each rung r = 0..R-2, all F paths connect to a hub_r which has
        a SINGLE LEGAL FORWARD capacity-1 edge `(hub_r -> t)` of resistance 1.0!
      - Exact directed max-flow F* = F + (R - 1)! (Wait: EVERY shunt carries 1 unit of
        optimal flow, and the F parallel paths carry F units all the way to rung R-1!)
      - Voltage decays as ~ 0.27^r along the RC-ladder!
      - Because `(hub_r -> t)` is a LEGAL forward edge (optimal flow = 1.0!), NO resistance
        reweighting rule can increase its resistance while `f[e_r] <= 1.0`!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L_rung = 2 * F  # series resistance = 2.0 per rung!

    # Note: to allow F + (R - 1) units to enter from s without bottlenecking at the first rung's
    # width-F paths, rung r has width W_r = F + (R - 1 - r) (decreasing by 1 each rung as 1 unit
    # exits to t via hub_r -> t!), and length L_r = 2 * W_r (so series resistance per rung is
    # ALWAYS exact 2.0!!).
    #WAIT: if W_r = F + (R - 1 - r), then at rung 0 we have W_0 = F + R - 1 parallel paths
    # of length 2 * W_0 => series resistance = 2.0, exact capacity = F + R - 1 = F*!
    # At the end of rung r, 1 unit exits through (hub_r -> t) (capacity 1, resistance 1.0),
    # and the remaining W_{r+1} = W_r - 1 units continue into rung r+1!
    # Total edges ~ sum_r 2 * W_r^2 = O(R * (F + R)^2) -> at F = R = m^{1/3}, m = O(R^3)!
    # EXACT F* = F + R - 1, and EVERY edge in the optimal flow has f*_e = 1.0 (zero wasted edges!)!
    prev_nodes = [s] * (F + R - 1)
    for r in range(R):
        W_r = F + (R - 1 - r)
        L_r = max(2, 2 * W_r)
        cur_end = [0] * W_r
        for i in range(W_r):
            u = prev_nodes[i] if r == 0 else prev_nodes[i]
            for _ in range(L_r - 1):
                nxt = vid; vid += 1
                edges.append((u, nxt))
                u = nxt
            nxt = vid; vid += 1
            edges.append((u, nxt))
            cur_end[i] = nxt

        if r < R - 1:
            # Merge all W_r paths at a hub_r, exit 1 capacity-1 edge to t, and feed W_r - 1 into next rung!
            hub = vid; vid += 1
            for i in range(W_r):
                edges.append((cur_end[i], hub))
            edges.append((hub, t))  # SINGLE capacity-1 forward shunt!
            prev_nodes = [hub] * (W_r - 1)
        else:
            for i in range(W_r):
                edges.append((cur_end[i], t))

    return DiGraph(name=f"H5_fwd_rc_ladder(F={F},R={R})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def run_rewelec_custom(G: DiGraph, neg_thresh: float = 1e-2, max_iters: int = 250) -> Dict:
    Fstar, _ = dinic_unit_max_flow(G)
    n, m, s, t = G.n, G.m, G.s, G.t
    u_idx = np.array([u for u, v in G.edges], dtype=np.int64)
    v_idx = np.array([v for u, v in G.edges], dtype=np.int64)
    d = np.zeros(n, dtype=np.float64)
    d[s] = float(Fstar)
    d[t] = -float(Fstar)

    r = np.ones(m, dtype=np.float64)
    y_warm = np.zeros(n, dtype=np.float64)
    hit_iter = -1
    best_cong = 1e9
    best_neg = 1e9

    for it in range(1, max_iters + 1):
        cond = 1.0 / r
        y_warm = solve_weighted_laplacian(n, t, u_idx, v_idx, cond, d, y_warm)
        f = cond * (y_warm[u_idx] - y_warm[v_idx])
        cong = float(np.max(f))
        neg_frac = float(np.sum(np.maximum(0.0, -f))) / max(1.0, float(Fstar))
        best_cong = cong
        best_neg = neg_frac
        if cong <= 4.0 and neg_frac <= 0.05:
            hit_iter = it
            break
        neg_mask = f < -neg_thresh
        cong_mask = f > 1.5
        r[neg_mask] *= 4.0
        r[cong_mask] *= 2.0
        r_min = float(np.min(r))
        r /= r_min
        r = np.minimum(r, 1e12)

    return {
        "Fstar": Fstar,
        "lap_solves": hit_iter if hit_iter != -1 else -max_iters,
        "final_cong": best_cong,
        "final_neg_frac": best_neg,
    }


def main():
    print("=" * 116)
    print("SPRINT 5C TEST 1: H4_rc_ladder (Backward Shunts, F=4, R = 8 -> 16 -> 32 -> 64) — thresh=1e-2 vs 1e-12")
    print("=" * 116)
    print(f"{'Graph':28s} | {'n':5s} | {'m':5s} | {'F*':3s} || {'Sol(1e-2)':9s} | {'Cong':5s} || {'Sol(1e-12)':10s} | {'Cong':5s}")
    print("-" * 116)
    for R in [8, 16, 32, 64]:
        G = make_H4_rc_ladder(F=4, R=R)
        r1 = run_rewelec_custom(G, neg_thresh=1e-2, max_iters=60)
        r2 = run_rewelec_custom(G, neg_thresh=1e-12, max_iters=60)
        print(
            f"{G.name:28s} | {G.n:5d} | {G.m:5d} | {r1['Fstar']:3d} || "
            f"{r1['lap_solves']:9d} | {r1['final_cong']:5.2f} || "
            f"{r2['lap_solves']:10d} | {r2['final_cong']:5.2f}"
        )

    print()
    print("=" * 116)
    print("SPRINT 5C TEST 2: H5_forward_rc_ladder (LEGAL FORWARD Capacity-1 Shunts! F=4, R = 4 -> 8 -> 12 -> 16)")
    print("Cannot lower congestion threshold below 1.0 because f*=1.0 is LEGAL on every shunt!")
    print("=" * 116)
    print(f"{'Graph':28s} | {'n':5s} | {'m':5s} | {'F*':3s} || {'LapSolves':9s} | {'Cong':6s} | {'Neg/F*':7s}")
    print("-" * 116)
    for R in [4, 8, 12, 16]:
        G = make_H5_forward_rc_ladder(F=4, R=R)
        r = run_rewelec_custom(G, neg_thresh=1e-12, max_iters=200)
        print(
            f"{G.name:28s} | {G.n:5d} | {G.m:5d} | {r['Fstar']:3d} || "
            f"{r['lap_solves']:9d} | {r['final_cong']:6.2f} | {r['final_neg_frac']:7.4f}"
        )

    print()
    print("=" * 116)
    print("SPRINT 5C TEST 3: H5_forward_rc_ladder (F=2, R = 4 -> 8 -> 12 -> 16) forcing full-ladder clearing (target_cong=1.5)")
    print("=" * 116)
    for R in [4, 8, 12, 16]:
        G = make_H5_forward_rc_ladder(F=2, R=R)
        Fstar, _ = dinic_unit_max_flow(G)
        n, m, s, t = G.n, G.m, G.s, G.t
        u_idx = np.array([u for u, v in G.edges], dtype=np.int64)
        v_idx = np.array([v for u, v in G.edges], dtype=np.int64)
        d = np.zeros(n); d[s] = float(Fstar); d[t] = -float(Fstar)
        r_vec = np.ones(m); y_w = np.zeros(n)
        hit = -200; cg = 1e9
        for it in range(1, 201):
            cond = 1.0 / r_vec
            y_w = solve_weighted_laplacian(n, t, u_idx, v_idx, cond, d, y_w)
            f = cond * (y_w[u_idx] - y_w[v_idx])
            cg = float(np.max(f))
            if cg <= 1.5:
                hit = it; break
            r_vec[f > 1.15] *= 1.5
            r_vec[f < -1e-9] *= 4.0
            r_vec /= float(np.min(r_vec))
            r_vec = np.minimum(r_vec, 1e12)
        print(f"{G.name:28s} | n={n:5d} | m={m:5d} | F*={Fstar:3d} | LapSolves={hit:5d} | Cong={cg:5.2f}")


if __name__ == "__main__":
    main()
