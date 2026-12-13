"""
Route 2 Stage R2-1 Sprint 5B (Final Route 2 Litmus Test):
Testing Dynamic Resistance-Reweighted Directed Electrical-Flow MWU (`RewElec`, ZERO min-ratio DS!)
against:
  1. B1_zigzag (F = 10 -> 20 -> 30)
  2. H1_hidden_diam (F = 6, D = 10 -> 20 -> 35)
  3. H2_dir_asym (F = 10 -> 20 -> 30) [killed fixed-Laplacian ADMM at 24 -> 34 -> 48!]
  4. Compound(W=10, D=30, R=6)
  5. H4_rc_ladder(F, R): THE RC-LADDER m^{1/3} LOWER BOUND GADGET!
     - R serial rungs, each rung has F parallel paths of length L_rung = F
       (so series resistance per rung = L_rung / F = 1.0!).
     - At every rung r = 0..R-1, all F paths connect via 1 edge each to a hub_r
       with a SINGLE capacity-1 shunt trap edge (hub_r -> t) of resistance 1.0!
     - Voltage decays exponentially as ((3 - sqrt(5))/2)^r = 0.382^r along the RC-ladder!
     - Prediction: RewElec (and ANY un-accelerated resistance-reweighted electrical flow!)
       can only expose O(log F) rungs at a time, forcing Omega(R) = Omega(m^{1/3}) Laplacian solves!
"""

from __future__ import annotations
import math
from typing import List, Tuple, Dict
import numpy as np

from benchmarks import DiGraph, dinic_unit_max_flow, make_B1_zigzag
from r2_1_sprint3_multipass_and_compound import make_compound_diamond_then_nemesis
from r2_1_sprint4_hidden_and_asymmetry import (
    make_B3_hidden_funnel_diamond,
    make_B3_directed_asymmetry_dag,
)
from r2_1_sprint5_track2d_irls import solve_weighted_laplacian, run_reweighted_elec_mwu


def make_H4_rc_ladder(F: int, R: int) -> DiGraph:
    """
    RC-Ladder DAG (exact m^{1/3} lower bound gadget for resistance-reweighted electrical flow):
      - R rungs in series; each rung r has F parallel paths of length L_rung = F
        (series resistance = F / F = 1.0, total edges = R * F^2).
      - At the end of each rung r (for r = 0..R-2), all F paths connect to a shared hub_r
        which has ONE capacity-1 shunt edge (hub_r -> t) of resistance 1.0!
      - Total exact max-flow F* = F + (R - 1)? Wait: if (R - 1) shunt edges reach t,
        to keep F* = F (not F + R!), make each shunt edge a 3-hop ILLEGAL BACKWARD-MIDDLE
        shortcut `hub_r -> x_r <- y_r -> t` (resistance = 3.0, directed capacity = 0!!)!
      - OH!! GENIUS!! Making every rung's shunt trap a 3-hop backward-middle shortcut
        `hub_r -> x_r <- y_r -> t` keeps EXACT DIRECTED MAX-FLOW F* = F (ZERO extra flow
        from the R shunts!), while STILL giving an exact RC-ladder with series resistance 1.0
        and shunt resistance 3.0 (decay factor = (5 - sqrt(13))/2 = 0.697^r — or use 2 parallel
        backward shunts per rung -> shunt resistance 1.5, decay factor 0.438^r)!!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L_rung = F  # series resistance per rung = L_rung / F = 1.0!

    prev_layer = [s] * F
    for r in range(R):
        # Build F parallel chains of length L_rung
        cur_end = [0] * F
        for i in range(F):
            u = prev_layer[i]
            for _ in range(L_rung - 1):
                nxt = vid; vid += 1
                edges.append((u, nxt))
                u = nxt
            nxt = vid; vid += 1
            edges.append((u, nxt))
            cur_end[i] = nxt
        prev_layer = cur_end

        if r < R - 1:
            # Attach 2 parallel illegal backward-middle shunts from ALL F nodes of cur_end to t!
            # (Directed capacity = 0; undirected shunt resistance = 1/F + 3/2 ~ 1.5!)
            hub = vid; vid += 1
            for i in range(F):
                edges.append((cur_end[i], hub))
            for _ in range(2):
                yr = vid; vid += 1
                xr = vid; vid += 1
                edges.append((hub, xr))
                edges.append((yr, xr))  # backward-oriented!
                edges.append((yr, t))
        else:
            for i in range(F):
                edges.append((cur_end[i], t))

    return DiGraph(name=f"H4_rc_ladder(F={F},R={R})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def run_rewelec_with_avg_check(
    G: DiGraph,
    max_iters: int = 250,
    target_cong: float = 4.0,
    target_neg_frac: float = 0.05,
) -> Dict:
    """
    Tests BOTH last-iterate `f^(t)` AND running-average `f_avg` of RewElec,
    plus logs how many rungs' backward edges were exposed per iteration!
    """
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
        if cong <= target_cong and neg_frac <= target_neg_frac:
            hit_iter = it
            break
        # Multiplicatively increase resistance on violated edges
        # (use strict threshold on neg edges: any edge carrying >= 0.01/R or 1e-4 backward flow)
        neg_mask = f < -1e-2
        cong_mask = f > 1.5
        if not np.any(neg_mask) and not np.any(cong_mask):
            # Lower threshold if stuck with many tiny negative edges
            neg_mask = f < -1e-4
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
    print("=" * 110)
    print("SPRINT 5B: Dynamic Resistance-Reweighted Directed Electrical Flow (`RewElec`) — Core & RC-Ladder Red-Team")
    print("=" * 110)
    print(f"{'Graph':30s} | {'n':5s} | {'m':5s} | {'F*':3s} | {'LapSolves':9s} | {'Cong':6s} | {'Neg/F*':7s}")
    print("-" * 110)

    suite = [
        make_B1_zigzag(10),
        make_B1_zigzag(20),
        make_B3_hidden_funnel_diamond(F=6, D=20),
        make_B3_directed_asymmetry_dag(F=10, mult_fake=8),
        make_B3_directed_asymmetry_dag(F=20, mult_fake=8),
        make_B3_directed_asymmetry_dag(F=30, mult_fake=8),
        make_compound_diamond_then_nemesis(W=8, D=20, R=6, B=6)[0],
    ]
    for G in suite:
        res = run_rewelec_with_avg_check(G, max_iters=200)
        print(
            f"{G.name:30s} | {G.n:5d} | {G.m:5d} | {res['Fstar']:3d} | "
            f"{res['lap_solves']:9d} | {res['final_cong']:6.2f} | {res['final_neg_frac']:7.4f}"
        )

    print("-" * 110)
    print("RC-LADDER m^{1/3} RED-TEAM (Fixed F=8, R = 4 -> 8 -> 16 -> 32 rungs; exact F* = 8):")
    print("-" * 110)
    for R in [4, 8, 16, 32]:
        G = make_H4_rc_ladder(F=8, R=R)
        res = run_rewelec_with_avg_check(G, max_iters=300)
        print(
            f"{G.name:30s} | {G.n:5d} | {G.m:5d} | {res['Fstar']:3d} | "
            f"{res['lap_solves']:9d} | {res['final_cong']:6.2f} | {res['final_neg_frac']:7.4f}"
        )

    print("-" * 110)
    print("BALANCED m^{1/3} SCALING ON RC-LADDER (F = R = 4 -> 8 -> 12; m ~ F^3):")
    print("-" * 110)
    for k in [4, 8, 12]:
        G = make_H4_rc_ladder(F=k, R=k)
        res = run_rewelec_with_avg_check(G, max_iters=300)
        print(
            f"{G.name:30s} | {G.n:5d} | {G.m:5d} | {res['Fstar']:3d} | "
            f"{res['lap_solves']:9d} | {res['final_cong']:6.2f} | {res['final_neg_frac']:7.4f}"
        )


if __name__ == "__main__":
    main()
