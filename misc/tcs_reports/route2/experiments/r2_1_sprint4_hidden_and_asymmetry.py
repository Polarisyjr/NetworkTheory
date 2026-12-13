"""
Route 2 Stage R2-1 Sprint 4B: Eliminating the Trivial-Cut Artifact & Red-Teaming
BOTH Height-Bounded Push-Relabel (Track 2B) AND Laplacian-Preconditioned ADMM (Track 2D)!

Constructs TWO 100% valid sparse unit-capacity DAG families with NO trivial cut at s or t
(deg(s) >= 8 * F*, deg(t) >= 8 * F*):

1. `B3_hidden_funnel_diamond(F, D)`:
   Wide entrance (8*F parallel paths of length D/2 funneling into a hidden width-F
   Serial-Diamond of depth D, then fanning out to 8*F exit paths to t!).
   - Trivial cuts {s} and V\{t} have capacity 8*F >> 2*F*!
   - Tests whether Push-Relabel blows up bouncing 7*F excess back across depth D,
     AND whether PDHG hits the Omega(D) light-cone barrier!

2. `B3_directed_asymmetry_dag(F, M_fake)`:
   - F true directed s->t paths of length L = 4*F (max-flow = F, undirected resistance = 4).
   - M_fake = 8*F parallel 3-hop UNDIRECTED shortcuts `s -> x_j <- y_j -> t`
     (100% VALID DAG in topo order s, y_j, true_paths, x_j, t! Zero directed cycles!).
   - Trivial cuts {s} and V\{t} have capacity 9*F >> 2*F*!
   - Undirected electrical flow sees resistance 3/(8*F) on the fake shortcuts vs 4 on
     the true paths (ratio Theta(F) = Theta(sqrt(n))!), testing whether
     Laplacian-Preconditioned ADMM blows up to Omega(F) Laplacian solves!
"""

from __future__ import annotations
import math
from typing import List, Tuple
from benchmarks import DiGraph, dinic_unit_max_flow
from r2_1_sprint4_track2b_and_2d import (
    run_directed_cut_matching_audit,
    run_track2d_unprecond_pdhg,
    run_track2d_laplacian_admm,
)


def make_B3_hidden_funnel_diamond(F: int, D: int) -> DiGraph:
    """
    Wide entrance (4*F) -> depth-D Serial-Diamond of width 4*F -> HIDDEN bottleneck
    layer of width F -> depth-D Serial-Diamond of width 4*F -> wide exit (4*F).
    Exact F* = F, deg(s) = 4*F, deg(t) = 4*F, shortest hop length = 2*D + 2!
    """
    W_wide = 4 * F
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []

    # First half: D layers of width W_wide
    L1 = [[0] * W_wide for _ in range(D)]
    for l in range(D):
        for i in range(W_wide):
            L1[l][i] = vid; vid += 1
    for i in range(W_wide):
        edges.append((s, L1[0][i]))
    for l in range(D - 1):
        for i in range(W_wide):
            edges.append((L1[l][i], L1[l + 1][i]))
            edges.append((L1[l][i], L1[l + 1][(i + 1) % W_wide]))

    # Hidden bottleneck layer: F nodes (each fed by 4 nodes from L1[D-1], feeding 4 nodes of L2[0])
    # Wait: to keep exact edge-capacity min-cut = F (not 4*F!), split each bottleneck node into
    # (b_in[k] -> b_out[k]) with a SINGLE unit-capacity edge!
    b_in = [vid + k for k in range(F)]; vid += F
    b_out = [vid + k for k in range(F)]; vid += F
    for k in range(F):
        edges.append((b_in[k], b_out[k]))
        for j in range(4):
            edges.append((L1[D - 1][4 * k + j], b_in[k]))

    # Second half: D layers of width W_wide
    L2 = [[0] * W_wide for _ in range(D)]
    for l in range(D):
        for i in range(W_wide):
            L2[l][i] = vid; vid += 1
    for k in range(F):
        for j in range(4):
            edges.append((b_out[k], L2[0][4 * k + j]))
    for l in range(D - 1):
        for i in range(W_wide):
            edges.append((L2[l][i], L2[l + 1][i]))
            edges.append((L2[l][i], L2[l + 1][(i + 1) % W_wide]))
    for i in range(W_wide):
        edges.append((L2[D - 1][i], t))

    return DiGraph(name=f"H1_hidden_diam(F={F},D={D})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def make_B3_directed_asymmetry_dag(F: int, mult_fake: int = 8) -> DiGraph:
    """
    100% valid sparse DAG with F true s->t paths of length 4*F + M_fake = mult_fake*F
    illegal 3-hop undirected shortcuts `s -> x_j <- y_j -> t`!
    Exact directed F* = F, deg(s) = (1 + mult_fake)*F, deg(t) = (1 + mult_fake)*F.
    Undirected electrical flow sees resistance ~ 3/(mult_fake*F) on fake shortcuts vs 4 on true paths!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L = 4 * F

    # F true directed s -> t paths of length L
    for i in range(F):
        prev = s
        for _ in range(L - 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, t))

    # M_fake = mult_fake * F parallel 3-hop backward-middle gadgets: s -> x_j, y_j -> x_j, y_j -> t
    # Topological order: s, all y_j, true paths, all x_j, t => strictly acyclic!
    M_fake = mult_fake * F
    for _ in range(M_fake):
        y_j = vid; vid += 1
        x_j = vid; vid += 1
        edges.append((s, x_j))
        edges.append((y_j, x_j))  # oriented y_j -> x_j (blocks s -> x_j -> y_j -> t!)
        edges.append((y_j, t))

    return DiGraph(name=f"H2_dir_asym(F={F},fake={M_fake})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def main():
    suite = [
        make_B3_hidden_funnel_diamond(F=10, D=20),
        make_B3_hidden_funnel_diamond(F=10, D=40),
        make_B3_hidden_funnel_diamond(F=10, D=80),
        make_B3_directed_asymmetry_dag(F=10, mult_fake=8),
        make_B3_directed_asymmetry_dag(F=20, mult_fake=8),
        make_B3_directed_asymmetry_dag(F=40, mult_fake=8),
    ]

    print("=" * 124)
    print("SPRINT 4B TEST 1 (TRACK 2B): Push-Relabel Audit on Hidden-Bottleneck & Directed-Asymmetry DAGs")
    print("=" * 124)
    print(
        f"{'Graph':32s} | {'m':6s} | {'F*':3s} | {'L_hop':5s} | "
        f"{'H_plog':6s} | {'Fl_pl':5s} | {'Cut_pl':6s} | {'Sc/m_pl':7s} || "
        f"{'H_full':6s} | {'Fl_fl':5s} | {'Cut_fl':6s} | {'Sc/m_fl':7s} | {'Relab':7s}"
    )
    print("-" * 124)
    for G in suite:
        r = run_directed_cut_matching_audit(G)
        print(
            f"{G.name:32s} | {G.m:6d} | {r['Fstar']:3d} | {r['L_hop']:5d} | "
            f"{r['H_polylog']:6d} | {r['poly_flow']:5d} | {r['poly_cut']:6d} | {r['poly_scan_m']:7.2f} || "
            f"{r['full_H']:6d} | {r['full_flow']:5d} | {r['full_cut']:6d} | {r['full_scan_m']:7.2f} | {r['full_relabels']:7d}"
        )

    print()
    print("=" * 124)
    print("SPRINT 4B TEST 2 (TRACK 2D): Unpreconditioned PDHG vs. Laplacian-Preconditioned ADMM (NO Trivial Cuts!)")
    print("=" * 124)
    print(
        f"{'Graph':32s} | {'m':6s} | {'F*':3s} || "
        f"{'PDHG_2xIt':9s} | {'PDHG_Cut':8s} || "
        f"{'ADMM_FeasIt':11s} | {'ADMM_2xCut':10s} | {'ADMM_Cut':8s} | {'z_res':7s} | {'neg/F*':7s}"
    )
    print("-" * 124)
    for G in suite:
        p = run_track2d_unprecond_pdhg(G, max_iters=600, target_ratio=2.0)
        a = run_track2d_laplacian_admm(G, max_iters=300)
        print(
            f"{G.name:32s} | {G.m:6d} | {p['Fstar']:3d} || "
            f"{p['hit_2x_iter']:9d} | {p['best_cut']:8d} || "
            f"{a['hit_feas_iter']:11d} | {a['hit_cut2x_iter']:10d} | {a['best_cut']:8d} | "
            f"{a['final_z_resid']:7.3f} | {a['final_neg_frac']:7.3f}"
        )


if __name__ == "__main__":
    main()
