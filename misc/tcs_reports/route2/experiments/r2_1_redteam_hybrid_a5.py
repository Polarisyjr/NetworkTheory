"""
Route 2 Stage R2-1 Sprint 3 Red-Team Specifically Targeting A5_Hybrid_W+DFS:
Tests TWO adversarial compound topologies:
  1. `Interleaved_Diam_Nemesis(W, R)`: Inside EVERY serial block r = 0..R-1, puts
     a mini Serial-Diamond (poisoning DFS pointers!) coupled to Block r's symmetric
     trap T_r + dilution amplifier fc_r (starving M4_BiDir!).
  2. `Scaled_Compound(W=D, R)`: Scaling W = D = 20 -> 40 -> 80 simultaneously with
     R = 4 -> 8 -> 16!
"""

from __future__ import annotations
from typing import List, Tuple
from benchmarks import DiGraph
from r2_1_sprint3_multipass_and_compound import (
    make_compound_diamond_then_nemesis,
    run_A5_hybrid_bidir_dfs,
    run_m4_iter_supdem,
    run_m4_multi_residual_waves,
    print_s3_header,
    print_s3_row,
)


def make_interleaved_diamond_nemesis(W: int, R: int, B: int = 8) -> Tuple[DiGraph, List[List[int]]]:
    """
    Every layer of the F-path grid in B3_sym_nemesis ALSO has Serial-Diamond cross edges
    (i -> (i+1) mod W) so DFS suffers Heavy-Prefix Pointer Poisoning INSIDE every block
    while M4_BiDir suffers symmetric in-degree dilution across all R serial blocks!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L = R * B
    grid = [[0] * W for _ in range(L)]
    for l in range(L):
        for i in range(W):
            grid[l][i] = vid; vid += 1
    for i in range(W):
        edges.append((s, grid[0][i]))
        edges.append((grid[L - 1][i], t))
    for l in range(L - 1):
        for i in range(W):
            edges.append((grid[l][i], grid[l + 1][i]))
            edges.append((grid[l][i], grid[l + 1][(i + 1) % W]))  # Diamond cross edge!

    trap_exits: List[List[int]] = [[] for _ in range(R)]
    for r in range(R):
        sl = r * B
        for _ in range(2):
            tc = [vid + k for k in range(L - sl - 1)]; vid += len(tc)
            for k in range(len(tc) - 1):
                edges.append((tc[k], tc[k + 1]))
            exit_eid = len(edges)
            edges.append((tc[-1], t))
            trap_exits[r].append(exit_eid)
            for i in range(W):
                edges.append((grid[sl][i], tc[0]))
        m_r = vid; vid += 1
        fc = [vid + b for b in range(B)]; vid += B
        for i in range(W):
            edges.append((grid[sl + 1][i], m_r))
        edges.append((m_r, fc[0]))
        for b in range(B - 1):
            edges.append((fc[b], fc[b + 1]))
        for b in range(3, B):
            l = sl + b
            for i in range(W):
                for _ in range(4):
                    tw = vid; vid += 1
                    edges.append((fc[b - 3], tw))
                    edges.append((tw, grid[l][i]))

    return DiGraph(name=f"Interleaved(W={W},R={R})", n=vid, s=s, t=t, edges=edges, is_dag=True), trap_exits


def main():
    print("=" * 116)
    print("RED-TEAM AGAINST A5_Hybrid_W+DFS: Interleaved Diamond+Nemesis (W=20, R=2->16 & Scaled W=20->60)")
    print("=" * 116)
    print_s3_header()
    for R in [2, 4, 8, 16]:
        G, te = make_interleaved_diamond_nemesis(W=20, R=R, B=8)
        print_s3_row(run_A5_hybrid_bidir_dfs(G, trap_exits=te))
        print_s3_row(run_m4_iter_supdem(G, J=1, trap_exits=te))
        print("-" * 116)

    print()
    print("SCALING BOTH W AND R SIMULTANEOUSLY ON Compound(W, D=2*W, R):")
    print_s3_header()
    for W, D, R in [(20, 40, 4), (40, 80, 8), (60, 120, 12)]:
        G, te = make_compound_diamond_then_nemesis(W=W, D=D, R=R, B=8)
        print_s3_row(run_A5_hybrid_bidir_dfs(G, trap_exits=te))
        print("-" * 116)


if __name__ == "__main__":
    main()
