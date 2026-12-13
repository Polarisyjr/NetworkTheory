"""
Route 2 Stage R2-1 Sprint 2 Red-Team Against M4_TopoWavefront_MWU:

Constructs `B3_serial_exp_leak(F, R, B)`:
  - F parallel true paths P_0..P_{F-1} of length L = R * B (R serial blocks of B hops).
  - In each block r = 0..R-1, at every hop b = 0..B-1, every path P_i has:
      * 1 true edge along P_i, AND
      * 1 leak edge into Block r's dedicated capacity-1 trap chain T_r -> t
        (padded to exact remaining length L - (r*B + b) so T_r is in the 2*D_p corridor!).
  - Prediction: Block 0 leaks (1 - 2^{-B}) of all flow into T_0, starving T_1..T_{R-1}
    to F * 2^{-B} << 1! So M4_Wave can kill ONLY ONE trap block T_r every ~log2(m) rounds,
    forcing Omega(R * log m) rounds = Omega(m * R * log m) total work!
"""

from __future__ import annotations
from typing import List, Tuple
from benchmarks import DiGraph, dinic_unit_max_flow
from r2_1_sprint2_wavefront_and_2dp import run_m4_topo_wavefront_mwu, run_m3b_budget_2dp
from r2_1_mtpo_diagnostics import run_mech3b_phase_blocking_mwu, print_header, print_row


def make_B3_serial_exp_leak(F: int, R: int, B: int = 12) -> DiGraph:
    """
    R serial exponential-leak blocks of length B across F parallel paths.
    Since F <= 64 and 2^12 = 4096 >> F, flow reaching Block r+1 while Block r is alive
    is <= F / 4096 << 1!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L = R * B

    # Grid of F parallel paths of length L
    grid = [[0] * F for _ in range(L)]
    for l in range(L):
        for i in range(F):
            grid[l][i] = vid; vid += 1
    for i in range(F):
        edges.append((s, grid[0][i]))
        edges.append((grid[L - 1][i], t))
    for l in range(L - 1):
        for i in range(F):
            edges.append((grid[l][i], grid[l + 1][i]))

    # R separate capacity-1 trap chains T_0 .. T_{R-1}
    for r in range(R):
        start_l = r * B
        # Trap chain T_r has nodes for layers start_l+1 .. L-1, then directly to t!
        # Wait: to keep total edges sparse O(F * R * B), each T_r has length L - start_l <= L,
        # total trap vertices = sum_{r=0}^{R-1} (L - r*B) = O(R^2 * B).
        # Keep R <= F so R^2 * B <= F * R * B = O(m_grid)!
        t_nodes = {}
        for l in range(start_l + 1, L):
            t_nodes[l] = vid; vid += 1
        for l in range(start_l + 1, L - 1):
            edges.append((t_nodes[l], t_nodes[l + 1]))
        # Final capacity-1 drain to t
        if L - 1 in t_nodes:
            edges.append((t_nodes[L - 1], t))
        else:
            # r = R-1, B=1 edge case
            pass
        # Leak edges from Block r (layers start_l .. start_l + B - 1) into T_r
        for b in range(B):
            l = start_l + b
            if l + 1 < L:
                for i in range(F):
                    edges.append((grid[l][i], t_nodes[l + 1]))

    return DiGraph(name=f"B3_serial_leak(F={F},R={R},B={B})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def main():
    print("=" * 124)
    print("NUCLEAR RED-TEAM AGAINST M4_Wave: B3_serial_exp_leak (R = 2 -> 4 -> 8 -> 16 blocks)")
    print("=" * 124)
    print_header()
    for R in [2, 4, 8, 16]:
        F = 20
        G = make_B3_serial_exp_leak(F=F, R=R, B=12)
        print_row(run_m4_topo_wavefront_mwu(G, alpha=2.0, max_rounds=500))
        print_row(run_mech3b_phase_blocking_mwu(G, alpha=2.0))
        print_row(run_m3b_budget_2dp(G, alpha=2.0, sort_edges=False))
        print("-" * 124)


if __name__ == "__main__":
    main()
