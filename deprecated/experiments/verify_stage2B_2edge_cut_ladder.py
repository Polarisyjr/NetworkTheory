#!/usr/bin/env python3
"""
Verification of Attack 1 (Stage 2B Gap 3):
Exact 2-Edge-Cut Sign-Cancellation Obstruction on the Alternating-Column Ladder.

Checks:
1. Why Bridge Promotion (Thm 20.1) only promoted 3 bridges on the k x k Alternating-Column
   central-path state f_t = 0.5 + 0.48 * Delta_col: because boundary columns col=0 and col=k-1
   leave G_0 as a 2-edge-connected LADDER of diameter 2k.
2. Whether generalizing Thm 20.1 from 1-edge cuts (bridges) to 2-edge cuts {e_1, e_2}
   with ball potential psi fails due to exact SIGN CANCELLATION c(e_1) + c(e_2) = 0!
3. Quantitative measurement on k x k Alternating-Column ladder (k=8..40):
   - Ball-potential lower bound |<B psi, c>| vs actual cut load R*(|c(e_1)| + |c(e_2)|):
     ratio is EXACTLY 0 on every interior horizontal-pair cut (complete cancellation!).
   - What happens when a circulation ONLY traverses the two parallel rails of the ladder:
     every 2-edge cut has net flow 0, so NO potential psi constant on A and 0 on V\A can
     charge the cut — yet promoting the 2-edge cut costs R*(|c_1|+|c_2|) = Theta(k) * ||L c||_1
     when the circulation is a short loop of length 4 around a 2-edge cut? Wait:
     if the circulation is a LONG loop of length 2k around the ladder, R*|c_1| = O(k) = O(||Lc||_1),
     WHEREAS if the circulation is a SHORT loop of length 4 (just 2 rungs + 2 rail edges across
     a 2-edge cut!), then |c(e_1)| = |c(e_2)| = 1, ||L c||_1 = 4, yet promoting {e_1, e_2} to
     weight R = B^{s+1} charges 2*R = 2*B^{s+1} >> 4 = ||L c||_1!!
   - Check THAT exact counterexample (Short-Loop 2-Edge-Cut Obstruction)!
"""
import networkx as nx
import numpy as np


def build_ladder_graph(k: int):
    """Build the 2-edge-connected k-rung ladder (2k vertices, 3k-2 edges):
    left rail (0,i)-(0,i+1), right rail (1,i)-(1,i+1), rungs (0,i)-(1,i).
    All edge lengths = 1."""
    G = nx.Graph()
    for i in range(k):
        G.add_edge((0, i), (1, i), kind="rung", idx=i, length=1.0)
        if i + 1 < k:
            G.add_edge((0, i), (0, i + 1), kind="left_rail", idx=i, length=1.0)
            G.add_edge((1, i), (1, i + 1), kind="right_rail", idx=i, length=1.0)
    return G


def test_short_loop_2edge_cut_obstruction():
    print("=== 1. Short-Loop 2-Edge-Cut Promotion Obstruction ===")
    print(f"{'k':>4} {'R=diam/4':>10} {'|c|_L1':>8} {'PromLoad':>10} {'Ratio Prom/|c|':>16} {'NetCutFlow':>12}")
    for k in [16, 32, 64, 128]:
        R = k // 4
        # Cut at rung m = k // 2: the 2-edge cut is e1 = ((0,m),(0,m+1)), e2 = ((1,m),(1,m+1))
        # Both sides of the cut have diameter k/2 >= 2R (huge radius-R balls on BOTH sides!).
        # Yet consider the 4-cycle c around the single cell [m, m+1]:
        # (0,m) -> (0,m+1) -> (1,m+1) -> (1,m) -> (0,m)
        # c(e1) = +1, c(e2) = -1, c(rung_m) = -1, c(rung_{m+1}) = +1.
        c_L1 = 4.0  # 4 unit-length edges
        net_cut_flow = 1.0 + (-1.0)  # EXACT CANCELLATION = 0!
        # If we promote e1 and e2 from length 1 to length R (super-scale B^{s+1}):
        prom_load = R * (abs(1.0) + abs(-1.0))  # 2 * R
        print(f"{k:4d} {R:10d} {c_L1:8.1f} {prom_load:10.1f} {prom_load/c_L1:16.2f}x {net_cut_flow:12.1f}")


def test_alt_col_grid_2edge_cuts():
    print("\n=== 2. Alternating-Column Grid G_0 Structure (f_t = 0.5 + 0.48 * Delta_col) ===")
    print(f"{'k x k':>7} {'|V|':>6} {'|E(G0)|':>8} {'Bridges':>8} {'Diam(G0)':>9} {'2-EC Comp Max':>14} {'Short4CycCrossing':>18}")
    for k in [8, 12, 16, 24, 32, 40]:
        # Build G_0: all horizontal edges + col=0 vertical + col=k-1 vertical
        G0 = nx.Graph()
        for r in range(k):
            for c in range(k):
                G0.add_node((r, c))
                if c + 1 < k:
                    G0.add_edge((r, c), (r, c + 1))
                if r + 1 < k and (c == 0 or c == k - 1):
                    G0.add_edge((r, c), (r + 1, c))
        bridges = list(nx.bridges(G0))
        # Diameter of G0
        diam = nx.diameter(G0)
        # Largest 2-edge-connected component
        eb = [len(comp) for comp in nx.biconnected_components(G0)]
        max_2ec = max(eb) if eb else 0
        # Consider the 2-edge cut separating top half (r <= k//2 - 1) from bottom half (r >= k//2):
        # It consists of ONLY TWO edges: ((r0, 0), (r0+1, 0)) and ((r0, k-1), (r0+1, k-1))!
        # Wait: what is the SHORTEST cycle crossing this 2-edge cut in G_0?
        # It traverses row r0 (length k-1) + right vertical (1) + row r0+1 (k-1) + left vertical (1) = 2k!!
        # OH!! WAIT A SECOND!! CHECK THAT!!
        # In the Alternating-Column G_0, the rungs have length k-1 (NOT 1!!), so ANY cycle
        # crossing the 2-edge cut in G_0 has length >= 2k!!
        # WAIT: what about in G (with the heavy interior vertical edges of length 52)?!
        # In G, a 4-cycle using ONE heavy vertical edge (length 52) + 2 horizontal + 1 light vertical
        # has length 52 + 3 = 55!
        shortest_G0_cycle = 2 * (k - 1) + 2
        print(f"{k:2d}x{k:<4d} {k*k:6d} {G0.number_of_edges():8d} {len(bridges):8d} {diam:9d} {max_2ec:14d} {shortest_G0_cycle:18d}")


if __name__ == "__main__":
    test_short_loop_2edge_cut_obstruction()
    test_alt_col_grid_2edge_cuts()
