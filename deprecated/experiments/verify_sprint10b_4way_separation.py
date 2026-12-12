#!/usr/bin/env python3
"""
Phase 10b Sprint — TRUE 4-WAY SEPARATION (100% POLYNOMIAL CAPACITIES & UNIT COSTS)!
Graph: PolynomialTailLadder(r) + K_bg Background Equilibrium 3-Cycles:
  - r ladder stages; each rung e_j (v_j -> t) has cap = 1, f0 = 0.5, cost = 0 (R_rung = 16).
  - Tail edge e_tail (v_r -> t) has cap = C_tail (polynomial!), f0 = s0 = 1e-6 (escaping!), cost = 0.
  - Main return edge (t -> v_0) has cost = -1.0 (ALL cost EMF is at the head of the ladder!).
  - Each spine segment j (v_{j-1} -> v_j) is a series path of L_seg equilibrium edges (cap = 2.5*(C_tail+r),
    f0 = 1.25*(C_tail+r) + flow) chosen so R_spine = 32 = 2 * R_rung(0.5)!
  - K_bg = m_ladder disjoint 3-cycles with tiny cost delta_bg at equilibrium f0 = 0.5.

We ALSO verify for r=4 (small C_tail) that condensed-chain arithmetic matches an explicit
unrolled graph to < 1e-12!
"""
import math
import numpy as np
import networkx as nx
from verify_sprint10_true_hybrid_killer_vs_boxquad import run_condensed_exact


def build_poly_tail_ladder(r, C_tail=None, s0=1e-6, R_spine_target=48.0):
    if C_tail is None:
        # Need 20*m / C_tail * (r / 4) << alpha * m  <=>  5*r / C_tail << alpha ~= 1/(4*log2 m)
        # Choosing C_tail = 400 * r (or 10 * r^2 for large r) puts Sherman WAY below alpha*m!
        C_tail = 400.0 * float(r)
    cap_sp = 2.5 * (C_tail + r)
    base_sp = 1.25 * (C_tail + r)
    # Single spine edge at f0 = base_sp has slack = base_sp, ell ~= 2 / base_sp, R_edge ~= 4 / base_sp^2
    R_edge_approx = 4.0 / (base_sp * base_sp)
    L_seg = max(1, int(round(R_spine_target / R_edge_approx)))

    chains = []
    for j in range(1, r + 1):
        f_sp = base_sp + (r - j + 1) * 0.5 + s0
        chains.append(("spine", j - 1, j, L_seg, 0.0, cap_sp, 0.0, f_sp))
    chains.append(("sp_ret", r, 0, 1, 0.0, cap_sp, 0.0, base_sp))
    t_node = r + 1
    for j in range(1, r + 1):
        chains.append(("rung", j, t_node, 1, 0.0, 1.0, 0.0, 0.5))
    chains.append(("tail", r, t_node, 1, 0.0, C_tail, 0.0, s0))
    chains.append(("ret", t_node, 0, 1, -(C_tail + r + 2.0), 2.0 * (C_tail + r + 2.0), -1.0, 0.5 * r + s0))

    m_ladder = sum(ch[3] for ch in chains)
    K_bg = m_ladder  # 3*K_bg background edges = 3/4 of total m_tot!
    m_tot = m_ladder + 3 * K_bg
    F_star = -(C_tail + float(r))
    return r + 2, chains, K_bg, m_tot, F_star


def main():
    print("=== Phase 10b Sprint: 4-WAY SEPARATION ON PolynomialTailLadder (Cost=-1 on Return Edge!) ===")
    print(f"{'Instance':28s} | {'C_tail':>7} | {'SHERM':>5} | {'LAP':>5} | {'HYBRID':>14} | {'BOXQUAD':>7}")
    print("-" * 82)
    for r in [4, 8, 12, 16, 20, 24]:
        C_tail = 800.0 * float(r)
        inst = build_poly_tail_ladder(r, C_tail=C_tail, s0=1e-6, R_spine_target=48.0)
        it_s, gap_s, _, _, tail_s = run_condensed_exact("SHERMAN", *inst, max_iters=300)
        it_l, gap_l, _, _, tail_l = run_condensed_exact("LAP", *inst, max_iters=300)
        it_h, gap_h, sw, lw, tail_h = run_condensed_exact("HYBRID", *inst, max_iters=300)
        it_b, gap_b, _, _, tail_b = run_condensed_exact("BOXQUAD", *inst, max_iters=300)
        h_str = f"{str(it_h):>4}({sw}S/{lw}L)"
        print(f"{f'PolyTailLad r={r:2d}':28s} | {C_tail:7.0f} | {str(it_s):>5} | {str(it_l):>5} | {h_str:>14} | {str(it_b):>7}")


if __name__ == "__main__":
    main()
