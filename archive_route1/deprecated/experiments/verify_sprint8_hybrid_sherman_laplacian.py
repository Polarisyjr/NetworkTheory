#!/usr/bin/env python3
"""
Phase 8 Sprint — Testing the ZERO-DYNAMIC-TREE Hybrid(Sherman L_inf-Box, Weighted Laplacian L2-Flow)
Algorithm against EVERY known hard graph — including the brand-new 'Madry-Inside-EqOscillation'
adversarial attempt designed to attack BOTH Sherman and Weighted Laplacian simultaneously!

At each outer iteration (BOTH steps are O(m polylog n) static solvers, ZERO dynamic trees!):
  - Candidate 1 (Sherman L_inf-Box): 0.6-approx solution to max_{||L_t x||_inf <= 1, B^T x = 0} <-g_t, x>
  - Candidate 2 (Weighted Laplacian L2-Flow): exact weighted Hodge projection
        y_2 = P_{L_t}(L_t^{-1}(-g_t)),  c_2 = L_t^{-1} y_2
    guaranteed ALWAYS to satisfy ||y_2||_inf > alpha and normalized max-edge step in [1/8, 1/4]!
  - Pick whichever gives larger strict trust-region (||L_t Delta||_inf <= 0.25) potential drop!
"""
import math
import numpy as np
import networkx as nx
from verify_sprint4_adversarial_batch_ipm import solve_imperfect_approx_circ
from verify_sprint5_phase1_directed_maxflow import (
    make_hard_bipartite_matching,
    make_directed_grid_maxflow_phase1,
    build_phase1_directed_flow_instance,
)


def weighted_laplacian_projection(n, edges, neg_g, ell):
    """
    Exact weighted Hodge projection y_2 = P_L(L^{-1} neg_g), c_2 = L^{-1} y_2:
    Solve (B^T L^{-2} B) phi = B^T L^{-2} neg_g, then c_2 = L^{-2}(neg_g - B phi), y_2 = L c_2.
    (In theory O(m log n) via Spielman-Teng / KMP Laplacian solver.)
    """
    m = len(edges)
    w = 1.0 / (ell * ell)
    # Build grounded Laplacian (ground vertex 0: phi[0] = 0)
    Lap = np.zeros((n - 1, n - 1), dtype=float)
    rhs = np.zeros(n - 1, dtype=float)
    for eid, (u, v) in enumerate(edges):
        we = w[eid]
        # (B phi)_e = phi[v] - phi[u]; (B^T f)_v = inflow - outflow
        if u > 0:
            Lap[u - 1, u - 1] += we
            rhs[u - 1] -= we * neg_g[eid]
        if v > 0:
            Lap[v - 1, v - 1] += we
            rhs[v - 1] += we * neg_g[eid]
        if u > 0 and v > 0:
            Lap[u - 1, v - 1] -= we
            Lap[v - 1, u - 1] -= we
    # Add tiny ridge 1e-18*diag for numerical stability at extreme weights
    diag_max = max(float(np.max(np.diag(Lap))), 1.0)
    phi_red = np.linalg.solve(Lap + 1e-15 * diag_max * np.eye(n - 1), rhs)
    phi = np.zeros(n, dtype=float)
    phi[1:] = phi_red
    c_2 = np.zeros(m, dtype=float)
    for eid, (u, v) in enumerate(edges):
        c_2[eid] = w[eid] * (neg_g[eid] - (phi[v] - phi[u]))
    y_2 = ell * c_2
    return c_2, y_2


def run_hybrid_strict(name, n, edges, c, f_init, lo, hi, F_star, max_iters=400):
    rng = np.random.default_rng(2026)
    m = len(edges)
    alpha = 1.0 / (4.0 * math.log2(max(m, 4)))
    f = f_init.copy()

    def b_grad(fv):
        sp = np.clip(hi - fv, 1e-15, 1e15)
        sm = np.clip(fv - lo, 1e-15, 1e15)
        return alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))

    def b_len(fv):
        sp = np.clip(hi - fv, 1e-15, 1e15)
        sm = np.clip(fv - lo, 1e-15, 1e15)
        return sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)

    def potential(fv):
        gap = float(np.dot(c, fv)) - F_star
        if gap <= 1e-15 or np.any(fv <= lo + 1e-15) or np.any(fv >= hi - 1e-15):
            return float("inf")
        return 20.0 * m * math.log(gap) + float(np.sum((hi - fv) ** (-alpha) + (fv - lo) ** (-alpha)))

    init_gap = float(np.dot(c, f)) - F_star
    solved = None
    sherm_wins = 0
    lap_wins = 0
    min_y2_inf_over_a = float("inf")

    for it in range(1, max_iters + 1):
        gap = float(np.dot(c, f)) - F_star
        if gap < max(0.05, 1e-4 * init_gap if init_gap < 500.0 else 0.0):
            solved = it - 1
            break
        g_t = (20.0 * m / gap) * c + b_grad(f)
        ell_t = b_len(f)

        # Candidate 1: 0.6-approx Sherman L_inf-Box
        c_1, _ = solve_imperfect_approx_circ(n, edges, -g_t, ell_t, rng, target_frac=0.6)
        # Candidate 2: Exact Weighted Laplacian L2-Flow (normalized to ||L c_2||_inf <= 1)
        c_2_raw, y_2 = weighted_laplacian_projection(n, edges, -g_t, ell_t)
        y2_inf = float(np.max(np.abs(y_2)))
        min_y2_inf_over_a = min(min_y2_inf_over_a, y2_inf / alpha)
        c_2 = c_2_raw / max(y2_inf, 1e-15)

        pot0 = potential(f)
        best_p = pot0
        best_df = None
        winner = None
        for tag, cand in [("S", c_1), ("L", c_2)]:
            cdot = float(np.dot(c, cand))
            eta_cap = 0.25 if cdot >= -1e-15 else min(0.25, 0.5 * gap / (-cdot))
            eta = eta_cap
            for _ in range(15):
                p = potential(f + eta * cand)
                if p < best_p:
                    best_p = p
                    best_df = eta * cand
                    winner = tag
                eta *= 0.5
        if winner is None:
            break
        if winner == "S":
            sherm_wins += 1
        else:
            lap_wins += 1
        f = f + best_df

    gap = float(np.dot(c, f)) - F_star
    print(f"{name:22s} | m={m:4d} | it(HYBRID<=0.25)={str(solved):>4} | "
          f"Sherm={sherm_wins:3d} Lap={lap_wins:3d} | min(||y2||_inf/a)={min_y2_inf_over_a:6.2f} | gap={gap:.2e}")
    assert solved is not None, f"Hybrid failed to solve {name} (gap={gap:.2e})"
    assert min_y2_inf_over_a >= 0.99, f"Violated ||y_2||_inf > alpha theorem: {min_y2_inf_over_a}"


def make_madry_inside_eq_oscillation(r_layers, K_bg):
    """
    Adversarial Hybrid Killer Attempt:
      - Subgraph A: Mini-Madry bottleneck chain (r_layers layers, r_layers parallel 2-hop paths per layer),
        with return edge cap r_layers, cost -1e6, pinned at WRONG wall f_ret = 1e-4 (escaping!)
      - Subgraph B: K_bg disjoint 3-cycles of cost 1 sitting at EXACT barrier equilibrium!
    """
    # Subgraph A nodes: 0..r_layers + midpoints
    nA = (r_layers + 1) + r_layers * r_layers
    edges = []; lo = []; hi = []; c = []; f0 = []
    mid = r_layers + 1
    for j in range(r_layers):
        for p in range(r_layers):
            fval = 0.999 if p == 0 else 0.001
            edges.append((j, mid)); lo.append(0.0); hi.append(1.0); c.append(0.0); f0.append(fval)
            edges.append((mid, j + 1)); lo.append(0.0); hi.append(1.0); c.append(0.0); f0.append(fval)
            mid += 1
    tot0 = 0.999 + (r_layers - 1) * 0.001
    edges.append((r_layers, 0)); lo.append(0.0); hi.append(float(r_layers)); c.append(-1e5); f0.append(tot0)
    # Estimate initial gap to put K_bg background cycles right at barrier equilibrium!
    m_tot = len(edges) + 3 * K_bg
    alpha = 1.0 / (4.0 * math.log2(max(m_tot, 4)))
    F_star_A = -(float(r_layers) - 1e-4) * 1e5
    gap_est = (-1e5 * tot0 - F_star_A) + K_bg * 0.5
    a_t0 = 20.0 * m_tot / max(gap_est, 1.0)
    lo_b, hi_b = 0.01, 0.5
    for _ in range(50):
        mm = 0.5 * (lo_b + hi_b)
        if 3.0 * alpha * ((1.0 - mm)**(-1 - alpha) - mm**(-1 - alpha)) + a_t0 > 0:
            hi_b = mm
        else:
            lo_b = mm
    fb_eq = 0.5 * (lo_b + hi_b)
    # Add K_bg disjoint 3-cycles at equilibrium fb_eq!
    for i in range(K_bg):
        a = nA + 3 * i; b = a + 1; d = a + 2
        edges.extend([(a, b), (b, d), (d, a)])
        lo.extend([0.0, 0.0, 0.0]); hi.extend([1.0, 1.0, 1.0])
        c.extend([1.0, 0.0, 0.0])
        f0.extend([fb_eq, fb_eq, fb_eq])
    n_tot = nA + 3 * K_bg
    F_star = F_star_A + K_bg * 1e-5
    return n_tot, edges, np.array(c), np.array(f0), np.array(lo), np.array(hi), F_star


def main():
    print("=== Phase 8 Sprint: ZERO-DYNAMIC-TREE Hybrid(Sherman, Weighted Laplacian) Verification ===")
    for k in [12, 24, 48]:
        run_hybrid_strict(f"BipMatch k={k}", *make_hard_bipartite_matching(k))
    for k in [6, 10, 14]:
        run_hybrid_strict(f"DirGridMF {k}x{k}", *make_directed_grid_maxflow_phase1(k, seed=30 + k))
    print("-" * 100)
    for r, K in [(4, 30), (6, 80), (8, 150)]:
        run_hybrid_strict(f"Madry+EqOsc r={r} K={K}", *make_madry_inside_eq_oscillation(r, K))
    print("\nALL HYBRID(SHERMAN, WEIGHTED LAPLACIAN) STRICT VERIFICATIONS PASSED!")


if __name__ == "__main__":
    main()
