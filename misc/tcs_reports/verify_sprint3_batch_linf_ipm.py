#!/usr/bin/env python3
"""
Phase 3 Sprint — Testing the ZERO-DYNAMIC-TREE Batch L_inf-Step L1-IPM!

Algorithm (each outer iteration = 1 static O~(m) Sherman/Racke call, ZERO dynamic trees!):
  1. At current f_t, compute exact lengths ell_t(e) = (u_e - f_e)^{-1-a} + f_e^{-1-a}
     and gradient g_t(e) = (20*m/gap_t) * c_e + a * ((u_e - f_e)^{-1-a} - f_e^{-1-a}).
  2. Solve the static L_inf-bounded circulation LP:
         c_t = argmax { <-g_t, x> : B^T x = 0, ||L_t x||_inf <= 1 }
     (solvable to 1/2-approx in O~(m) static time via Racke tree potential + Sherman 2017!).
  3. Line-search batch step f_{t+1} = f_t + eta_t * c_t minimizing exact Phi(f)!

KEY QUESTION: How does the total number of outer iterations B scale with m = |E|
to drive duality gap down by 10^5x (gap/gap_0 < 1e-5) across:
  1. 2D Grids (8x8 .. 24x24)
  2. Alternating-Column Snake Grids (8x8 .. 24x24)
  3. Random 6-Regular Expanders (n = 80 .. 400)
  4. Degenerate s-t Max-Flow on 2D Grids (10x10 .. 24x24) — ONE return edge with cost -1, all other c=0!
  5. Pathological Wheatstone/Braess non-monotone & Geometric-cost (1..10^6) & Series-Parallel Bottleneck!
"""
import math
import numpy as np
import networkx as nx


def solve_weighted_linf_circ(n, edges, neg_g, ell):
    """Exact max <neg_g, x> s.t. B^T x = 0, |ell[e] * x_e| <= 1."""
    max_ell = float(np.max(ell))
    # Dynamic scaling so even ell = 1e8 gets nonzero integer capacity >= 50
    scale_cap = min(max(10000.0, 500.0 * max_ell), 1e12)
    max_g = max(float(np.max(np.abs(neg_g))), 1e-12)
    scale_cost = 1e7 / max_g

    DG = nx.DiGraph()
    demands = [0] * n
    caps = []
    for eid, (u, v) in enumerate(edges):
        c_int = max(1, int(round(scale_cap / ell[eid])))
        caps.append(c_int)
        demands[v] += c_int
        demands[u] -= c_int
        w_int = int(round(-neg_g[eid] * scale_cost))
        DG.add_edge(u, v, capacity=2 * c_int, weight=w_int)
    for u in range(n):
        DG.nodes[u]["demand"] = demands[u]
    fd = nx.min_cost_flow(DG)
    x = np.zeros(len(edges), dtype=float)
    for eid, (u, v) in enumerate(edges):
        x[eid] = (fd[u][v] - caps[eid]) / scale_cap
    linf = float(np.max(ell * np.abs(x)))
    if linf > 1.0:
        x /= linf
    return x


def solve_exact_opt_flow(n, edges, c, lo, hi):
    """Exact min c^T f s.t. B^T(f - f_mid) = 0, lo <= f <= hi."""
    SCALE_CAP = 100000
    SCALE_COST = 10000
    f_mid = 0.5 * (lo + hi)
    cap_half = 0.5 * (hi - lo)
    DG = nx.DiGraph()
    demands = [0] * n
    caps = []
    for eid, (u, v) in enumerate(edges):
        c_int = max(1, int(round(cap_half[eid] * SCALE_CAP)))
        caps.append(c_int)
        demands[v] += c_int
        demands[u] -= c_int
        w_int = int(round(c[eid] * SCALE_COST))
        DG.add_edge(u, v, capacity=2 * c_int, weight=w_int)
    for u in range(n):
        DG.nodes[u]["demand"] = demands[u]
    fd = nx.min_cost_flow(DG)
    f_star = np.zeros(len(edges), dtype=float)
    for eid, (u, v) in enumerate(edges):
        f_star[eid] = f_mid[eid] + (fd[u][v] - caps[eid]) / float(SCALE_CAP)
    return f_star


def run_batch_linf_ipm(name, n, edges, c, f_init, lo, hi, F_star, max_iters=300, target_rel_gap=1e-4):
    m = len(edges)
    # Standard CKL+22 exponent alpha = 1 / (4 * log2(m))
    alpha = 1.0 / (4.0 * math.log2(max(m, 4)))
    f = f_init.copy()

    def b_grad(fv):
        sp = np.clip(hi - fv, 1e-14, 1e14)
        sm = np.clip(fv - lo, 1e-14, 1e14)
        return alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))

    def b_len(fv):
        sp = np.clip(hi - fv, 1e-14, 1e14)
        sm = np.clip(fv - lo, 1e-14, 1e14)
        return sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)

    def potential(fv):
        gap = float(np.dot(c, fv)) - F_star
        if gap <= 1e-14 or np.any(fv <= lo + 1e-14) or np.any(fv >= hi - 1e-14):
            return float("inf")
        sp = hi - fv
        sm = fv - lo
        return 20.0 * m * math.log(gap) + float(np.sum(sp ** (-alpha) + sm ** (-alpha)))

    init_gap = float(np.dot(c, f)) - F_star
    opt_ratios = []
    veff_ratios = []
    pot_drops = []

    iters_to_1e2 = None
    iters_to_1e4 = None

    for it in range(1, max_iters + 1):
        gap = float(np.dot(c, f)) - F_star
        rel_gap = gap / init_gap
        if iters_to_1e2 is None and rel_gap <= 1e-2:
            iters_to_1e2 = it - 1
        if rel_gap <= target_rel_gap:
            iters_to_1e4 = it - 1
            break

        alpha_t = 20.0 * m / gap
        g_t = alpha_t * c + b_grad(f)
        ell_t = b_len(f)

        # Solve static ||L_t x||_inf <= 1 LP (1 Sherman/Racke call!)
        c_t = solve_weighted_linf_circ(n, edges, -g_t, ell_t)
        opt_val = float(np.dot(-g_t, c_t))
        veff = float(np.sum(ell_t * np.abs(c_t)))
        opt_ratios.append(opt_val / (alpha * m))
        veff_ratios.append(veff / m)
        if opt_val <= 1e-12:
            break

        # Compute max feasible step eta_max keeping f + eta * c_t strictly inside (lo, hi)
        pos_mask = c_t > 1e-15
        neg_mask = c_t < -1e-15
        eta_max = 1e9
        if np.any(pos_mask):
            eta_max = min(eta_max, float(np.min((hi[pos_mask] - f[pos_mask]) / c_t[pos_mask])))
        if np.any(neg_mask):
            eta_max = min(eta_max, float(np.min((lo[neg_mask] - f[neg_mask]) / c_t[neg_mask])))
        # Also ensure gap > 0
        c_dot = float(np.dot(c, c_t))
        if c_dot < -1e-15:
            eta_max = min(eta_max, gap / (-c_dot))

        # Backtracking line search from 0.9 * eta_max (and also check geometric grid around 0.25)
        pot0 = potential(f)
        best_pot = pot0
        best_eta = 0.0
        for mult in [0.9, 0.7, 0.5, 0.35, 0.25, 0.15, 0.08, 0.04, 0.02, 0.01, 0.005, 0.001]:
            eta = min(mult * eta_max, mult * 2.0)
            p = potential(f + eta * c_t)
            if p < best_pot:
                best_pot = p
                best_eta = eta
        # Also try exact fraction of eta_max directly for large steps
        for mult in [0.5, 0.25, 0.1, 0.01, 1e-3, 1e-4]:
            eta = mult * eta_max
            p = potential(f + eta * c_t)
            if p < best_pot:
                best_pot = p
                best_eta = eta

        if best_eta <= 0.0:
            break
        f = f + best_eta * c_t
        pot_drops.append(pot0 - best_pot)

    final_gap = float(np.dot(c, f)) - F_star
    min_slk = float(np.min(np.minimum(hi - f, f - lo)))
    ell_end = b_len(f)
    ell_rat = float(np.max(ell_end) / np.min(ell_end))
    it2 = f"{iters_to_1e2:3d}" if iters_to_1e2 is not None else ">M "
    it4 = f"{iters_to_1e4:3d}" if iters_to_1e4 is not None else ">M "
    print(f"{name:20s} | m={m:4d} | it(1e-2)={it2} it(1e-4)={it4} | "
          f"gap={final_gap/init_gap:7.2e} | minSlk={min_slk:.1e} | ellRat={ell_rat:9.1f}x | "
          f"OPT/(a*m)=[{min(opt_ratios):5.2f},{max(opt_ratios):6.1f}] | medDrop/m={np.median(pot_drops)/m:5.2f}")


def make_grid(k, seed=42):
    rng = np.random.default_rng(seed)
    G = nx.grid_2d_graph(k, k)
    nodes = list(G.nodes()); nid = {u: i for i, u in enumerate(nodes)}
    edges = [(nid[u], nid[v]) for (u, v) in G.edges()]
    m = len(edges)
    lo = np.zeros(m); hi = np.ones(m)
    c = rng.uniform(-1.0, 1.0, size=m)
    f_star = solve_exact_opt_flow(len(nodes), edges, c, lo + 1e-5, hi - 1e-5)
    f_init = np.full(m, 0.5)
    return len(nodes), edges, c, f_init, lo, hi, float(np.dot(c, f_star))


def make_snake_grid(k):
    G = nx.grid_2d_graph(k, k)
    nodes = list(G.nodes()); nid = {u: i for i, u in enumerate(nodes)}
    edges = [(nid[u], nid[v]) for (u, v) in G.edges()]
    m = len(edges)
    edge_map = {}
    for eid, (u, v) in enumerate(edges):
        edge_map[(u, v)] = (eid, +1.0); edge_map[(v, u)] = (eid, -1.0)
    delta = np.zeros(m)
    for col in range(0, k - 1, 2):
        pairs = [((0, col), (0, col + 1))]
        for r in range(k - 1): pairs.append(((r, col + 1), (r + 1, col + 1)))
        pairs.append(((k - 1, col + 1), (k - 1, col)))
        for r in range(k - 1, 0, -1): pairs.append(((r, col), (r - 1, col)))
        for a, b in pairs:
            eid, sgn = edge_map[(nid[a], nid[b])]
            delta[eid] += sgn
    c = -delta
    lo = np.zeros(m); hi = np.ones(m)
    f_star = solve_exact_opt_flow(len(nodes), edges, c, lo + 1e-5, hi - 1e-5)
    f_init = np.full(m, 0.5)
    return len(nodes), edges, c, f_init, lo, hi, float(np.dot(c, f_star))


def make_degenerate_st_grid(k):
    """Pure s-t Max-Flow on k x k grid: c=0 on ALL grid edges, c=-1 on single return edge (t->s)!"""
    G = nx.grid_2d_graph(k, k)
    nodes = list(G.nodes()); nid = {u: i for i, u in enumerate(nodes)}
    edges = [(nid[u], nid[v]) for (u, v) in G.edges()]
    s_id = nid[(0, 0)]; t_id = nid[(k - 1, k - 1)]
    edges.append((t_id, s_id))  # return edge!
    m = len(edges)
    # Symmetrized undirected max-flow: f in [-1, 1] on grid edges, f in [-k, k] on return edge, f_init = 0!
    lo = np.full(m, -1.0); hi = np.full(m, 1.0)
    lo[-1] = -float(k); hi[-1] = float(k)
    c = np.zeros(m); c[-1] = -1.0
    f_star = solve_exact_opt_flow(len(nodes), edges, c, lo + 1e-5, hi - 1e-5)
    f_init = np.zeros(m)
    return len(nodes), edges, c, f_init, lo, hi, float(np.dot(c, f_star))


def make_expander(n, d=6, seed=11):
    rng = np.random.default_rng(seed)
    G = nx.random_regular_graph(d, n, seed=seed)
    edges = [(u, v) for (u, v) in G.edges()]
    m = len(edges)
    lo = np.zeros(m); hi = np.ones(m)
    c = rng.uniform(-1.0, 1.0, size=m)
    f_star = solve_exact_opt_flow(n, edges, c, lo + 1e-5, hi - 1e-5)
    f_init = np.full(m, 0.5)
    return n, edges, c, f_init, lo, hi, float(np.dot(c, f_star))


def make_geo_cost_grid(k, seed=99):
    """Extreme geometric costs spanning 1 .. 10^5 on k x k grid!"""
    rng = np.random.default_rng(seed)
    G = nx.grid_2d_graph(k, k)
    nodes = list(G.nodes()); nid = {u: i for i, u in enumerate(nodes)}
    edges = [(nid[u], nid[v]) for (u, v) in G.edges()]
    m = len(edges)
    lo = np.zeros(m); hi = np.ones(m)
    exps = rng.uniform(0.0, 5.0, size=m)
    signs = rng.choice([-1.0, 1.0], size=m)
    c = signs * (10.0 ** exps)
    f_star = solve_exact_opt_flow(len(nodes), edges, c, lo + 1e-5, hi - 1e-5)
    f_init = np.full(m, 0.5)
    return len(nodes), edges, c, f_init, lo, hi, float(np.dot(c, f_star))


def main():
    print("=== Phase 3 Sprint: ZERO-DYNAMIC-TREE Batch L_inf-Step L1-IPM Scaling Test ===")
    for k in [8, 12, 16, 20, 24]:
        run_batch_linf_ipm(f"Grid {k}x{k}", *make_grid(k, seed=40 + k))
    print("-" * 125)
    for k in [8, 12, 16, 24]:
        run_batch_linf_ipm(f"Snake {k}x{k}", *make_snake_grid(k))
    print("-" * 125)
    for k in [8, 12, 16, 20, 24]:
        run_batch_linf_ipm(f"DegST-Grid {k}x{k}", *make_degenerate_st_grid(k))
    print("-" * 125)
    for k in [8, 12, 16, 20]:
        run_batch_linf_ipm(f"GeoCost-Grid {k}x{k}", *make_geo_cost_grid(k, seed=90 + k))
    print("-" * 125)
    for n_exp in [80, 160, 320]:
        run_batch_linf_ipm(f"Exp n={n_exp}", *make_expander(n_exp, d=6, seed=20 + n_exp))


if __name__ == "__main__":
    main()
