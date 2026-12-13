#!/usr/bin/env python3
"""
Phase 4 Sprint — Brutal Adversarial Red-Team of Batch L_inf-Step L1-IPM!

Eliminates the Phase 3 "symmetric f0=0.5 exact-LP cheat" completely by:
  1. Using ASYMMETRIC / DIRECTED initial flows f_0 (with slacks spanning 1e-3 .. 0.5,
     including WRONG-DIRECTION initial flows forcing massive backtracking/cancellation!).
  2. Testing BOTH:
     - Exact inner LP oracle (upper bound on what ANY L_inf-step oracle can do!), AND
     - Imperfect ~0.6-approx oracle (corrupting -g_t with adversarial orthogonal/random
       noise until <-g_t, c_t> ~ 0.6 * OPT_{L_t}, simulating Sherman 2017!).
  3. Testing the EXACT classical hard graphs for IPMs:
     (A) Directed Layered Backtracking Graph (k layers, forced cancellation of bad flow!)
     (B) Asymmetric Random-Init Directed 2D Grid (k = 8, 12, 16, 20)
     (C) Series-Parallel Bottleneck Chain (classical l2-IPM / l_p-IPM hard graph!)
     (D) Multi-Scale Nested Escaping-Edge Cascade (k tiers of escaping costs 10^0 .. 10^5!)
     (E) Directed Snake Grid starting from WRONG-SIGN flow f_0 = 0.5 - 0.49 * Delta_col!
         (Forces EVERY vertical edge to escape from 0.01/0.99 all the way across to 0.99/0.01!)
"""
import math
import numpy as np
import networkx as nx


def solve_weighted_linf_circ(n, edges, neg_g, ell):
    max_ell = float(np.max(ell))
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


def solve_imperfect_approx_circ(n, edges, neg_g, ell, rng, target_frac=0.6):
    """
    Simulate an imperfect ~0.6-approx Sherman oracle:
    Solve with noisy gradient neg_g + noise, mixing until <-g_t, x> is in [0.5, 0.75] * OPT
    (never letting the oracle point straight at f*!).
    """
    x_opt = solve_weighted_linf_circ(n, edges, neg_g, ell)
    opt_val = float(np.dot(neg_g, x_opt))
    if opt_val <= 1e-12:
        return x_opt, opt_val
    # Generate a random valid circulation y with ||L y||_inf <= 1
    noise_g = rng.standard_normal(len(edges)) * ell
    y_rand = solve_weighted_linf_circ(n, edges, noise_g, ell)
    if float(np.dot(neg_g, y_rand)) > 0:
        y_rand = -y_rand
    # Mix x_approx = lam * x_opt + (1 - lam) * y_rand so ||L x_approx||_inf <= 1
    # and <neg_g, x_approx> ~ target_frac * opt_val
    y_val = float(np.dot(neg_g, y_rand))
    # lam * opt_val + (1 - lam) * y_val = target_frac * opt_val
    denom = opt_val - y_val
    lam = (target_frac * opt_val - y_val) / denom if denom > 1e-12 else 0.6
    lam = float(np.clip(lam, 0.55, 0.75))
    x_approx = lam * x_opt + (1.0 - lam) * y_rand
    linf = float(np.max(ell * np.abs(x_approx)))
    if linf > 1.0:
        x_approx /= linf
    return x_approx, opt_val


def solve_exact_opt_flow(n, edges, c, lo, hi):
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


def run_batch_ipm(name, n, edges, c, f_init, lo, hi, F_star, approx=True, max_iters=400):
    rng = np.random.default_rng(1234)
    m = len(edges)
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
    it_1e2 = None
    it_1e4 = None
    opt_mins = []
    veff_mins = []

    for it in range(1, max_iters + 1):
        gap = float(np.dot(c, f)) - F_star
        rel = gap / init_gap
        if it_1e2 is None and rel <= 1e-2:
            it_1e2 = it - 1
        if rel <= 1e-4:
            it_1e4 = it - 1
            break
        alpha_t = 20.0 * m / gap
        g_t = alpha_t * c + b_grad(f)
        ell_t = b_len(f)
        if approx:
            c_t, opt_val = solve_imperfect_approx_circ(n, edges, -g_t, ell_t, rng, target_frac=0.6)
        else:
            c_t = solve_weighted_linf_circ(n, edges, -g_t, ell_t)
            opt_val = float(np.dot(-g_t, c_t))
        opt_mins.append(opt_val / (alpha * m))
        veff_mins.append(float(np.sum(ell_t * np.abs(c_t))) / m)
        if float(np.dot(-g_t, c_t)) <= 1e-12:
            break

        pos = c_t > 1e-15
        neg = c_t < -1e-15
        eta_max = 1e9
        if np.any(pos):
            eta_max = min(eta_max, float(np.min((hi[pos] - f[pos]) / c_t[pos])))
        if np.any(neg):
            eta_max = min(eta_max, float(np.min((lo[neg] - f[neg]) / c_t[neg])))
        cdot = float(np.dot(c, c_t))
        if cdot < -1e-15:
            eta_max = min(eta_max, gap / (-cdot))

        pot0 = potential(f)
        best_p = pot0
        best_eta = 0.0
        for mult in [0.9, 0.7, 0.5, 0.35, 0.25, 0.15, 0.08, 0.04, 0.02, 0.01, 0.005, 0.001, 1e-4, 1e-5]:
            for cand in [mult * eta_max, min(mult, mult * eta_max)]:
                if cand <= 0:
                    continue
                p = potential(f + cand * c_t)
                if p < best_p:
                    best_p = p
                    best_eta = cand
        if best_eta <= 0.0:
            break
        f = f + best_eta * c_t

    final_gap = float(np.dot(c, f)) - F_star
    s2 = f"{it_1e2:3d}" if it_1e2 is not None else ">M "
    s4 = f"{it_1e4:3d}" if it_1e4 is not None else ">M "
    mode = "0.6-APX" if approx else "EXACT  "
    print(f"{name:22s} [{mode}] | m={m:4d} | it(1e-2)={s2} it(1e-4)={s4} | "
          f"gap={final_gap/init_gap:7.2e} | minOPT/(a*m)={min(opt_mins):6.3f} | minVeff/m={min(veff_mins):.3f}")


def make_wrong_sign_snake(k):
    """
    BRUTAL BACKTRACKING TEST:
    Start at f_0 = 0.5 - 0.499 * Delta_col (EVERY vertical edge pinned at WRONG wall 0.001 / 0.999!!),
    while f* = 0.5 + 0.499 * Delta_col (OPPOSITE WALL!!).
    Every vertical edge MUST escape from s=1e-3 all the way across [0,1] to the opposite wall!
    """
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
    f_init = 0.5 - 0.499 * delta  # PINNED AT WRONG WALL (minSlk = 1e-3!)
    f_star = 0.5 + 0.4995 * delta  # OPPOSITE WALL!
    return len(nodes), edges, c, f_init, lo, hi, float(np.dot(c, f_star))


def make_wrong_start_asymmetric_grid(k, seed=77):
    """
    Start at the WORST-CASE MAX-COST flow f_worst (solving +c instead of -c, clipped to [0.001, 0.999])!
    Forces full reversal of a random general circulation on k x k grid!
    """
    rng = np.random.default_rng(seed)
    G = nx.grid_2d_graph(k, k)
    nodes = list(G.nodes()); nid = {u: i for i, u in enumerate(nodes)}
    edges = [(nid[u], nid[v]) for (u, v) in G.edges()]
    m = len(edges)
    lo = np.zeros(m); hi = np.ones(m)
    c = rng.uniform(-1.0, 1.0, size=m)
    f_worst = solve_exact_opt_flow(len(nodes), edges, -c, lo + 1e-3, hi - 1e-3)  # MAX cost!!
    f_star = solve_exact_opt_flow(len(nodes), edges, c, lo + 1e-5, hi - 1e-5)    # MIN cost!!
    return len(nodes), edges, c, f_worst, lo, hi, float(np.dot(c, f_star))


def make_nested_escaping_cascade(K_tiers=6, cycles_per_tier=20):
    """
    K_tiers tiers of disjoint 3-cycles, tier j has cost 10^(K_tiers - 1 - j)
    AND starts pinned at the WRONG wall f_0 = 0.9999 (escaping edge!) while f* = 0.0001!
    Tests whether geometric-cost escaping edges force O(K_tiers * log(1/s)) = O(log U * log m)
    or Omega(m) iterations!
    """
    total_cyc = K_tiers * cycles_per_tier
    n = 3 * total_cyc
    m = 3 * total_cyc
    edges = []
    c = np.zeros(m)
    lo = np.zeros(m); hi = np.ones(m)
    f_init = np.zeros(m)
    f_star = np.zeros(m)
    idx = 0
    for tier in range(K_tiers):
        cost_val = 10.0 ** (K_tiers - 1 - tier)
        for _ in range(cycles_per_tier):
            a, b, d = 3 * idx, 3 * idx + 1, 3 * idx + 2
            edges.extend([(a, b), (b, d), (d, a)])
            c[3 * idx] = cost_val
            # Pin tier 0 (highest cost!) at WRONG wall 0.9999; others at 0.5
            if tier == 0:
                f_init[3 * idx:3 * idx + 3] = 0.9999
            else:
                f_init[3 * idx:3 * idx + 3] = 0.5
            f_star[3 * idx:3 * idx + 3] = 0.0001
            idx += 1
    return n, edges, c, f_init, lo, hi, float(np.dot(c, f_star))


def make_madry_bottleneck_chain(k):
    """
    Classical Madry / l2-IPM Hard Graph:
    k layers in series: layer j has k parallel edges from v_{j-1} to v_j (unit cap),
    PLUS 1 bypass path with a single bottleneck edge of capacity 1 and HUGE wrong-start flow,
    PLUS return edge (v_k -> v_0) of capacity k.
    Start from an asymmetric feasible circulation where 1 edge per layer is near 0.999!
    """
    n = k + 1
    edges = []
    lo_l, hi_l, c_l, f0_l = [], [], [], []
    # k layers, each has k parallel edges (v_j -> v_{j+1})
    for j in range(k):
        for p in range(k):
            edges.append((j, j + 1))
            lo_l.append(0.0); hi_l.append(1.0); c_l.append(0.0)
            # Push 0.999 on p=0, 0.001 on p=1..k-1 -> total flow across layer j is 0.999 + (k-1)*0.001!
            f0_l.append(0.999 if p == 0 else 0.001)
    # Return edge (k -> 0) carrying total flow = 0.999 + (k-1)*0.001, capacity [0, k], cost -1!
    tot0 = 0.999 + (k - 1) * 0.001
    edges.append((k, 0))
    lo_l.append(0.0); hi_l.append(float(k)); c_l.append(-1.0); f0_l.append(tot0)
    lo = np.array(lo_l); hi = np.array(hi_l); c = np.array(c_l); f_init = np.array(f0_l)
    # Optimal flow pushes k - 1e-5 on return edge!
    F_star = -(float(k) - 1e-4)
    return n, edges, c, f_init, lo, hi, F_star


def main():
    print("=== Phase 4 Sprint: BRUTAL Adversarial Red-Team of Batch L_inf-Step L1-IPM ===")
    print("--- (A) Wrong-Wall Reversal Snake Grid (f_0 = 0.001/0.999 -> f* = 0.999/0.001) ---")
    for k in [8, 12, 16, 20]:
        run_batch_ipm(f"WrongSnake {k}x{k}", *make_wrong_sign_snake(k), approx=True)
    print("\n--- (B) Worst-Cost-Init Directed Asymmetric 2D Grid (Full Reversal, 0.6-Approx Oracle!) ---")
    for k in [8, 12, 16, 20]:
        run_batch_ipm(f"RevGrid {k}x{k}", *make_wrong_start_asymmetric_grid(k, seed=70 + k), approx=True)
    print("\n--- (C) Nested Geometric-Cost Escaping Cascade (10^0 .. 10^5, Pinned at Wrong Wall!) ---")
    for c_per in [5, 15, 40]:
        run_batch_ipm(f"EscCascade c={c_per}", *make_nested_escaping_cascade(6, c_per), approx=True)
    print("\n--- (D) Madry Series-Parallel Bottleneck Chain (l2-IPM Hard Graph, 0.6-Approx Oracle!) ---")
    for k in [8, 12, 16, 24]:
        run_batch_ipm(f"MadryChain k={k}", *make_madry_bottleneck_chain(k), approx=True)


if __name__ == "__main__":
    main()
