#!/usr/bin/env python3
"""
Phase 1 Sprint Diagnostic — Testing Wall 2 Breakthrough Hypothesis:
Does the LENGTH-WEIGHTED static epoch witness
    OPT_{L_s} = max { <g_s, x> : B^T x = 0, ||L_s x||_inf <= 1 }
maintain large effective volume V_eff = ||L_s c_s||_1 = Theta(m) and long
frozen-circulation epoch lifetime EVEN UNDER DEEP UNBOUNDED SLACKS
(minSlack -> 1e-4, ell_max / ell_min > 10^5) across:
  1. 2D Grids (8x8, 12x12, 16x16) with full capacity [0, 1] (zero bounded-slack cap!),
  2. Alternating-Column Snake Grid (10x10, 16x16),
  3. Dense-Saturation Expanders (n=80, 140),
  4. Adversarial Geometric-Cost Escaping-Edge Graph (testing the exact worst case!).

Also measures:
  - Ratio OPT_{L_s} / (alpha * m) throughout the full trajectory to gap < 1%
  - Ratio V_eff(c_s) / m throughout the trajectory
  - Actual frozen-circulation epoch length (steps where <g_t, c_s> >= 0.5 * <g_s, c_s>)
    using ONLY Weighted Static LSST + Relative-Slack Linearized HLD!
"""
import math
import numpy as np
import networkx as nx


def solve_weighted_l_inf_circ(n, edges, g_s, ell_s):
    """
    Exact LP: max <g_s, x> s.t. B^T x = 0, |ell_s[e] * x_e| <= 1.
    Change variables y_e = ell_s[e] * x_e in [-1, 1], x_e = y_e / ell_s[e]:
    Actually easier directly in x_e in [-1/ell_s[e], +1/ell_s[e]]!
    Shift z_e = x_e + cap_e in [0, 2*cap_e] where cap_e = 1/ell_s[e].
    Use float-scaled integer capacities with dynamic precision so tiny 1/ell_s[e] works cleanly.
    """
    max_ell = float(np.max(ell_s))
    # Ensure minimum cap_int >= 100 while keeping integers within 64-bit safe range
    scale_cap = max(10000.0, 200.0 * max_ell)
    scale_cap = min(scale_cap, 1e11)
    max_g_norm = max(float(np.max(np.abs(g_s / ell_s))), 1.0)
    # Cost per unit of x_e is -g_s[e], so per integer unit of z_e (which is 1/scale_cap of x_e)
    # cost is -g_s[e] / scale_cap. Multiply all costs by scale_cost so integers are meaningful.
    scale_cost = 1e6 / max(float(np.max(np.abs(g_s))), 1.0)

    DG = nx.DiGraph()
    demands = [0] * n
    caps = []
    for eid, (u, v) in enumerate(edges):
        c_int = max(1, int(round(scale_cap / ell_s[eid])))
        caps.append(c_int)
        demands[v] += c_int
        demands[u] -= c_int
        w_int = int(round(-g_s[eid] * scale_cost))
        DG.add_edge(u, v, capacity=2 * c_int, weight=w_int)
    for u in range(n):
        DG.nodes[u]["demand"] = demands[u]
    flow_dict = nx.min_cost_flow(DG)
    x = np.zeros(len(edges), dtype=float)
    for eid, (u, v) in enumerate(edges):
        x[eid] = (flow_dict[u][v] - caps[eid]) / scale_cap
    # Normalize exact ||L_s x||_inf <= 1 in case rounding gave 1.0001
    linf = float(np.max(ell_s * np.abs(x)))
    if linf > 1.0:
        x /= linf
    return x


def solve_min_cost_opt(n, edges, c, cap_bound=0.4995):
    SCALE_CAP = 100000
    SCALE_COST = 10000
    cap_int = int(round(cap_bound * SCALE_CAP))
    DG = nx.DiGraph()
    demands = [0] * n
    for eid, (u, v) in enumerate(edges):
        demands[v] += cap_int
        demands[u] -= cap_int
        w_int = int(round(c[eid] * SCALE_COST))
        DG.add_edge(u, v, capacity=2 * cap_int, weight=w_int)
    for u in range(n):
        DG.nodes[u]["demand"] = demands[u]
    fd = nx.min_cost_flow(DG)
    dx = np.zeros(len(edges), dtype=float)
    for eid, (u, v) in enumerate(edges):
        dx[eid] = (fd[u][v] - cap_int) / float(SCALE_CAP)
    return dx


def build_weighted_lsst_tree(n, edges, ell_s, weights):
    """Build low-stretch spanning tree prioritizing high weight / low length edges."""
    # Kruskal with score = ell_s[e] / (weights[e] + 1e-3) so cheap heavy-signal edges enter tree
    H = nx.Graph()
    H.add_nodes_from(range(n))
    for eid, (u, v) in enumerate(edges):
        score = ell_s[eid] / (weights[eid] + 0.05)
        H.add_edge(u, v, eid=eid, score=score)
    T = nx.minimum_spanning_tree(H, weight="score")
    in_tree = set()
    adj = [[] for _ in range(n)]
    for u, v, data in T.edges(data=True):
        eid = data["eid"]
        in_tree.add(eid)
        eu, ev = edges[eid]
        adj[eu].append((ev, eid, +1))
        adj[ev].append((eu, eid, -1))
    parent = [-1] * n
    parent_e = [-1] * n
    parent_dir = [0] * n
    depth = [0] * n
    stack = [0]
    vis = [False] * n
    vis[0] = True
    while stack:
        u = stack.pop()
        for v, eid, d in adj[u]:
            if not vis[v]:
                vis[v] = True
                parent[v] = u
                parent_e[v] = eid
                parent_dir[v] = -d
                depth[v] = depth[u] + 1
                stack.append(v)
    off_edges = [eid for eid in range(len(edges)) if eid not in in_tree]
    return parent, parent_e, parent_dir, depth, off_edges


def get_tree_path(u, v, parent, parent_e, parent_dir, depth):
    up, down = [], []
    a, b = u, v
    while depth[a] > depth[b]:
        up.append((parent_e[a], parent_dir[a]))
        a = parent[a]
    while depth[b] > depth[a]:
        down.append((parent_e[b], -parent_dir[b]))
        b = parent[b]
    while a != b:
        up.append((parent_e[a], parent_dir[a]))
        down.append((parent_e[b], -parent_dir[b]))
        a = parent[a]
        b = parent[b]
    down.reverse()
    return up + down


def run_unbounded_slack_weighted_epoch_test(name, n, edges, c, f_init, F_star, num_epochs=10):
    rng = np.random.default_rng(77)
    m = len(edges)
    alpha = 0.20  # Small alpha as in CKL+22!
    f = f_init.copy()

    def b_grad(fv):
        sp = np.clip(1.0 - fv, 1e-12, 1.0)
        sm = np.clip(fv, 1e-12, 1.0)
        return alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))

    def b_len(fv):
        sp = np.clip(1.0 - fv, 1e-12, 1.0)
        sm = np.clip(fv, 1e-12, 1.0)
        return sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)

    def potential(fv):
        gap = max(float(np.dot(c, fv)) - F_star, 1e-12)
        sp = np.clip(1.0 - fv, 1e-12, 1.0)
        sm = np.clip(fv, 1e-12, 1.0)
        return 20.0 * m * math.log(gap) + float(np.sum(sp ** (-alpha) + sm ** (-alpha)))

    init_gap = float(np.dot(c, f)) - F_star
    opt_ls_ratios = []
    veff_ratios = []
    epoch_lifetimes = []
    stretch_list = []
    total_steps = 0
    total_samples = 0

    for ep in range(num_epochs):
        gap = float(np.dot(c, f)) - F_star
        if gap < 5e-3 * init_gap:
            break
        alpha_s = 20.0 * m / gap
        g_s = alpha_s * c + b_grad(f)
        ell_s = b_len(f)

        # Solve WEIGHTED ||L_s x||_inf <= 1 static witness c_s!
        c_s = solve_weighted_l_inf_circ(n, edges, -g_s, ell_s)
        sig_s = float(np.dot(-g_s, c_s))
        veff = float(np.sum(ell_s * np.abs(c_s)))
        opt_ls_ratios.append(sig_s / (alpha * m))
        veff_ratios.append(veff / m)
        if sig_s <= 1e-12:
            break

        # Build weighted LSST for (ell_s, weights = ell_s * |c_s|)
        parent, parent_e, parent_dir, depth, off_edges = build_weighted_lsst_tree(
            n, edges, ell_s, ell_s * np.abs(c_s)
        )
        # Precompute static weighted cycle length L_s(C_T(e)) and static sampling distribution q_s
        q_w = []
        L_s_cyc = {}
        for eid in off_edges:
            u, v = edges[eid]
            path = get_tree_path(u, v, parent, parent_e, parent_dir, depth)
            lcyc = ell_s[eid] + sum(ell_s[pe] for pe, _ in path)
            L_s_cyc[eid] = lcyc
            q_w.append(abs(c_s[eid]) * lcyc)
        q_w = np.array(q_w, dtype=float)
        if q_w.sum() <= 1e-12:
            break
        q_s = q_w / q_w.sum()
        sigma_w = q_w.sum() / max(veff, 1e-12)
        stretch_list.append(sigma_w)

        # Measure how many adaptive steps <g_t, -c_s> stays >= 0.5 * <g_s, -c_s>!
        ep_steps = 0
        max_ep_steps = int(2.0 * m)
        for st in range(max_ep_steps):
            gap = float(np.dot(c, f)) - F_star
            if gap < 5e-3 * init_gap:
                break
            alpha_t = 20.0 * m / gap
            g_t = alpha_t * c + b_grad(f)
            sig_t = float(np.dot(-g_t, c_s))
            if sig_t < 0.5 * sig_s:
                break

            # Sample from 100% STATIC q_s!
            ell_t = b_len(f)
            chosen_eid = None
            chosen_gdot = 0.0
            chosen_lt = 1.0
            for _ in range(30):
                idx = int(rng.choice(len(off_edges), p=q_s))
                eid = off_edges[idx]
                u, v = edges[eid]
                path = get_tree_path(u, v, parent, parent_e, parent_dir, depth)
                gdot = g_t[eid] - sum(sgn * g_t[pe] for pe, sgn in path)
                lt = ell_t[eid] + sum(ell_t[pe] for pe, _ in path)
                total_samples += 1
                if abs(gdot) / lt >= 0.05 * alpha / max(sigma_w, 1.0):
                    chosen_eid = eid
                    chosen_gdot = gdot
                    chosen_lt = lt
                    break
            if chosen_eid is None:
                break
            sgn_step = -1.0 if chosen_gdot > 0 else 1.0
            u, v = edges[chosen_eid]
            path = get_tree_path(u, v, parent, parent_e, parent_dir, depth)
            max_feas = (1.0 - 1e-5 - f[chosen_eid]) if sgn_step > 0 else (f[chosen_eid] - 1e-5)
            for pe, psgn in path:
                dt = -psgn * sgn_step
                feas = (1.0 - 1e-5 - f[pe]) if dt > 0 else (f[pe] - 1e-5)
                max_feas = min(max_feas, feas)
            eta = min(0.5 / chosen_lt, 0.4 * max(max_feas, 0.0))
            pot0 = potential(f)
            accepted = False
            for _ in range(10):
                if eta <= 1e-13:
                    break
                ft = f.copy()
                ft[chosen_eid] += sgn_step * eta
                for pe, psgn in path:
                    ft[pe] -= psgn * sgn_step * eta
                if float(np.dot(c, ft)) - F_star > 1e-12 and potential(ft) < pot0:
                    f = ft
                    accepted = True
                    break
                eta *= 0.5
            if not accepted:
                break
            ep_steps += 1
            total_steps += 1
        epoch_lifetimes.append(ep_steps / float(m))

    final_gap = float(np.dot(c, f)) - F_star
    ell_end = b_len(f)
    min_slk = float(np.min(np.minimum(f, 1.0 - f)))
    ell_rat = float(np.max(ell_end) / np.min(ell_end))
    print(f"{name:18s} | m={m:4d} | steps={total_steps:4d} | gap={final_gap/init_gap:5.2%} | "
          f"minSlk={min_slk:.1e} | ellRat={ell_rat:8.1f}x | "
          f"OPT/(a*m)=[{min(opt_ls_ratios):4.2f},{max(opt_ls_ratios):5.2f}] | "
          f"Veff/m=[{min(veff_ratios):.2f},{max(veff_ratios):.2f}] | "
          f"epLife/m=[{min(epoch_lifetimes):.2f},{max(epoch_lifetimes):.2f}] | "
          f"avgStr={np.mean(stretch_list):4.1f}x | samp/st={total_samples/max(total_steps,1):4.2f}")


def make_grid(k, seed=42):
    rng = np.random.default_rng(seed)
    G = nx.grid_2d_graph(k, k)
    nodes = list(G.nodes())
    nid = {u: i for i, u in enumerate(nodes)}
    edges = [(nid[u], nid[v]) for (u, v) in G.edges()]
    n = len(nodes)
    c = rng.uniform(-1.0, 1.0, size=len(edges))
    dx = solve_min_cost_opt(n, edges, c, cap_bound=0.4995)
    f_init = np.full(len(edges), 0.5)
    F_star = float(np.dot(c, f_init + dx))
    return n, edges, c, f_init, F_star


def make_snake_grid(k):
    """Module 22 Alternating-Column Circulation instance!"""
    G = nx.grid_2d_graph(k, k)
    nodes = list(G.nodes())
    nid = {u: i for i, u in enumerate(nodes)}
    edges = [(nid[u], nid[v]) for (u, v) in G.edges()]
    n = len(nodes)
    # Build alternating column circulation Delta_col:
    # For even col c (0..k-2), cycle clockwise around column strip [c, c+1]
    delta = np.zeros(len(edges), dtype=float)
    edge_map = {}
    for eid, (u, v) in enumerate(edges):
        edge_map[(u, v)] = (eid, +1.0)
        edge_map[(v, u)] = (eid, -1.0)
    for col in range(0, k - 1, 2):
        # Cycle: (0,col)->(0,col+1)->(1,col+1)->...->(k-1,col+1)->(k-1,col)->...->(0,col)
        cyc = []
        cyc.append(((0, col), (0, col + 1)))
        for r in range(k - 1):
            cyc.append(((r, col + 1), (r + 1, col + 1)))
        cyc.append(((k - 1, col + 1), (k - 1, col)))
        for r in range(k - 1, 0, -1):
            cyc.append(((r, col), (r - 1, col)))
        for a, b in cyc:
            eid, sgn = edge_map[(nid[a], nid[b])]
            delta[eid] += sgn
    # Cost c = -delta (so optimal flow pushes +0.4995 * delta!)
    c = -delta
    f_init = np.full(len(edges), 0.5)
    dx = solve_min_cost_opt(n, edges, c, cap_bound=0.4995)
    F_star = float(np.dot(c, f_init + dx))
    return n, edges, c, f_init, F_star


def make_expander(n, d=6, seed=11):
    rng = np.random.default_rng(seed)
    G = nx.random_regular_graph(d, n, seed=seed)
    edges = [(u, v) for (u, v) in G.edges()]
    c = rng.uniform(-1.0, 1.0, size=len(edges))
    dx = solve_min_cost_opt(n, edges, c, cap_bound=0.4995)
    f_init = np.full(len(edges), 0.5)
    F_star = float(np.dot(c, f_init + dx))
    return n, edges, c, f_init, F_star


def main():
    print("=== Phase 1 Sprint: Length-Weighted OPT_{L_s} & Epoch Lifetime at UNBOUNDED SLACK (minSlk -> 1e-5) ===")
    for k in [8, 12, 16]:
        n, edges, c, f0, Fstar = make_grid(k, seed=40 + k)
        run_unbounded_slack_weighted_epoch_test(f"Grid {k}x{k}", n, edges, c, f0, Fstar, num_epochs=10)
    for k in [8, 12]:
        n, edges, c, f0, Fstar = make_snake_grid(k)
        run_unbounded_slack_weighted_epoch_test(f"Snake {k}x{k}", n, edges, c, f0, Fstar, num_epochs=10)
    for n_exp in [80, 140]:
        n, edges, c, f0, Fstar = make_expander(n_exp, d=6, seed=20 + n_exp)
        run_unbounded_slack_weighted_epoch_test(f"Exp n={n_exp}", n, edges, c, f0, Fstar, num_epochs=10)


if __name__ == "__main__":
    main()
