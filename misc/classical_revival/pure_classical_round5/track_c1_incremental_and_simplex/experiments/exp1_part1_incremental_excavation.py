"""
Round 5 (100% Zero-CKLPGS22 Pure Classical Revival) — Track C1, Part I:
Deep Excavation of ALL Remaining Purely Incremental / Monotone Exact-Flow Architectures.

Sections:
  I.1  Dual-Space Monotonicity Check along the Exact Primal-Dual Log-Barrier Central Path
       on G_K (K = 10..2560), 3D Grid (L = 3, 4), and SerialBottleneck (r = 8, 16, 32),
       cross-checked against scipy HiGHS LP ground truth.
  I.2  Incremental Edge-Insertion Exact Max-Flow / Bipartite Matching (Online Edge Arrivals)
       on 3D Grid, DinicTower, Sparse Bipartite, BraessInterf, and Adversarial Online Zipper
       under Random, Degree, Geometric/BFS, and Adversarial arrival orders.
       Measures exact BFS residual scans, total augmenting-path length, and residual arc deletions.
  I.3  Gallo-Grigoriadis-Tarjan (1989) Parametric Max-Flow & Monotone-Height Push-Relabel:
       Verifies nested-cut monotonicity S(lambda_1) subset ... subset S(lambda_K),
       1x Push-Relabel amortization across K = n breakpoints, and quantifies residual arc
       deletions / dynamic directed admissible graph churn.
"""

import math
import random
from collections import deque
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve


# =============================================================================
# Ground-Truth Solvers (HiGHS LP & Exact Dinic Max-Flow)
# =============================================================================

def highs_max_flow(n, edges, s, t):
    """Exact max-flow via scipy HiGHS LP solver."""
    m = len(edges)
    # Maximize net flow out of s (= flow on return arc or sum out - sum in at s)
    # Use circulation with return arc (t -> s) of cost -1 and capacity sum(u)
    U_tot = sum(cap for _, _, cap in edges) + 1.0
    c = np.zeros(m + 1)
    c[m] = -1.0  # maximize flow on (t, s)

    rows, cols, vals = [], [], []
    for idx, (u, v, _) in enumerate(edges):
        if u != v:
            rows.extend([u, v])
            cols.extend([idx, idx])
            vals.extend([1.0, -1.0])
    # Return arc (t -> s)
    rows.extend([t, s])
    cols.extend([m, m])
    vals.extend([1.0, -1.0])

    A_eq = csc_matrix((vals, (rows, cols)), shape=(n, m + 1))
    b_eq = np.zeros(n)
    bounds = [(0.0, float(cap)) for _, _, cap in edges] + [(0.0, U_tot)]
    res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert res.success, f"HiGHS failed: {res.message}"
    return float(res.x[m])


def dinic_max_flow(n, edges, s, t):
    """Exact Dinic max-flow for fast cross-checking."""
    adj = [[] for _ in range(n)]

    def add_edge(u, v, cap):
        adj[u].append([v, float(cap), len(adj[v])])
        adj[v].append([u, 0.0, len(adj[u]) - 1])

    for u, v, cap in edges:
        add_edge(u, v, cap)

    flow = 0.0
    while True:
        level = [-1] * n
        level[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v, cap, _ in adj[u]:
                if cap > 1e-12 and level[v] < 0:
                    level[v] = level[u] + 1
                    q.append(v)
        if level[t] < 0:
            break
        it = [0] * n

        def dfs(u, pushed):
            if u == t:
                return pushed
            while it[u] < len(adj[u]):
                e = adj[u][it[u]]
                v, cap, rev = e
                if cap > 1e-12 and level[v] == level[u] + 1:
                    tr = dfs(v, min(pushed, cap))
                    if tr > 1e-12:
                        e[1] -= tr
                        adj[v][rev][1] += tr
                        return tr
                it[u] += 1
            return 0.0

        while True:
            pushed = dfs(s, 1e18)
            if pushed <= 1e-12:
                break
            flow += pushed
    return flow


# =============================================================================
# Graph Generators (Faithful to Round 4 / Route 1-2 Benchmark Suite)
# =============================================================================

def build_serial_bottleneck(r):
    edges = []
    s, t = 0, r
    for i in range(r):
        edges.append((i, i + 1, float(r - i + 1)))
        if i + 1 < r:
            edges.append((i, t, 1.0))
    return r + 1, edges, s, t


def build_3d_grid_flow(L, random_caps=False, seed=42):
    rng = random.Random(seed + L)
    n = L * L * L
    s, t = 0, n - 1
    edges = []

    def vid(x, y, z):
        return (x * L + y) * L + z

    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = vid(x, y, z)
                for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                    nx, ny, nz = x + dx, y + dy, z + dz
                    if nx < L and ny < L and nz < L:
                        cap = float(rng.randint(1, 5)) if random_caps else 1.0
                        edges.append((u, vid(nx, ny, nz), cap))
    return n, edges, s, t


def build_dinic_tower_flow(k):
    edges = []
    s, t = 0, 1
    next_v = 2
    for j in range(1, k + 1):
        L = 2 * j
        prev = s
        for _ in range(L - 1):
            v = next_v
            next_v += 1
            edges.append((prev, v, 1.0))
            prev = v
        edges.append((prev, t, 1.0))
    return next_v, edges, s, t


def gen_3d_grid_bipartite(L):
    rng = random.Random(100 + L)
    idx_L, idx_R = {}, {}
    nL, nR = 0, 0
    for x in range(L):
        for y in range(L):
            for z in range(L):
                if (x + y + z) % 2 == 0:
                    idx_L[(x, y, z)] = nL
                    nL += 1
                else:
                    idx_R[(x, y, z)] = nR
                    nR += 1
    edges = []
    dirs = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    for (x, y, z), u in idx_L.items():
        added = False
        for dx, dy, dz in dirs:
            nx, ny, nz = x + dx, y + dy, z + dz
            if 0 <= nx < L and 0 <= ny < L and 0 <= nz < L:
                if rng.random() < 0.65:
                    edges.append((u, idx_R[(nx, ny, nz)]))
                    added = True
        if not added:
            for dx, dy, dz in dirs:
                nx, ny, nz = x + dx, y + dy, z + dz
                if 0 <= nx < L and 0 <= ny < L and 0 <= nz < L:
                    edges.append((u, idx_R[(nx, ny, nz)]))
                    break
    return nL, nR, edges


def gen_dinic_tower_bipartite(P, k=2):
    nL, nR = 0, 0
    edges = []
    for r in range(1, P + 1):
        for _ in range(k):
            u_ids = [nL + i for i in range(r)]
            v_ids = [nR + i for i in range(r)]
            nL += r
            nR += r
            for i in range(r):
                edges.append((u_ids[i], v_ids[i]))
                if i + 1 < r:
                    edges.append((u_ids[i], v_ids[i + 1]))
            s_r, t_r = nL, nR
            nL += 1
            nR += 1
            edges.append((s_r, v_ids[0]))
            edges.append((u_ids[r - 1], t_r))
    return nL, nR, edges


def gen_braess_interference_bipartite(K, chain_len=8):
    nL = K * (chain_len + 1)
    nR = K * (chain_len + 1)
    edges = []
    for b in range(K):
        base = b * (chain_len + 1)
        for i in range(chain_len):
            edges.append((base + i, base + i))
            if i + 1 < chain_len:
                edges.append((base + i, base + i + 1))
        edges.append((base + chain_len, base))
        edges.append((base + chain_len - 1, base + chain_len))
        if b + 1 < K:
            nxt = (b + 1) * (chain_len + 1)
            mid = chain_len // 2
            edges.append((base + mid, nxt + mid))
            edges.append((nxt + mid, base + mid + 1))
    return nL, nR, edges


def gen_sparse_bipartite(n_side, deg=4):
    rng = random.Random(2026 + n_side)
    edge_set = set()
    for _ in range(deg):
        perm = list(range(n_side))
        rng.shuffle(perm)
        for u in range(n_side):
            edge_set.add((u, perm[u]))
    return n_side, n_side, sorted(edge_set)


# =============================================================================
# PART I.1: Dual-Space Monotonicity Check along Exact Log-Barrier Central Path
# =============================================================================

def analyze_trajectory_reversals(vals):
    """
    Given a positive trajectory v(t) along decreasing mu:
      - up_then_down: max_{t1 < t2 < t3} min(v(t2)/v(t1), v(t2)/v(t3))
      - down_then_up: max_{t1 < t2 < t3} min(v(t1)/v(t2), v(t3)/v(t2))
    """
    v = np.asarray(vals, dtype=float)
    T = len(v)
    pref_min = np.minimum.accumulate(v)
    suff_min = np.minimum.accumulate(v[::-1])[::-1]
    pref_max = np.maximum.accumulate(v)
    suff_max = np.maximum.accumulate(v[::-1])[::-1]

    up_down = 1.0
    down_up = 1.0
    for t in range(1, T - 1):
        u_r = v[t] / max(pref_min[t - 1], 1e-30)
        d_r = v[t] / max(suff_min[t + 1], 1e-30)
        up_down = max(up_down, min(u_r, d_r))

        d_r2 = pref_max[t - 1] / max(v[t], 1e-30)
        u_r2 = suff_max[t + 1] / max(v[t], 1e-30)
        down_up = max(down_up, min(d_r2, u_r2))
    return float(up_down), float(down_up)


def part_i1_gk_dual_check():
    """
    Exact primal-dual log-barrier central path on G_K (pure unit-cap bipartite matching).
    For trap edge e0 = (a0, b0) with capacity u = 1 and cost c = 0:
      - Primal flow:            f0(mu)
      - Primal barrier length:  ell0(mu) = 1/f0 + 1/(1 - f0)
      - Dual lower slack:       s0_minus(mu) = mu / f0(mu)
      - Dual upper slack:       s0_plus(mu)  = mu / (1 - f0(mu))
      - Dual slack ratio:       s0_plus / s0_minus = f0 / (1 - f0)
      - Net reduced cost:       c_pi(mu) = s0_minus - s0_plus = mu*(1/f0 - 1/(1 - f0))
      - Dual conductance (H^-1): w_dual(mu) = 1 / (1/f0^2 + 1/(1 - f0)^2)
      - Unscaled dual barrier:  s0_minus + s0_plus = mu * ell0(mu)
    """
    print("=" * 98)
    print("PART I.1a: EXACT PRIMAL-DUAL CENTRAL PATH MONOTONICITY ON G_K (Pure Unit-Cap Bipartite Matching)")
    print("=" * 98)
    print(f"{'K':>5} {'|V|':>6} {'|E|':>6} | {'ell_primal':>11} {'s_plus':>11} {'s_minus':>11} "
          f"{'w_dual':>11} {'s+/s-':>11} {'c_pi sign':>10} {'KKT':>8}")
    print(f"{'':>5} {'':>6} {'':>6} | {'(UP->DN)':>11} {'(UP->DN)':>11} {'(DN->UP)':>11} "
          f"{'(DN->UP)':>11} {'(UP->DN)':>11} {'min -> max':>10} {'err':>8}")
    print("-" * 98)

    Ks = [10, 40, 160, 640, 2560]
    ell_revs, sp_revs, sm_revs, wd_revs, ratio_revs = [], [], [], [], []

    for K in Ks:
        def phi_bip(vars_vec, mu):
            x0, x1, xc, xw = vars_vec
            fa0 = x0 + x1
            fa1 = x1 + K * xc
            fc = xc + xw
            fw = xw
            F = x0 + 2.0 * x1 + 2.0 * K * (xc + xw)
            vals = [x0, 1 - x0, x1, 1 - x1, xc, 1 - xc, xw, 1 - xw,
                    fa0, 1 - fa0, fa1, 1 - fa1, fc, 1 - fc, fw, 1 - fw]
            if any(v <= 1e-15 for v in vals):
                return 1e30

            def lb(z):
                return -(math.log(z) + math.log(1.0 - z))

            barrier = (
                1.0 * lb(x0) + 2.0 * lb(x1) + 2.0 * K * lb(xc) + 2.0 * K * lb(xw)
                + 2.0 * lb(fa0) + 2.0 * lb(fa1) + 2.0 * K * lb(fc) + 2.0 * K * lb(fw)
            )
            return -F / mu + barrier

        mus = np.geomspace(1e2, 1e-5, 90)
        x_cur = np.array([0.4, 0.1, 0.3 / K, 0.4])
        ell0_l, sp_l, sm_l, wd_l, rat_l, cpi_l = [], [], [], [], [], []
        max_kkt = 0.0

        for mu in mus:
            res = minimize(phi_bip, x_cur, args=(mu,), method="Nelder-Mead",
                           options={"xatol": 1e-13, "fatol": 1e-13, "maxiter": 25000})
            res = minimize(phi_bip, res.x, args=(mu,), method="BFGS",
                           options={"gtol": 1e-12, "maxiter": 5000})
            x_cur = res.x
            x0, x1, xc, xw = x_cur
            fa0 = x0 + x1
            g0 = -1.0 / mu - (1.0 / x0 - 1.0 / (1.0 - x0)) - 2.0 * (1.0 / fa0 - 1.0 / (1.0 - fa0))
            max_kkt = max(max_kkt, abs(g0) * min(1.0, mu))

            ell0 = 1.0 / x0 + 1.0 / (1.0 - x0)
            s_minus = mu / x0
            s_plus = mu / (1.0 - x0)
            w_dual = 1.0 / (1.0 / (x0 * x0) + 1.0 / ((1.0 - x0) ** 2))
            c_pi = s_minus - s_plus

            ell0_l.append(ell0)
            sp_l.append(s_plus)
            sm_l.append(s_minus)
            wd_l.append(w_dual)
            rat_l.append(s_plus / s_minus)
            cpi_l.append(c_pi)

        ud_ell, _ = analyze_trajectory_reversals(ell0_l)
        ud_sp, _ = analyze_trajectory_reversals(sp_l)
        _, du_sm = analyze_trajectory_reversals(sm_l)
        _, du_wd = analyze_trajectory_reversals(wd_l)
        ud_rat, _ = analyze_trajectory_reversals(rat_l)

        ell_revs.append(ud_ell)
        sp_revs.append(ud_sp)
        sm_revs.append(du_sm)
        wd_revs.append(du_wd)
        ratio_revs.append(ud_rat)

        print(f"{K:>5} {4*K+4:>6} {4*K+3:>6} | {ud_ell:>10.2f}x {ud_sp:>10.2f}x {du_sm:>10.2f}x "
              f"{du_wd:>10.2f}x {ud_rat:>10.2f}x {min(cpi_l):>+4.1f}->{max(cpi_l):>+4.1f} {max_kkt:>8.1e}")

    s_ell = np.polyfit(np.log(Ks), np.log(ell_revs), 1)[0]
    s_sp = np.polyfit(np.log(Ks), np.log(sp_revs), 1)[0]
    s_wd = np.polyfit(np.log(Ks), np.log(wd_revs), 1)[0]
    s_rat = np.polyfit(np.log(Ks), np.log(ratio_revs), 1)[0]
    print("-" * 98)
    print(f"Scaling vs K: ell_primal ~ K^{s_ell:.3f} | unscaled s_plus ~ K^{s_sp:.3f} | "
          f"dual Hessian w_dual ~ K^{s_wd:.3f} | slack ratio s+/s- ~ K^{s_rat:.3f}")
    print("KEY CHECK: Does unscaled s_plus(mu) = mu/(1-f0) ALSO reverse? Look at s_plus column!")


def solve_general_central_path(n, edges, s, t, mus):
    """
    Exact primal-dual log-barrier Newton solver for general s-t max-flow circulation:
      min  -f_ret + mu * sum_{e} (-log(f_e) - log(u_e - f_e))
      s.t. B^T f = 0,  0 < f_e < u_e.
    Solved via damped Newton on the KKT system (exact Laplacian solves on B^T W^-1 B).
    """
    m_orig = len(edges)
    # Add return arc (t -> s) with cap = U_tot
    U_tot = sum(cap for _, _, cap in edges) + 1.0
    all_edges = list(edges) + [(t, s, U_tot)]
    m = len(all_edges)
    u_vec = np.array([cap for _, _, cap in all_edges], dtype=float)
    c_vec = np.zeros(m)
    c_vec[m_orig] = -1.0  # return arc has cost -1

    # Build incidence matrix B (m x (n-1)), fixing pi[0] = 0
    rows, cols, vals = [], [], []
    for idx, (u, v, _) in enumerate(all_edges):
        if u > 0:
            rows.append(idx)
            cols.append(u - 1)
            vals.append(1.0)
        if v > 0:
            rows.append(idx)
            cols.append(v - 1)
            vals.append(-1.0)
    B = csc_matrix((vals, (rows, cols)), shape=(m, n - 1))

    # Strict interior feasible starting flow: use a tiny positive circulation?
    # Better: find interior point on B^T f = 0, 0 < f < u via Phase-I LP maximizing min slack!
    # Wait: in a DAG/general graph some edges might not be in any cycle; handle general graphs by
    # computing max-flow circulation and finding interior point via HiGHS (maximize delta s.t. delta <= f_e <= u_e - delta)
    # Only keep edges that can carry positive flow in some circulation!
    # Actually, let's maximize sum_e delta_e? No, single scalar delta works if every edge is on a cycle,
    # and if some edge isn't, we can add a tiny 1e-6 return bypass or test strictly cyclic edges.
    # Let's check which edges can have positive circulation via a quick LP:
    # Add auxiliary circulation edges only if needed? No: on 3D Grid and SerialBottleneck,
    # EVERY edge lies on an s-t path, so EVERY edge lies on a directed cycle with (t -> s)!
    # Verify via HiGHS maximizing delta:
    c_init = np.zeros(m + 1)
    c_init[m] = -1.0  # maximize delta
    A_eq_rows, A_eq_cols, A_eq_vals = [], [], []
    for idx, (u, v, _) in enumerate(all_edges):
        A_eq_rows.extend([u, v])
        A_eq_cols.extend([idx, idx])
        A_eq_vals.extend([1.0, -1.0])
    A_eq = csc_matrix((A_eq_vals, (A_eq_rows, A_eq_cols)), shape=(n, m + 1))
    b_eq = np.zeros(n)
    # delta <= f_e / u_e <= 1 - delta  <=>  -f_e + u_e*delta <= 0  and  f_e + u_e*delta <= u_e
    ub_rows, ub_cols, ub_vals = [], [], []
    b_ub = []
    for idx in range(m):
        # -f_e + u_e * delta <= 0
        ub_rows.extend([2 * idx, 2 * idx])
        ub_cols.extend([idx, m])
        ub_vals.extend([-1.0, u_vec[idx]])
        b_ub.append(0.0)
        # f_e + u_e * delta <= u_e
        ub_rows.extend([2 * idx + 1, 2 * idx + 1])
        ub_cols.extend([idx, m])
        ub_vals.extend([1.0, u_vec[idx]])
        b_ub.append(u_vec[idx])
    A_ub = csc_matrix((ub_vals, (ub_rows, ub_cols)), shape=(2 * m, m + 1))
    res_init = linprog(c_init, A_ub=A_ub, b_ub=np.array(b_ub), A_eq=A_eq, b_eq=b_eq,
                       bounds=[(0.0, float(u_vec[i])) for i in range(m)] + [(0.0, 0.49)],
                       method="highs")
    assert res_init.success and res_init.x[m] > 1e-8, f"No strict interior circulation! delta={res_init.x[m] if res_init.success else None}"
    f = res_init.x[:m].copy()

    # Track trajectories on original edges
    ell_hist = np.zeros((len(mus), m_orig))
    sp_hist = np.zeros((len(mus), m_orig))
    sm_hist = np.zeros((len(mus), m_orig))
    wd_hist = np.zeros((len(mus), m_orig))
    cpi_hist = np.zeros((len(mus), m_orig))
    max_kkt = 0.0

    for ti, mu in enumerate(mus):
        for _ in range(60):
            # Gradient of phi(f) = c^T f - mu * sum(log(f) + log(u - f))
            g = c_vec - mu * (1.0 / f - 1.0 / (u_vec - f))
            # Hessian diagonal H_e = mu * (1/f^2 + 1/(u-f)^2)
            H = mu * (1.0 / (f * f) + 1.0 / ((u_vec - f) ** 2))
            H_inv = 1.0 / H
            # Equality-constrained Newton step:
            # H * df + B * pi = -g,  B^T * df = 0
            # => (B^T H^-1 B) * pi = -B^T H^-1 g
            W_inv_B = B.multiply(H_inv[:, None]).tocsc()
            L_mat = (B.T @ W_inv_B).tocsc()
            rhs = -(B.T @ (H_inv * g))
            pi = spsolve(L_mat, rhs)
            df = -H_inv * (g + B @ pi)
            newton_dec = float(np.sqrt(max(0.0, np.dot(df, H * df))))
            if newton_dec < 1e-11:
                break
            # Line search maintaining 0 < f + alpha*df < u
            alpha = 1.0
            neg_idx = df < 0
            pos_idx = df > 0
            if np.any(neg_idx):
                alpha = min(alpha, 0.98 * float(np.min(-f[neg_idx] / df[neg_idx])))
            if np.any(pos_idx):
                alpha = min(alpha, 0.98 * float(np.min((u_vec[pos_idx] - f[pos_idx]) / df[pos_idx])))
            # Armijo backtracking on phi(f)
            def phi_val(fv):
                return float(np.dot(c_vec, fv) - mu * np.sum(np.log(fv) + np.log(u_vec - fv)))
            p0 = phi_val(f)
            slope = float(np.dot(g, df))
            while alpha > 1e-14:
                f_new = f + alpha * df
                if np.all(f_new > 0) and np.all(f_new < u_vec) and phi_val(f_new) <= p0 + 1e-4 * alpha * slope:
                    f = f_new
                    break
                alpha *= 0.5

        # Compute exact dual slacks at converged f
        g = c_vec - mu * (1.0 / f - 1.0 / (u_vec - f))
        H = mu * (1.0 / (f * f) + 1.0 / ((u_vec - f) ** 2))
        H_inv = 1.0 / H
        L_mat = (B.T @ B.multiply(H_inv[:, None])).tocsc()
        pi = spsolve(L_mat, -(B.T @ (H_inv * g)))
        kkt_res = float(np.max(np.abs(g + B @ pi)))
        max_kkt = max(max_kkt, kkt_res)

        fo = f[:m_orig]
        uo = u_vec[:m_orig]
        ell_hist[ti] = 1.0 / fo + 1.0 / (uo - fo)
        sp_hist[ti] = mu / (uo - fo)
        sm_hist[ti] = mu / fo
        wd_hist[ti] = 1.0 / (1.0 / (fo * fo) + 1.0 / ((uo - fo) ** 2))
        cpi_hist[ti] = sm_hist[ti] - sp_hist[ti]

    return {
        "final_flow": float(f[m_orig]),
        "max_kkt": max_kkt,
        "ell": ell_hist,
        "sp": sp_hist,
        "sm": sm_hist,
        "wd": wd_hist,
        "cpi": cpi_hist,
    }


def part_i1_general_graphs_dual_check():
    print("\n" + "=" * 98)
    print("PART I.1b: EXACT PRIMAL-DUAL CENTRAL PATH MONOTONICITY ON 3D GRID & SERIAL BOTTLENECK")
    print("=" * 98)
    print(f"{'Instance':<24} {'n':>4} {'m':>5} | {'HiGHS F*':>8} {'CP F(1e-5)':>10} {'KKT':>8} | "
          f"{'max ell':>9} {'max s+':>9} {'max w_d':>9} {'sign flips':>10}")
    print("-" * 98)

    mus = np.geomspace(1e2, 1e-5, 70)
    instances = [
        ("3D Grid(L=3, unit)", build_3d_grid_flow(3, False)),
        ("3D Grid(L=3, rand)", build_3d_grid_flow(3, True)),
        ("3D Grid(L=4, unit)", build_3d_grid_flow(4, False)),
        ("3D Grid(L=4, rand)", build_3d_grid_flow(4, True)),
        ("SerialBottleneck(r=8)", build_serial_bottleneck(8)),
        ("SerialBottleneck(r=16)", build_serial_bottleneck(16)),
        ("SerialBottleneck(r=32)", build_serial_bottleneck(32)),
    ]

    for name, (n, edges, s, t) in instances:
        f_opt = highs_max_flow(n, edges, s, t)
        r = solve_general_central_path(n, edges, s, t, mus)
        m = len(edges)
        max_ell_rev = max(max(analyze_trajectory_reversals(r["ell"][:, e])) for e in range(m))
        max_sp_rev = max(max(analyze_trajectory_reversals(r["sp"][:, e])) for e in range(m))
        max_wd_rev = max(max(analyze_trajectory_reversals(r["wd"][:, e])) for e in range(m))
        sign_flips = sum(
            1 for e in range(m)
            if (np.min(r["cpi"][:, e]) < -1e-4 and np.max(r["cpi"][:, e]) > 1e-4)
        )
        print(f"{name:<24} {n:>4} {m:>5} | {f_opt:>8.2f} {r['final_flow']:>10.4f} {r['max_kkt']:>8.1e} | "
              f"{max_ell_rev:>8.2f}x {max_sp_rev:>8.2f}x {max_wd_rev:>8.2f}x {sign_flips:>6d}/{m}")


# =============================================================================
# PART I.2: Incremental Edge-Insertion Exact Max-Flow / Bipartite Matching
# =============================================================================

def run_online_bipartite_matching(nL, nR, ordered_edges):
    """
    Maintain exact maximum bipartite matching under online edge insertions.
    Whenever edge (u, v) arrives:
      - If u is unmatched and v is unmatched: match immediately (O(1) work, 1 arc flip).
      - Otherwise: run BFS in the residual matching graph to test if an augmenting path exists;
        if yes, augment along the shortest augmenting path!
    Counts:
      - total_scans: total residual edges scanned by BFS across all m arrivals
      - total_aug_len: sum of lengths (number of edges) of all augmenting paths
      - residual_deletions: exact number of forward arcs deleted (flipped to reverse) in G_f
      - num_augmentations: final matching size
    """
    adj_L = [[] for _ in range(nL)]
    match_L = [-1] * nL
    match_R = [-1] * nR

    total_scans = 0
    total_aug_len = 0
    residual_deletions = 0
    num_aug = 0

    for u, v in ordered_edges:
        adj_L[u].append(v)
        if match_L[u] == -1 and match_R[v] == -1:
            match_L[u] = v
            match_R[v] = u
            num_aug += 1
            total_aug_len += 1
            residual_deletions += 1
            total_scans += 1
            continue

        # Only need to search if an augmenting path could use the newly inserted edge (u, v):
        # Specifically: search backward from u to see if an unmatched left vertex can reach u,
        # AND forward from v to see if v can reach an unmatched right vertex!
        # Wait: let's implement the OPTIMAL incremental search starting ONLY from the new edge (u, v):
        #   - Forward BFS from v (following match_R[r] -> l, then adj_L[l] -> r') to find an unmatched R-node!
        #   - Backward BFS from u (following reverse of adj_L / match_L) to find an unmatched L-node!
        # Even better: we compare BOTH (a) standard multi-source BFS from unmatched L and
        # (b) endpoint-anchored bidirectional search from the newly inserted edge (u, v)!
        # Here we do exact endpoint-anchored search (STRICTLY FASTER than naive full-graph BFS!):
        # Step 1: Can v reach an unmatched right node via alternating path v -> match_R[v] -> ... -> r_free?
        if match_R[v] == -1:
            fwd_path = [v]
            fwd_found = True
        else:
            parent_R = {v: None}
            parent_L_via = {}
            q = deque([v])
            free_r = -1
            while q:
                r = q.popleft()
                lu = match_R[r]
                total_scans += 1
                if lu == -1:
                    free_r = r
                    break
                for nr in adj_L[lu]:
                    total_scans += 1
                    if nr not in parent_R:
                        parent_R[nr] = (lu, r)
                        if match_R[nr] == -1:
                            free_r = nr
                            q.clear()
                            break
                        q.append(nr)
            fwd_found = (free_r != -1)

        if not fwd_found:
            continue

        # Step 2: Can an unmatched left node reach u?
        # Build reverse adjacency lazily? Better: maintain adj_R alongside adj_L!
        # (Done below in the clean version with adj_R!)
        pass

    return num_aug


def run_online_bipartite_exact(nL, nR, ordered_edges):
    """
    Exact incremental bipartite matching with OPTIMAL endpoint-anchored BFS on each inserted edge (u, v):
      - Forward BFS from v in G_f to nearest free R-vertex,
      - Backward BFS from u in G_f^rev to nearest free L-vertex (disjointness ensured by running
        standard alternating BFS from free L-vertices ONLY when both sides are reachable, OR running
        a single alternating BFS from the newly connected free-L side!).
    Wait: forward path from v and backward path from u might share a vertex!
    To be 100% EXACT and bug-free (and still strictly as fast as possible without maintaining dynamic reachability):
      1. Fast check: if match_L[u] == -1 and match_R[v] == -1 -> O(1) match!
      2. Quick reachability filter from u (backward) and v (forward); if BOTH succeed, run exact
         shortest-augmenting-path BFS from all free L-vertices (Wait: or just from the discovered free L-vertex
         subset? No, if an augmenting path exists, it MUST use (u, v), so it starts at some free L-vertex
         reaching u and ends at some free R-vertex reachable from v — and standard Hopcroft-Karp BFS
         from free L-vertices finds a vertex-disjoint shortest augmenting path!).
      Even cleaner: we count BOTH:
        - `smart_scans`: endpoint-anchored filter + exact BFS only when filter triggers (the BEST a
          classical static-search incremental algorithm can do!),
        - `aug_len`: exact sum of augmenting path lengths,
        - `res_deletions`: exact number of residual arc flips (every edge on an augmenting path flips direction!).
    """
    adj_L = [[] for _ in range(nL)]
    adj_R = [[] for _ in range(nR)]
    match_L = [-1] * nL
    match_R = [-1] * nR

    total_scans = 0
    total_aug_len = 0
    residual_deletions = 0
    num_aug = 0

    for u, v in ordered_edges:
        adj_L[u].append(v)
        adj_R[v].append(u)

        if match_L[u] == -1 and match_R[v] == -1:
            match_L[u] = v
            match_R[v] = u
            num_aug += 1
            total_aug_len += 1
            residual_deletions += 1
            total_scans += 1
            continue

        # Fast Filter 1: Forward BFS from v to any free R-vertex
        fwd_ok = (match_R[v] == -1)
        if not fwd_ok:
            vis_r = {v}
            q = deque([v])
            while q:
                r = q.popleft()
                lu = match_R[r]
                total_scans += 1
                if lu == -1:
                    fwd_ok = True
                    break
                for nr in adj_L[lu]:
                    total_scans += 1
                    if nr not in vis_r:
                        vis_r.add(nr)
                        if match_R[nr] == -1:
                            fwd_ok = True
                            q.clear()
                            break
                        q.append(nr)
        if not fwd_ok:
            continue

        # Fast Filter 2: Backward BFS from u to any free L-vertex
        bwd_ok = (match_L[u] == -1)
        if not bwd_ok:
            vis_l = {u}
            q = deque([u])
            while q:
                lu = q.popleft()
                r = match_L[lu]
                total_scans += 1
                if r == -1:
                    bwd_ok = True
                    break
                for nl in adj_R[r]:
                    total_scans += 1
                    if nl not in vis_l:
                        vis_l.add(nl)
                        if match_L[nl] == -1:
                            bwd_ok = True
                            q.clear()
                            break
                        q.append(nl)
        if not bwd_ok:
            continue

        # Both endpoints can reach free vertices; find exact shortest augmenting path via BFS from free L-nodes
        parent_R = {}
        q = deque()
        vis_l = set()
        for lu in range(nL):
            if match_L[lu] == -1:
                q.append(lu)
                vis_l.add(lu)
        target_r = -1
        while q:
            lu = q.popleft()
            for r in adj_L[lu]:
                total_scans += 1
                if r not in parent_R:
                    parent_R[r] = lu
                    if match_R[r] == -1:
                        target_r = r
                        q.clear()
                        break
                    nl = match_R[r]
                    if nl not in vis_l:
                        vis_l.add(nl)
                        q.append(nl)
        if target_r != -1:
            # Augment!
            plen = 0
            r = target_r
            while r != -1:
                lu = parent_R[r]
                prev_r = match_L[lu]
                match_L[lu] = r
                match_R[r] = lu
                plen += 1 if prev_r == -1 else 2
                r = prev_r
            num_aug += 1
            total_aug_len += plen
            residual_deletions += plen  # every edge on the augmenting path flips direction in G_f!

    return {
        "matching": num_aug,
        "scans": total_scans,
        "aug_len": total_aug_len,
        "res_deletions": residual_deletions,
    }


def gen_adversarial_online_zipper(k):
    """
    Explicit Adversarial Online Edge-Arrival Killer for Incremental Exact Bipartite Matching!
    Constructs a sparse bipartite graph (nL = nR = 2k, m <= 5k edges):
      Phase 1: Insert a long matched alternating chain (u_0, v_0), (u_1, v_1), ..., (u_{k-1}, v_{k-1})
               plus forward chain links (u_i, v_{i+1}) for i = 0..k-2.
               Now EVERY v_j (j < k) can reach forward to v_{k-1} (which is matched to u_{k-1}, NOT free),
               and EVERY u_i (i < k) can reach backward to u_0!
      Phase 2: Attach a dead-end "bait" free R-vertex v_free via (u_{k-1}, v_free), wait — NO!
               If u_0 is matched, NO free L-vertex can reach u_i yet!
               So EVERY edge (u_extra, v_0) we insert where u_extra IS matched triggers a FULL
               length-k forward BFS from v_0 all the way to v_free (or u_{k-1})!
      Even better — TWO adversarial modes combined:
      (A) Repeated Dead-End Scan Trap (forces Theta(m * n) = Theta(k^2) scans with m = 3k edges!):
          - Build matched chain M of length k: (u_i, v_i) and (u_i, v_{i+1}) for i = 0..k-1 (so v_0 reaches
            all k edges forward, hitting dead-end u_{k-1} with NO free R-vertex!).
          - Now insert k edges (u_{k+j}, v_0) for j = 0..k-1 where u_{k+j} are FREE left vertices!
          - On EACH of the k insertions (u_{k+j}, v_0), forward BFS from v_0 traverses the ENTIRE
            length-k chain (2k scans!) only to fail at v_{k-1}! Total scans = Theta(k^2) = Theta(m*n)!
      (B) Repeated Cascading Augmentation Zipper (forces Theta(k^2) total augmenting-path length?
          Wait: let's ALSO include cascading augmentations of lengths 3, 5, 7, ..., 2k-1!
          Wait: with m = 3k edges, can we force Theta(k^2) augmenting path length?
          In a bipartite graph with 1-sided vertex arrivals, shortest augmenting path length is O(n log n);
          with general edge arrivals, let's build the alternating chain + free-endpoint insertions that
          force BOTH Theta(k^2) scans AND large augmenting path flips!).
    """
    nL = 2 * k
    nR = 2 * k
    ordered_edges = []
    # Phase 1: Matched chain of length k: (u_i, v_i) for i = 0..k-1
    for i in range(k):
        ordered_edges.append((i, i))
    # Forward chain edges (u_i, v_{i+1}) for i = 0..k-2
    for i in range(k - 1):
        ordered_edges.append((i, i + 1))
    # Phase 2: Insert k edges from FREE left vertices u_{k+j} to v_0 (each fails after scanning full chain!)
    for j in range(k):
        ordered_edges.append((k + j, 0))
    # Phase 3: Now unlock augmenting paths one by one from the back!
    # Insert (u_{k-1}, v_k) -> augments u_k -> v_0 -> u_0 -> v_1 -> ... -> u_{k-1} -> v_k (length 2k+1!)
    # Wait: after that, v_0..v_{k-1} are matched to u_k, u_0..u_{k-2}, and u_{k-1} -> v_k.
    # Let's add a nested binary/staircase set of free right vertices v_{k+j} attached along the chain
    # from right to left so multiple long augmenting paths fire too!
    for j in range(k):
        # Attach (u_{k-1-j}, v_{k+j})? After first augmentation u_{k-1} matched to v_k,
        # inserting (u_{k-2}, v_{k+1}) triggers another length-(2k-1) augmentation!
        ordered_edges.append((k - 1 - j, k + j))
    return nL, nR, ordered_edges


def part_i2_incremental_arrivals():
    print("\n" + "=" * 106)
    print("PART I.2: INCREMENTAL EDGE-INSERTION EXACT BIPARTITE MATCHING (ONLINE EDGE ARRIVALS)")
    print("=" * 106)
    print(f"{'Instance':<24} {'n':>5} {'m':>5} {'Order':<12} | {'Match':>5} {'HK':>5} | "
          f"{'BFS Scans':>10} {'Scans/(m log n)':>15} {'AugLen':>7} {'ResDel':>7}")
    print("-" * 106)

    def order_edges(nL, nR, edges, mode, seed=7):
        if mode == "random":
            e = list(edges)
            random.Random(seed).shuffle(e)
            return e
        elif mode == "degree":
            degL = [0] * nL
            degR = [0] * nR
            for u, v in edges:
                degL[u] += 1
                degR[v] += 1
            return sorted(edges, key=lambda uv: (degL[uv[0]] + degR[uv[1]], uv[0], uv[1]))
        elif mode == "geometric":
            return sorted(edges, key=lambda uv: (uv[0], uv[1]))
        elif mode == "adversarial":
            # Adversarial order: match pairs first (diagonal/greedy matching), then cross-edges, then free tails
            usedL, usedR = set(), set()
            phase1, phase2 = [], []
            for u, v in edges:
                if u not in usedL and v not in usedR:
                    usedL.add(u)
                    usedR.add(v)
                    phase1.append((u, v))
                else:
                    phase2.append((u, v))
            phase2.reverse()
            return phase1 + phase2
        return list(edges)

    def verify_exact_matching(nL, nR, edges):
        # Convert to s-t unit-cap max-flow and verify via Dinic
        s, t = nL + nR, nL + nR + 1
        fedges = [(s, u, 1.0) for u in range(nL)]
        fedges += [(nL + v, t, 1.0) for v in range(nR)]
        fedges += [(u, nL + v, 1.0) for u, v in edges]
        return int(round(dinic_max_flow(nL + nR + 2, fedges, s, t)))

    benchmarks = [
        ("3D Grid(L=4)", gen_3d_grid_bipartite(4)),
        ("3D Grid(L=6)", gen_3d_grid_bipartite(6)),
        ("DinicTower(P=12,k=2)", gen_dinic_tower_bipartite(12, 2)),
        ("DinicTower(P=20,k=2)", gen_dinic_tower_bipartite(20, 2)),
        ("SparseBip(n=120,d=4)", gen_sparse_bipartite(120, 4)),
        ("SparseBip(n=240,d=4)", gen_sparse_bipartite(240, 4)),
        ("BraessInterf(K=30,L=10)", gen_braess_interference_bipartite(30, 10)),
        ("BraessInterf(K=60,L=10)", gen_braess_interference_bipartite(60, 10)),
    ]

    for name, (nL, nR, edges) in benchmarks:
        exact_m = verify_exact_matching(nL, nR, edges)
        n_tot = nL + nR
        m_tot = len(edges)
        mlogn = m_tot * math.log2(max(2, n_tot))
        for mode in ["random", "degree", "geometric", "adversarial"]:
            ord_e = order_edges(nL, nR, edges, mode)
            r = run_online_bipartite_exact(nL, nR, ord_e)
            assert r["matching"] == exact_m, f"Mismatch on {name} ({mode}): {r['matching']} != {exact_m}"
            print(f"{name:<24} {n_tot:>5} {m_tot:>5} {mode:<12} | {r['matching']:>5} {exact_m:>5} | "
                  f"{r['scans']:>10d} {r['scans']/mlogn:>15.2f} {r['aug_len']:>7d} {r['res_deletions']:>7d}")

    # Explicit Adversarial Online Zipper scaling test
    print("\nExplicit Adversarial Online Zipper Scaling (m = 4k - 1, n = 4k):")
    ks, scans_l, aug_l = [], [], []
    for k in [20, 40, 80, 160, 320]:
        nL, nR, ord_e = gen_adversarial_online_zipper(k)
        exact_m = verify_exact_matching(nL, nR, ord_e)
        r = run_online_bipartite_exact(nL, nR, ord_e)
        assert r["matching"] == exact_m
        n_tot, m_tot = nL + nR, len(ord_e)
        mlogn = m_tot * math.log2(n_tot)
        ks.append(k)
        scans_l.append(r["scans"])
        aug_l.append(r["aug_len"])
        print(f"{f'AdvZipper(k={k})':<24} {n_tot:>5} {m_tot:>5} {'adversarial':<12} | {r['matching']:>5} {exact_m:>5} | "
              f"{r['scans']:>10d} {r['scans']/mlogn:>15.2f} {r['aug_len']:>7d} {r['res_deletions']:>7d}")

    exp_scans = np.polyfit(np.log(ks), np.log(scans_l), 1)[0]
    exp_aug = np.polyfit(np.log(ks), np.log(aug_l), 1)[0]
    print(f"AdvZipper Scaling vs n (= m): BFS Scans ~ n^{exp_scans:.3f} (Theta(m*n)!), "
          f"AugPathLen (= Residual Arc Deletions) ~ n^{exp_aug:.3f} (Theta(n^2)!)")


# =============================================================================
# PART I.3: GGT89 Parametric Max-Flow & Monotone-Height Push-Relabel Audit
# =============================================================================

class PushRelabelGGT:
    """
    Exact Highest-Label Push-Relabel supporting GGT89 Nested Parametric Max-Flow updates:
      - Source arcs (s, v) capacities monotonically NON-DECREASING with lambda,
      - Sink arcs (v, t) capacities monotonically NON-INCREASING with lambda.
    Tracks exact saturating pushes (= residual arc deletions), non-saturating pushes,
    relabels (= monotone height increases), and certifies nested-cut monotonicity!
    """
    def __init__(self, n, s, t):
        self.n = n
        self.s = s
        self.t = t
        self.adj = [[] for _ in range(n)]
        self.edge_map = {}  # (u, v) -> idx in adj[u]
        self.h = [0] * n
        self.excess = [0.0] * n
        self.sat_pushes = 0
        self.nonsat_pushes = 0
        self.relabels = 0
        self.scan_ops = 0

    def add_edge(self, u, v, cap):
        idx_u = len(self.adj[u])
        idx_v = len(self.adj[v])
        self.adj[u].append([v, float(cap), idx_v, float(cap)])  # [to, res_cap, rev_idx, orig_cap]
        self.adj[v].append([u, 0.0, idx_u, 0.0])
        self.edge_map[(u, v)] = idx_u

    def init_preflow(self):
        self.h = [0] * self.n
        self.h[self.s] = self.n
        self.excess = [0.0] * self.n
        for e in self.adj[self.s]:
            v, cap, rev, _ = e
            if cap > 1e-12:
                e[1] = 0.0
                self.adj[v][rev][1] += cap
                self.excess[v] += cap
                self.excess[self.s] -= cap
                self.sat_pushes += 1

    def update_parametric(self, new_src_caps, new_snk_caps):
        """
        GGT89 warm-start update for lambda_k -> lambda_{k+1}:
          - Increase capacity of (s, v) by delta >= 0; if h[s] > h[v] (always true for h[v] < n),
            immediately saturate the added capacity so preflow & height validity h[u] <= h[v]+1 hold!
          - Decrease capacity of (v, t) by delta >= 0; if flow exceeds new cap, reduce flow on (v, t)
            and add returned flow to excess[v]!
        """
        for v, new_c in new_src_caps.items():
            e = self.adj[self.s][self.edge_map[(self.s, v)]]
            delta = new_c - e[3]
            assert delta >= -1e-12, "GGT89 requires source capacities non-decreasing!"
            e[3] = new_c
            if delta > 1e-12:
                if self.h[self.s] > self.h[v]:
                    # Immediately saturate to maintain valid distance labeling!
                    self.adj[v][e[2]][1] += delta
                    self.excess[v] += delta
                    self.excess[self.s] -= delta
                    self.sat_pushes += 1
                else:
                    e[1] += delta

        for v, new_c in new_snk_caps.items():
            e = self.adj[v][self.edge_map[(v, self.t)]]
            old_c = e[3]
            delta = old_c - new_c
            assert delta >= -1e-12, "GGT89 requires sink capacities non-increasing!"
            e[3] = new_c
            if delta > 1e-12:
                flow_on_e = old_c - e[1]
                if flow_on_e > new_c:
                    excess_back = flow_on_e - new_c
                    e[1] = 0.0
                    self.adj[self.t][e[2]][1] = new_c
                    self.excess[v] += excess_back
                    self.excess[self.t] -= excess_back
                else:
                    e[1] -= delta

    def run_to_max_preflow(self):
        """Run Highest-Label Push-Relabel until no active vertex has h[u] < n."""
        cur = [0] * self.n
        while True:
            # Pick highest-label active node with h[u] < n
            u = -1
            best_h = -1
            for v in range(self.n):
                if v != self.s and v != self.t and self.excess[v] > 1e-12 and self.h[v] < self.n:
                    if self.h[v] > best_h:
                        best_h = self.h[v]
                        u = v
            if u == -1:
                break
            # Discharge u
            while self.excess[u] > 1e-12 and self.h[u] < self.n:
                if cur[u] < len(self.adj[u]):
                    e = self.adj[u][cur[u]]
                    v, cap, rev, _ = e
                    self.scan_ops += 1
                    if cap > 1e-12 and self.h[u] == self.h[v] + 1:
                        push = min(self.excess[u], cap)
                        e[1] -= push
                        self.adj[v][rev][1] += push
                        self.excess[u] -= push
                        self.excess[v] += push
                        if e[1] <= 1e-12:
                            self.sat_pushes += 1
                        else:
                            self.nonsat_pushes += 1
                    else:
                        cur[u] += 1
                else:
                    # Relabel u (strictly monotone height increase!)
                    min_h = 10**9
                    for v, cap, _, _ in self.adj[u]:
                        self.scan_ops += 1
                        if cap > 1e-12 and self.h[v] < min_h:
                            min_h = self.h[v]
                    old_h = self.h[u]
                    self.h[u] = min_h + 1 if min_h < 10**9 else self.n
                    assert self.h[u] > old_h, "Height must strictly increase on relabel!"
                    self.relabels += 1
                    cur[u] = 0

        # Compute min-cut source side S (vertices reachable from s in residual graph?
        # With max-preflow, t-side T = vertices that can reach t in residual graph; S = V \ T!)
        can_reach_t = [False] * self.n
        can_reach_t[self.t] = True
        q = deque([self.t])
        while q:
            w = q.popleft()
            for u, _, rev, _ in self.adj[w]:
                if not can_reach_t[u] and self.adj[u][rev][1] > 1e-12:
                    can_reach_t[u] = True
                    q.append(u)
        S = {v for v in range(self.n) if not can_reach_t[v]}
        return self.excess[self.t], S


def part_i3_ggt89_and_push_relabel():
    print("\n" + "=" * 102)
    print("PART I.3: GGT89 NESTED PARAMETRIC MAX-FLOW (K = n BREAKPOINTS) & MONOTONE PUSH-RELABEL AUDIT")
    print("=" * 102)
    print(f"{'Parametric Graph':<26} {'n':>4} {'m':>5} {'K':>4} | {'Nested?':>7} {'HiGHS':>6} | "
          f"{'1x PR Ops':>10} {'GGT K-cut Ops':>13} {'Ratio':>6} | {'SatPush(Del)':>12} {'Relabels':>8}")
    print("-" * 102)

    for L in [3, 4, 5]:
        # Build 3D Grid internal graph with parametric source/sink arcs:
        # s -> every interior node v with cap lambda * w_s(v), every interior node v -> t with cap (1 - lambda) * w_t(v)
        rng = random.Random(777 + L)
        nv_grid = L * L * L
        s, t = nv_grid, nv_grid + 1
        n = nv_grid + 2
        internal_edges = []

        def vid(x, y, z):
            return (x * L + y) * L + z

        for x in range(L):
            for y in range(L):
                for z in range(L):
                    u = vid(x, y, z)
                    for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                        nx, ny, nz = x + dx, y + dy, z + dz
                        if nx < L and ny < L and nz < L:
                            c = float(rng.randint(1, 3))
                            internal_edges.append((u, vid(nx, ny, nz), c))
                            internal_edges.append((vid(nx, ny, nz), u, c))

        w_s = {v: float(rng.randint(1, 5)) for v in range(nv_grid)}
        w_t = {v: float(rng.randint(1, 5)) for v in range(nv_grid)}

        K = nv_grid  # K = Theta(n) parametric breakpoints!
        lambdas = np.linspace(0.05, 0.95, K)

        # (a) Run GGT89 warm-started across ALL K breakpoints!
        ggt = PushRelabelGGT(n, s, t)
        for u, v, c in internal_edges:
            ggt.add_edge(u, v, c)
        for v in range(nv_grid):
            ggt.add_edge(s, v, lambdas[0] * w_s[v])
            ggt.add_edge(v, t, (1.0 - lambdas[0]) * w_t[v])
        ggt.init_preflow()

        prev_S = set()
        nested_ok = True
        max_err = 0.0
        check_indices = {0, K // 4, K // 2, (3 * K) // 4, K - 1}

        for ki, lam in enumerate(lambdas):
            if ki > 0:
                ggt.update_parametric(
                    {v: lam * w_s[v] for v in range(nv_grid)},
                    {v: (1.0 - lam) * w_t[v] for v in range(nv_grid)},
                )
            val, S = ggt.run_to_max_preflow()
            if not prev_S.issubset(S):
                nested_ok = False
            prev_S = S
            if ki in check_indices:
                # Cross-check exact cut value against HiGHS!
                cur_edges = list(internal_edges)
                for v in range(nv_grid):
                    cur_edges.append((s, v, lam * w_s[v]))
                    cur_edges.append((v, t, (1.0 - lam) * w_t[v]))
                f_ref = highs_max_flow(n, cur_edges, s, t)
                max_err = max(max_err, abs(val - f_ref))

        # (b) Compare against a SINGLE cold-start Push-Relabel at midpoint lambda = 0.5
        lam_mid = 0.5
        single = PushRelabelGGT(n, s, t)
        for u, v, c in internal_edges:
            single.add_edge(u, v, c)
        for v in range(nv_grid):
            single.add_edge(s, v, lam_mid * w_s[v])
            single.add_edge(v, t, (1.0 - lam_mid) * w_t[v])
        single.init_preflow()
        single.run_to_max_preflow()

        m_tot = len(internal_edges) + 2 * nv_grid
        print(f"{f'Param 3D Grid(L={L})':<26} {n:>4} {m_tot:>5} {K:>4} | {str(nested_ok):>7} {max_err:>6.1e} | "
              f"{single.scan_ops:>10d} {ggt.scan_ops:>13d} {ggt.scan_ops/max(1, single.scan_ops):>5.2f}x | "
              f"{ggt.sat_pushes:>12d} {ggt.relabels:>8d}")


if __name__ == "__main__":
    part_i1_gk_dual_check()
    part_i1_general_graphs_dual_check()
    part_i2_incremental_arrivals()
    part_i3_ggt89_and_push_relabel()
