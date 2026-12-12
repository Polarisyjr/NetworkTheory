#!/usr/bin/env python3
"""
Phase 23 Sprint — PURE-NUMPY GENERAL-GRAPH EXECUTIONER FOR ESCAPE ROUTE B:
Tests whether `B3_OneSidedSign_k` (symmetric BoxQuad + sign-fixed-point unclamping) and
`B5_OneSidedLap_k` (pure symmetric Laplacian + sign-fixed-point unclamping) can actually
simulate `B1_AsymBoxQuad` (our provable O(log(mUW)) one-sided directed residual majorizer) on:
  1. `WheatstoneCascade(r)` — r chained 4-vertex Directed Wheatstone gadgets where ANY
     undirected/symmetric solve routes BACKWARD through the middle forward edge (a_j -> b_j)!
  2. `BackShortcutChain(r)` — forward path v_0 -> ... -> v_r with backward 2-hop shortcuts
     at tiny initial flow f_0 = 0.001 (backward slack 1000x smaller than forward slack)!
  3. `DirGridMF(k x k)` — directed k x k grid max-flow (with 2 edge-disjoint s-t paths +
     interior mesh)!
"""
import math
import numpy as np


def build_directed_wheatstone_cascade(r):
    """
    Chain r Directed Wheatstone gadgets from v_0 to v_r, plus return edge v_r -> v_0 (cost -1, cap 2).
    In gadget j:
      - Legal directed path: s_j -> a1 -> a_j -> b_j -> b1 -> t_j (5 hops, cap 2.0, cost 0.0)
      - Illegal backward shortcuts: b_j -> s_j and t_j -> a_j (1 hop each, cap 2.0, cost 0.0)
    Undirectedly, s_j <- b_j <- a_j <- t_j is 3 hops (REVERSING a_j -> b_j!) vs 5 hops forward!
    Exact optimal cost: F_star = -2.0 (sends 2.0 along the 5-hop directed forward path).
    """
    n = 5 * r + 1
    edges = []
    for j in range(r):
        sj, a1, aj, bj, b1, tj = 5 * j, 5 * j + 1, 5 * j + 2, 5 * j + 3, 5 * j + 4, 5 * (j + 1)
        edges.append((sj, a1, 2.0, 0.0, 0.002))
        edges.append((a1, aj, 2.0, 0.0, 0.002))
        edges.append((aj, bj, 2.0, 0.0, 0.002))
        edges.append((bj, b1, 2.0, 0.0, 0.002))
        edges.append((b1, tj, 2.0, 0.0, 0.002))
        edges.append((bj, sj, 2.0, 0.0, 0.001))
        edges.append((tj, aj, 2.0, 0.0, 0.001))
    edges.append((5 * r, 0, 2.0, -1.0, 0.002))

    m = len(edges)
    u_arr = np.array([e[0] for e in edges])
    v_arr = np.array([e[1] for e in edges])
    cap = np.array([e[2] for e in edges], dtype=float)
    cost = np.array([e[3] for e in edges], dtype=float)
    f0 = np.array([e[4] for e in edges], dtype=float)
    for j in range(r):
        base = 7 * j
        f0[base + 0] += 0.001; f0[base + 1] += 0.001; f0[base + 2] += 0.001
        f0[base + 2] += 0.001; f0[base + 3] += 0.001; f0[base + 4] += 0.001

    B = np.zeros((m, n))
    for i in range(m):
        B[i, v_arr[i]] = 1.0
        B[i, u_arr[i]] = -1.0
    assert np.max(np.abs(B.T @ f0)) < 1e-12
    return n, m, B, cap, cost, f0, -2.0


def build_directed_shortcut_cascade(r):
    """
    `BackShortcutChain(r)`: forward path v_0 -> ... -> v_r (cap 2.0) + backward 2-hop shortcuts
    v_{j+2} -> v_j (cap 2.0, tiny flow f_0 = 0.001) + return edge v_r -> v_0 (cap 2.0, cost -1.0).
    Exact optimal cost: F_star = -2.0.
    """
    n = r + 1
    edges = []
    for j in range(r):
        edges.append((j, j + 1, 2.0, 0.0, 0.001))
    for j in range(r - 1):
        edges.append((j + 2, j, 2.0, 0.0, 0.001))
    edges.append((r, 0, 2.0, -1.0, 0.001))
    m = len(edges)
    u_arr = np.array([e[0] for e in edges])
    v_arr = np.array([e[1] for e in edges])
    cap = np.array([e[2] for e in edges], dtype=float)
    cost = np.array([e[3] for e in edges], dtype=float)
    f0 = np.array([e[4] for e in edges], dtype=float)
    for j in range(r - 1):
        f0[j] += 0.001; f0[j + 1] += 0.001
    B = np.zeros((m, n))
    for i in range(m):
        B[i, v_arr[i]] = 1.0
        B[i, u_arr[i]] = -1.0
    assert np.max(np.abs(B.T @ f0)) < 1e-12
    return n, m, B, cap, cost, f0, -2.0


def build_dir_grid_mf(k):
    """
    Directed k x k grid max-flow: unit-cap rightward & downward edges + return edge (n-1 -> 0, cap 2, cost -1).
    Exact optimal cost: F_star = -2.0 (out-degree of source = 2, in-degree of sink = 2).
    Construct strictly interior circulation f0 by pushing equal flow on all k^2 lattice paths!
    """
    n = k * k
    edges = []
    e_map = {}
    for r in range(k):
        for c in range(k):
            u = r * k + c
            if c + 1 < k:
                e_map[(u, r * k + (c + 1))] = len(edges)
                edges.append((u, r * k + (c + 1), 1.0, 0.0))
            if r + 1 < k:
                e_map[(u, (r + 1) * k + c)] = len(edges)
                edges.append((u, (r + 1) * k + c, 1.0, 0.0))
    ret_idx = len(edges)
    edges.append((n - 1, 0, 2.0, -1.0))
    m = len(edges)
    cap = np.array([e[2] for e in edges], dtype=float)
    cost = np.array([e[3] for e in edges], dtype=float)
    B = np.zeros((m, n))
    for i, (u, v, _, _) in enumerate(edges):
        B[i, v] = 1.0
        B[i, u] = -1.0

    # Build strictly interior circulation: send tiny flow 0.02/(k) along each "right-then-down-at-col-c"
    # and "down-then-right-at-row-r" path so EVERY edge has f0 in (0.01, 0.5)!
    f0 = np.zeros(m)
    w_path = 0.25 / (2 * k)
    # Path family 1: right to col c, down to row k-1, right to col k-1 (for c = 0..k-1)
    for c in range(k):
        cur_r, cur_c = 0, 0
        while cur_c < c:
            f0[e_map[(cur_r * k + cur_c, cur_r * k + cur_c + 1)]] += w_path
            cur_c += 1
        while cur_r < k - 1:
            f0[e_map[(cur_r * k + cur_c, (cur_r + 1) * k + cur_c)]] += w_path
            cur_r += 1
        while cur_c < k - 1:
            f0[e_map[(cur_r * k + cur_c, cur_r * k + cur_c + 1)]] += w_path
            cur_c += 1
        f0[ret_idx] += w_path
    # Path family 2: down to row r, right to col k-1, down to row k-1 (for r = 0..k-1)
    for r in range(k):
        cur_r, cur_c = 0, 0
        while cur_r < r:
            f0[e_map[(cur_r * k + cur_c, (cur_r + 1) * k + cur_c)]] += w_path
            cur_r += 1
        while cur_c < k - 1:
            f0[e_map[(cur_r * k + cur_c, cur_r * k + cur_c + 1)]] += w_path
            cur_c += 1
        while cur_r < k - 1:
            f0[e_map[(cur_r * k + cur_c, (cur_r + 1) * k + cur_c)]] += w_path
            cur_r += 1
        f0[ret_idx] += w_path

    assert np.all(f0 > 1e-6) and np.all(f0 < cap - 1e-6)
    assert np.max(np.abs(B.T @ f0)) < 1e-12
    return n, m, B, cap, cost, f0, -2.0


def solve_laplacian_circ(B, ng, r_vec):
    inv_r = 1.0 / np.maximum(r_vec, 1e-30)
    n = B.shape[1]
    L = (B.T * inv_r) @ B
    rhs = B.T @ (inv_r * ng)
    phi = np.zeros(n)
    phi[:-1] = np.linalg.solve(L[:-1, :-1] + 1e-15 * np.eye(n - 1), rhs[:-1])
    return 0.5 * inv_r * (ng - B @ phi)


def solve_general_pwq_admm(B, g_pos, g_neg, q_pos, q_neg, lo, hi, max_admm=350, tol=1e-6):
    m, n = B.shape
    span = np.maximum(hi - lo, 1e-12)
    rho = np.maximum(np.sqrt(np.maximum(q_pos, 1e-12) * np.maximum(q_neg, 1e-12)), 1.0 / (span ** 2))
    rho = np.clip(rho, 1e-8, 1e14)
    inv_rho = 1.0 / rho

    L = (B.T * inv_rho) @ B
    L_sub = L[:-1, :-1] + 1e-15 * np.eye(n - 1)
    # Single Cholesky factorization!
    C_chol = np.linalg.cholesky(L_sub)
    CT_chol = C_chol.T

    def proj_circ(v):
        rhs = (B.T @ v)[:-1]
        y = np.linalg.solve(C_chol, rhs)
        phi = np.zeros(n)
        phi[:-1] = np.linalg.solve(CT_chol, y)
        return v - inv_rho * (B @ phi)

    z = np.zeros(m)
    u = np.zeros(m)
    hi_p = np.maximum(0.0, hi); lo_p = np.maximum(0.0, lo)
    hi_n = np.maximum(0.0, -lo); lo_n = np.maximum(0.0, -hi)
    for k in range(max_admm):
        d = proj_circ(z - u)
        w = d + u
        z_p = np.clip((rho * w - g_pos) / (2.0 * q_pos + rho), lo_p, hi_p)
        val_p = g_pos * z_p + q_pos * z_p * z_p + 0.5 * rho * (z_p - w) ** 2
        y_n = np.clip((-rho * w - g_neg) / (2.0 * q_neg + rho), lo_n, hi_n)
        z_n = -y_n
        val_n = g_neg * y_n + q_neg * y_n * y_n + 0.5 * rho * (z_n - w) ** 2
        z_new = np.where(val_p <= val_n, z_p, z_n)
        r_p = float(np.max(np.abs(d - z_new) / span))
        r_d = float(np.max(np.abs(z_new - z) / span))
        z = z_new
        u = u + (d - z)
        if k > 20 and r_p < tol and r_d < tol:
            break
    return proj_circ(z)


def run_general_graph_routeB(n, m, B, cap, cost, f0, F_star, mode, target_gap=0.05, max_iters=180):
    f = f0.copy()
    q_coeff = 2.0 * m

    def pot_diff(fv, df):
        nf = fv + df
        gap0 = float(np.dot(cost, fv)) - F_star
        dgap = float(np.dot(cost, df))
        if gap0 + dgap <= 1e-14 or np.any(nf <= 1e-14) or np.any(nf >= cap - 1e-14):
            return float("inf")
        return q_coeff * math.log1p(dgap / gap0) + float(np.sum(-np.log((cap - nf) / (cap - fv)) - np.log(nf / fv)))

    def exact_line_search(df, clamped_1=False):
        eta_max = 1e12
        pos = df > 1e-18
        if np.any(pos):
            eta_max = min(eta_max, float(np.min((cap[pos] - f[pos]) / df[pos])))
        neg = df < -1e-18
        if np.any(neg):
            eta_max = min(eta_max, float(np.min(-f[neg] / df[neg])))
        gap0 = float(np.dot(cost, f)) - F_star
        dgap = float(np.dot(cost, df))
        if dgap < -1e-18:
            eta_max = min(eta_max, gap0 / (-dgap))
        eta_hi = min(1.0, 0.999 * eta_max) if clamped_1 else (0.999 * eta_max)
        if eta_hi <= 1e-15:
            return 0.0, 0.0
        for _ in range(30):
            if math.isfinite(pot_diff(f, eta_hi * df)):
                break
            eta_hi *= 0.5
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        a, b = 0.0, eta_hi
        x1 = b - gr * (b - a); x2 = a + gr * (b - a)
        f1 = pot_diff(f, x1 * df); f2 = pot_diff(f, x2 * df)
        for _ in range(45):
            if f1 < f2:
                b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = pot_diff(f, x1 * df)
            else:
                a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = pot_diff(f, x2 * df)
        cand = 0.5 * (a + b)
        best_eta, best_dp = 0.0, 0.0
        dp_c = pot_diff(f, cand * df)
        if dp_c < best_dp:
            best_dp, best_eta = dp_c, cand
        t_e = eta_hi
        for _ in range(35):
            dp = pot_diff(f, t_e * df)
            if dp < best_dp:
                best_dp, best_eta = dp, t_e
            t_e *= 0.5
        return best_eta, best_dp

    solved = None
    for it in range(1, max_iters + 1):
        gap = float(np.dot(cost, f)) - F_star
        if gap < target_gap:
            solved = it - 1
            break
        a_t = q_coeff / gap
        sp = np.clip(cap - f, 1e-14, 1e18)
        sm = np.clip(f, 1e-14, 1e18)
        g_full = a_t * cost + (1.0 / sp) - (1.0 / sm)
        ell = (1.0 / sp) + (1.0 / sm)

        if mode == "B0_ClampedBQ":
            d = solve_general_pwq_admm(B, g_full, -g_full, 2.0 * ell ** 2, 2.0 * ell ** 2, -0.25 / ell, 0.25 / ell)
            eta, dp = exact_line_search(d, clamped_1=True)
        elif mode == "B1_AsymBoxQuad":
            d = solve_general_pwq_admm(
                B, a_t * cost + (1.0 / sp), -a_t * cost + (1.0 / sm),
                1.0 / (sp ** 2), 1.0 / (sm ** 2), -0.25 * sm, 0.25 * sp
            )
            eta, dp = exact_line_search(d, clamped_1=True)
        elif mode == "B3_OneSidedSign_4":
            d_cur = solve_general_pwq_admm(B, g_full, -g_full, 2.0 * ell ** 2, 2.0 * ell ** 2, -0.25 / ell, 0.25 / ell)
            best_eta, best_dp = exact_line_search(d_cur, clamped_1=False)
            best_d = d_cur
            for _ in range(4):
                ell2 = np.where(d_cur > 0, 1.0 / sp, 1.0 / sm)
                g2 = a_t * cost + np.where(d_cur > 0, 1.0 / sp, -1.0 / sm)
                d_cur = solve_general_pwq_admm(B, g2, -g2, 2.0 * ell2 ** 2, 2.0 * ell2 ** 2, -0.25 / ell2, 0.25 / ell2)
                eta_k, dp_k = exact_line_search(d_cur, clamped_1=False)
                if dp_k < best_dp:
                    best_dp, best_eta, best_d = dp_k, eta_k, d_cur
            d, eta, dp = best_d, best_eta, best_dp
        elif mode == "B5_OneSidedLap_4":
            d_cur = solve_laplacian_circ(B, -g_full, ell ** 2)
            best_eta, best_dp = exact_line_search(d_cur, clamped_1=False)
            best_d = d_cur
            for _ in range(4):
                r2 = np.where(d_cur > 0, 1.0 / (sp ** 2), 1.0 / (sm ** 2))
                g2 = a_t * cost + np.where(d_cur > 0, 1.0 / sp, -1.0 / sm)
                d_cur = solve_laplacian_circ(B, -g2, r2)
                eta_k, dp_k = exact_line_search(d_cur, clamped_1=False)
                if dp_k < best_dp:
                    best_dp, best_eta, best_d = dp_k, eta_k, d_cur
            d, eta, dp = best_d, best_eta, best_dp
        else:
            raise ValueError(mode)

        if eta <= 0.0 or dp >= -1e-15:
            break
        f = f + eta * d

    gap = float(np.dot(cost, f)) - F_star
    div = float(np.max(np.abs(B.T @ f)))
    return solved, gap, div


def main():
    modes = ["B0_ClampedBQ", "B1_AsymBoxQuad", "B3_OneSidedSign_4", "B5_OneSidedLap_4"]
    hdr = f"{'Graph':>24} | {'m':>4} | " + " | ".join(f"{m:>17}" for m in modes)
    print("=== PHASE 23 GENERAL-GRAPH EXECUTIONER FOR ESCAPE ROUTE B ===")
    print(hdr); print("-" * len(hdr))

    for r in [4, 8, 12]:
        inst = build_directed_wheatstone_cascade(r)
        cells = []
        for md in modes:
            it, gap, div = run_general_graph_routeB(*inst, md, max_iters=150)
            assert div < 1e-8
            cells.append(f"{str(it):>17}")
        print(f"{f'WheatstoneCascade(r={r})':>24} | {inst[1]:4d} | " + " | ".join(cells))

    for r in [4, 8, 12, 16]:
        inst = build_directed_shortcut_cascade(r)
        cells = []
        for md in modes:
            it, gap, div = run_general_graph_routeB(*inst, md, max_iters=150)
            assert div < 1e-8
            cells.append(f"{str(it):>17}")
        print(f"{f'BackShortcutChain(r={r})':>24} | {inst[1]:4d} | " + " | ".join(cells))

    for k in [4, 6, 8]:
        inst = build_dir_grid_mf(k)
        cells = []
        for md in modes:
            it, gap, div = run_general_graph_routeB(*inst, md, max_iters=150)
            assert div < 1e-8
            cells.append(f"{str(it):>17}")
        print(f"{f'DirGridMF({k}x{k})':>24} | {inst[1]:4d} | " + " | ".join(cells))


if __name__ == "__main__":
    main()
