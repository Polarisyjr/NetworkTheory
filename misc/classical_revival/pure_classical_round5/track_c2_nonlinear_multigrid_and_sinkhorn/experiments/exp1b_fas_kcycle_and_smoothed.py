"""
Part I Experiment 1B:
Upgraded 1977 Brandt Nonlinear FAS with:
  1. Single-pass saturation-aware pairwise aggregation (gentler coarsening, protects cuts),
  2. Smoothed Prolongation e_sm = (I - omega D_w^{-1} L_w) P e_c (turns step functions into linear ramps!),
  3. Over-relaxation line search (alpha in (0, 4.0], recovering Braess 1995 optimal scaling!),
  4. Notay (2010) Nonlinear K-cycle (adaptive 2-call Krylov/over-relaxed coarse recursion),
  5. Comparison against Linear AMG-K-cycle PCG Newton AND Direct Exact Newton!

Zero CKLPGS22, zero expanders, zero dynamic spanners. Exact O(m) Work-Unit (WU) accounting!
"""

import math
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from flow_benchmarks import (
    exact_max_flow,
    best_level_set_cut,
    build_graph_arrays,
    dual_eval,
    dual_obj_only,
    dual_flow_grad_only,
    solve_laplacian_fixed_s,
    build_compact_rc_ladder,
    build_h5_fwd_rc_ladder,
    build_nested_diamond,
    build_serial_bottleneck,
    build_dinic_tower,
    build_3d_grid,
    build_diode_domino,
)
from exp1_nonlinear_multigrid_fas import (
    WorkCounter,
    build_color_schedule,
    colored_ngs_sweep,
    coarsen_minty_graph,
    solve_coarsest_minty,
    evaluate_metrics,
    run_direct_newton,
)


def smooth_prolongation_vec(e_f, u_arr, v_arr, w_arr, s, omega=0.67, steps=1):
    """
    1-step weighted damped Jacobi smoothing of prolongated correction:
      e <- e - omega * D_w^{-1} (L_w e), keeping e[s] = 0.
    Turns piecewise-constant step jumps across aggregate boundaries into smooth linear ramps!
    Strictly O(m) vectorized work!
    """
    n = len(e_f)
    diag = np.zeros(n, dtype=np.float64)
    np.add.at(diag, u_arr, w_arr)
    np.add.at(diag, v_arr, w_arr)
    inv_diag = 1.0 / np.maximum(diag, 1e-30)
    inv_diag[s] = 0.0

    e = e_f.copy()
    e[s] = 0.0
    for _ in range(steps):
        diff = e[v_arr] - e[u_arr]
        wf = w_arr * diff
        Le = np.zeros(n, dtype=np.float64)
        np.add.at(Le, v_arr, wf)
        np.add.at(Le, u_arr, -wf)
        e = e - omega * inv_diag * Le
        e[s] = 0.0
    return e


def overrelaxed_line_search(phi, e_dir, obj0, slope, u_arr, v_arr, caps, d, q, eps_back, delta, wc, max_alpha=3.5):
    """
    Exact-ish 1D line search allowing Braess over-relaxation alpha in (0, max_alpha].
    Starts at alpha=1.0; if decreasing well, tries alpha=1.8, 2.5 to capture Braess factor;
    if increasing, backtracks by 0.5. Strictly O(m) per eval, billed to wc!
    """
    m = len(u_arr)
    if slope >= -1e-20:
        return phi, 0.0

    # Try alpha = 1.0 first
    cand1 = phi + e_dir
    obj1 = dual_obj_only(cand1, u_arr, v_arr, caps, d, q, eps_back, delta)
    wc.add(m, 0.5)

    if obj1 <= obj0 + 1e-4 * slope:
        best_alpha = 1.0
        best_obj = obj1
        best_phi = cand1
        # Try over-relaxation steps (Braess factor ~1.6 - 2.4 for piecewise-constant aggregation!)
        for a_try in (1.7, 2.4, 3.2):
            if a_try > max_alpha:
                break
            cand = phi + a_try * e_dir
            o_try = dual_obj_only(cand, u_arr, v_arr, caps, d, q, eps_back, delta)
            wc.add(m, 0.5)
            if o_try < best_obj:
                best_obj = o_try
                best_alpha = a_try
                best_phi = cand
            else:
                break
        return best_phi, best_alpha

    # Backtrack
    alpha = 0.5
    for _ in range(18):
        cand = phi + alpha * e_dir
        o_try = dual_obj_only(cand, u_arr, v_arr, caps, d, q, eps_back, delta)
        wc.add(m, 0.5)
        if o_try <= obj0 + 1e-4 * alpha * slope:
            return cand, alpha
        alpha *= 0.5
    return phi, 0.0


def fas_k_cycle(
    phi, n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta,
    wc, schedule=None, k_calls=2, nu1=2, nu2=2, n_coarse=24, depth=0, max_depth=16,
    double_pass=False, smooth_p=True
):
    """
    Brandt (1977) Nonlinear FAS + Notay (2010) Nonlinear K-cycle + Smoothed Prolongation.
    - k_calls=1: V-cycle with smoothed prolongation & Braess over-relaxation
    - k_calls=2: Adaptive K-cycle (2nd coarse call only if coarse residual didn't drop by 4x!)
    Strictly ZERO fine/intermediate linear Laplacian solves!
    """
    m = len(u_arr)
    phi = phi.copy()
    phi -= phi[s]

    if n <= n_coarse or depth >= max_depth or m == 0:
        phi = solve_coarsest_minty(phi, n, u_arr, v_arr, caps, d, s, q, eps_back, delta)
        wc.add(m, 4.0)
        return phi

    if schedule is None:
        schedule = build_color_schedule(n, u_arr, v_arr, s)

    # 1. Pre-smooth
    for _ in range(nu1):
        colored_ngs_sweep(phi, u_arr, v_arr, caps, d, q, eps_back, delta, schedule, n_local_newton=2)
        wc.add(m, 1.0)

    # 2. Fine gradient & nonlinear weights
    obj_f, grad_f, w_f, _ = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
    wc.add(m, 1.0)

    # 3. Saturation-aware adaptive aggregation (exact coarse Minty network!)
    agg, n_c, u_c, v_c, caps_c, s_c, t_c = coarsen_minty_graph(
        n, u_arr, v_arr, caps, w_f, s, t, double_pass=double_pass, theta=0.25
    )
    wc.add(m, 0.5)

    if n_c >= int(0.88 * n):
        for _ in range(nu2):
            colored_ngs_sweep(phi, u_arr, v_arr, caps, d, q, eps_back, delta, schedule, n_local_newton=2)
            wc.add(m, 1.0)
        return phi

    # 4. Brandt FAS restriction
    agg_counts = np.bincount(agg, minlength=n_c).astype(np.float64)
    phi_c0 = np.bincount(agg, weights=phi, minlength=n_c) / np.maximum(agg_counts, 1.0)
    phi_c0 -= phi_c0[s_c]

    r_c = -np.bincount(agg, weights=grad_f, minlength=n_c)
    nc_val, _ = dual_flow_grad_only(phi_c0, u_c, v_c, caps_c, np.zeros(n_c), q, eps_back, delta)
    wc.add(len(u_c), 0.5)
    d_c_fas = nc_val + r_c
    d_c_fas[s_c] -= np.sum(d_c_fas)

    # 5. Adaptive K-cycle coarse solve
    sched_c = build_color_schedule(n_c, u_c, v_c, s_c) if n_c > n_coarse else None
    r_c_norm0 = float(np.linalg.norm(r_c, ord=1))

    phi_c = fas_k_cycle(
        phi_c0, n_c, u_c, v_c, caps_c, d_c_fas, s_c, t_c, q, eps_back, delta,
        wc, schedule=sched_c, k_calls=k_calls, nu1=nu1, nu2=nu2,
        n_coarse=n_coarse, depth=depth + 1, max_depth=max_depth,
        double_pass=double_pass, smooth_p=smooth_p
    )

    if k_calls >= 2 and n_c > n_coarse and r_c_norm0 > 1e-14:
        # Check coarse residual; do 2nd recursive call only if reduction < 4x (Notay K-cycle rule!)
        gc1, _ = dual_flow_grad_only(phi_c, u_c, v_c, caps_c, d_c_fas, q, eps_back, delta)
        wc.add(len(u_c), 0.5)
        if float(np.linalg.norm(gc1, ord=1)) > 0.25 * r_c_norm0:
            phi_c = fas_k_cycle(
                phi_c, n_c, u_c, v_c, caps_c, d_c_fas, s_c, t_c, q, eps_back, delta,
                wc, schedule=sched_c, k_calls=k_calls, nu1=nu1, nu2=nu2,
                n_coarse=n_coarse, depth=depth + 1, max_depth=max_depth,
                double_pass=double_pass, smooth_p=smooth_p
            )

    # 6. Smoothed prolongation + Braess over-relaxed line search
    e_c = phi_c - phi_c0
    e_c -= e_c[s_c]
    e_raw = e_c[agg]
    e_raw[s] = 0.0

    if smooth_p:
        e_sm = smooth_prolongation_vec(e_raw, u_arr, v_arr, w_f, s, omega=0.67, steps=1)
        wc.add(m, 0.5)
        slope_sm = float(np.dot(grad_f, e_sm))
        slope_raw = float(np.dot(grad_f, e_raw))
        if slope_sm < 0.5 * slope_raw and slope_sm < -1e-20:
            e_dir, slope = e_sm, slope_sm
        else:
            e_dir, slope = e_raw, slope_raw
    else:
        e_dir, slope = e_raw, float(np.dot(grad_f, e_raw))

    phi, _ = overrelaxed_line_search(phi, e_dir, obj_f, slope, u_arr, v_arr, caps, d, q, eps_back, delta, wc)

    # 7. Post-smooth
    for _ in range(nu2):
        colored_ngs_sweep(phi, u_arr, v_arr, caps, d, q, eps_back, delta, schedule, n_local_newton=2)
        wc.add(m, 1.0)

    phi -= phi[s]
    return phi


def run_fas_k(n, edges, s, t, F_target, k_calls=2, double_pass=False, smooth_p=True, max_cycles=80, cap_norm_eps=False):
    m = len(edges)
    u_arr, v_arr, caps, _ = build_graph_arrays(n, edges)
    d = np.zeros(n)
    d[t] = F_target
    d[s] = -F_target
    p = max(4.0, math.ceil(math.log2(max(4, m))) + 2.0)
    q = p / (p - 1.0)
    u_ratio = float(np.max(caps) / max(np.min(caps), 1e-12)) if cap_norm_eps else 1.0
    eps_back = 1.0 / (8.0 * m * u_ratio)
    delta = 1e-7

    wc = WorkCounter(m)
    schedule = build_color_schedule(n, u_arr, v_arr, s)
    phi = np.zeros(n)

    cut_c = flow_c = tight_c = None
    flow_wu = tight_wu = None

    for cyc in range(max_cycles + 1):
        _, grad, _, f_flow = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
        res, cong, neg, is_cut = evaluate_metrics(n, edges, phi, grad, f_flow, caps, s, t, F_target)
        if cut_c is None and is_cut:
            cut_c = cyc
        if flow_c is None and res < 1e-2 and cong <= 2.0 and neg <= 0.1:
            flow_c, flow_wu = cyc, wc.wu
        if tight_c is None and res < 1e-4 and cong <= 2.0 and neg <= 0.05:
            tight_c, tight_wu = cyc, wc.wu
            break
        if cyc == max_cycles:
            break
        phi = fas_k_cycle(
            phi, n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta,
            wc, schedule=schedule, k_calls=k_calls, nu1=2, nu2=2,
            double_pass=double_pass, smooth_p=smooth_p
        )

    return {
        "cut_c": cut_c, "flow_c": flow_c, "tight_c": tight_c,
        "flow_wu": flow_wu, "tight_wu": tight_wu,
        "res": res, "cong": cong, "neg": neg, "tot_wu": wc.wu,
    }


# ---------------------------------------------------------------------------
# Notay (2010) Linear AMG K-Cycle inside Flexible CG (FCG) for Newton!
# ---------------------------------------------------------------------------
def build_linear_amg_hierarchy_single(n, u_arr, v_arr, w_arr, s, t, n_coarse=32, max_depth=16):
    levels = []
    cur_n, cur_u, cur_v, cur_w, cur_s, cur_t = n, u_arr, v_arr, w_arr, s, t
    for _ in range(max_depth):
        m = len(cur_u)
        rows = np.concatenate([np.arange(m, dtype=np.int64), np.arange(m, dtype=np.int64)])
        cols = np.concatenate([cur_v, cur_u])
        vals = np.concatenate([np.ones(m, dtype=np.float64), -np.ones(m, dtype=np.float64)])
        B = sp.csr_matrix((vals, (rows, cols)), shape=(m, cur_n))
        L = (B.T.multiply(cur_w)).dot(B).tocsr()
        diag = L.diagonal().copy()
        diag[cur_s] = 1.0
        inv_diag = 1.0 / np.maximum(diag, 1e-20)
        inv_diag[cur_s] = 0.0

        if cur_n <= n_coarse or m == 0:
            mask = np.ones(cur_n, dtype=bool)
            mask[cur_s] = False
            L_red = (L[mask][:, mask] + 1e-12 * sp.eye(cur_n - 1, format="csc")).tocsc()
            lu = spla.splu(L_red)
            levels.append({"n": cur_n, "m": m, "L": L, "s": cur_s, "inv_diag": inv_diag, "lu": lu, "mask": mask})
            break

        agg, n_c, u_c, v_c, w_c, s_c, t_c = coarsen_minty_graph(
            cur_n, cur_u, cur_v, cur_w, cur_w, cur_s, cur_t, double_pass=True, theta=0.25
        )
        if n_c >= int(0.88 * cur_n):
            mask = np.ones(cur_n, dtype=bool)
            mask[cur_s] = False
            L_red = (L[mask][:, mask] + 1e-12 * sp.eye(cur_n - 1, format="csc")).tocsc()
            lu = spla.splu(L_red)
            levels.append({"n": cur_n, "m": m, "L": L, "s": cur_s, "inv_diag": inv_diag, "lu": lu, "mask": mask})
            break

        levels.append({"n": cur_n, "m": m, "L": L, "s": cur_s, "inv_diag": inv_diag, "agg": agg, "n_c": n_c, "s_c": s_c})
        cur_n, cur_u, cur_v, cur_w, cur_s, cur_t = n_c, u_c, v_c, w_c, s_c, t_c
    else:
        m = len(cur_u)
        rows = np.concatenate([np.arange(m, dtype=np.int64), np.arange(m, dtype=np.int64)])
        cols = np.concatenate([cur_v, cur_u])
        vals = np.concatenate([np.ones(m, dtype=np.float64), -np.ones(m, dtype=np.float64)])
        B = sp.csr_matrix((vals, (rows, cols)), shape=(m, cur_n))
        L = (B.T.multiply(cur_w)).dot(B).tocsr()
        mask = np.ones(cur_n, dtype=bool)
        mask[cur_s] = False
        L_red = (L[mask][:, mask] + 1e-12 * sp.eye(cur_n - 1, format="csc")).tocsc()
        lu = spla.splu(L_red)
        levels.append({"n": cur_n, "m": m, "L": L, "s": cur_s, "inv_diag": np.zeros(cur_n), "lu": lu, "mask": mask})
    return levels


def linear_amg_kcycle(levels, rhs, wc, lvl=0, omega=0.67, nu=2):
    """Notay (2010) AGMG K-cycle: 2-step FCG acceleration at every coarse level!"""
    lv = levels[lvl]
    n = lv["n"]
    s = lv["s"]
    L = lv["L"]
    if "lu" in lv:
        x = np.zeros(n)
        x[lv["mask"]] = lv["lu"].solve(rhs[lv["mask"]])
        wc.add(lv["m"], 2.0)
        return x

    inv_d = lv["inv_diag"]
    x = np.zeros(n)
    for _ in range(nu):
        r = rhs - L.dot(x)
        r[s] = 0.0
        x += omega * inv_d * r
        wc.add(lv["m"], 1.0)

    r = rhs - L.dot(x)
    r[s] = 0.0
    wc.add(lv["m"], 1.0)

    agg = lv["agg"]
    r_c = np.bincount(agg, weights=r, minlength=lv["n_c"])
    r_c[lv["s_c"]] = 0.0

    # Notay K-cycle: 2-step FCG on coarse level!
    L_c = levels[lvl + 1]["L"]
    s_c = lv["s_c"]
    m_c = levels[lvl + 1]["m"]

    c1 = linear_amg_kcycle(levels, r_c, wc, lvl=lvl + 1, omega=omega, nu=nu)
    c1[s_c] = 0.0
    v1 = L_c.dot(c1)
    v1[s_c] = 0.0
    wc.add(m_c, 1.0)
    rho1 = float(np.dot(c1, v1))
    alpha1 = float(np.dot(c1, r_c))

    if rho1 <= 1e-30:
        e_c = np.zeros(lv["n_c"])
    else:
        t_c = r_c - (alpha1 / rho1) * v1
        if float(np.linalg.norm(t_c)) <= 0.25 * float(np.linalg.norm(r_c)) or "lu" in levels[lvl + 1]:
            e_c = (alpha1 / rho1) * c1
        else:
            c2 = linear_amg_kcycle(levels, t_c, wc, lvl=lvl + 1, omega=omega, nu=nu)
            c2[s_c] = 0.0
            v2 = L_c.dot(c2)
            v2[s_c] = 0.0
            wc.add(m_c, 1.0)
            gamma = float(np.dot(c2, v1))
            beta = float(np.dot(c2, v2))
            alpha2 = float(np.dot(c2, t_c))
            denom = beta - (gamma * gamma) / rho1
            if denom > 1e-30:
                nu_coeff = alpha2 / denom
                e_c = (alpha1 / rho1 - nu_coeff * gamma / rho1) * c1 + nu_coeff * c2
            else:
                e_c = (alpha1 / rho1) * c1

    e_c -= e_c[s_c]
    x += e_c[agg]
    x[s] = 0.0

    for _ in range(nu):
        r = rhs - L.dot(x)
        r[s] = 0.0
        x += omega * inv_d * r
        wc.add(lv["m"], 1.0)
    return x


def amg_k_fcg_solve(levels, rhs, wc, tol=1e-2, max_it=30):
    """Flexible CG (Notay 2000) preconditioned by Notay K-cycle (level-independent O(1) iters!)."""
    lv0 = levels[0]
    L = lv0["L"]
    s = lv0["s"]
    b = rhs.copy()
    b[s] = 0.0
    b_norm = float(np.linalg.norm(b))
    if b_norm < 1e-18:
        return np.zeros(lv0["n"]), 0

    x = np.zeros(lv0["n"])
    r = b.copy()
    d_hist = []
    Ld_hist = []
    dLd_hist = []
    iters = 0

    for it in range(1, max_it + 1):
        iters = it
        z = linear_amg_kcycle(levels, r, wc, lvl=0)
        z[s] = 0.0
        d = z.copy()
        # Orthogonalize against last 5 directions (truncated FCG(5))
        for dk, Ldk, dLdk in zip(d_hist[-5:], Ld_hist[-5:], dLd_hist[-5:]):
            d -= (float(np.dot(z, Ldk)) / dLdk) * dk
        Ld = L.dot(d)
        Ld[s] = 0.0
        wc.add(lv0["m"], 1.0)
        dLd = float(np.dot(d, Ld))
        if dLd <= 1e-30:
            break
        alpha = float(np.dot(d, r)) / dLd
        x += alpha * d
        r -= alpha * Ld
        d_hist.append(d)
        Ld_hist.append(Ld)
        dLd_hist.append(dLd)
        if float(np.linalg.norm(r)) <= tol * b_norm:
            break
    x[s] = 0.0
    return x, iters


def run_amg_k_newton(n, edges, s, t, F_target, max_iters=80, cap_norm_eps=False):
    m = len(edges)
    u_arr, v_arr, caps, _ = build_graph_arrays(n, edges)
    d = np.zeros(n)
    d[t] = F_target
    d[s] = -F_target
    p = max(4.0, math.ceil(math.log2(max(4, m))) + 2.0)
    q = p / (p - 1.0)
    u_ratio = float(np.max(caps) / max(np.min(caps), 1e-12)) if cap_norm_eps else 1.0
    eps_back = 1.0 / (8.0 * m * u_ratio)
    delta = 1e-7

    wc = WorkCounter(m)
    phi = np.zeros(n)
    cut_i = flow_i = tight_i = None
    flow_wu = tight_wu = None
    tot_cg = 0

    for it in range(max_iters + 1):
        obj, grad, w, f_flow = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
        wc.add(m, 1.0)
        res, cong, neg, is_cut = evaluate_metrics(n, edges, phi, grad, f_flow, caps, s, t, F_target)
        if cut_i is None and is_cut:
            cut_i = it
        if flow_i is None and res < 1e-2 and cong <= 2.0 and neg <= 0.1:
            flow_i, flow_wu = it, wc.wu
        if tight_i is None and res < 1e-4 and cong <= 2.0 and neg <= 0.05:
            tight_i, tight_wu = it, wc.wu
            break
        if it == max_iters:
            break
        levels = build_linear_amg_hierarchy_single(n, u_arr, v_arr, w, s, t)
        wc.add(m, 1.0)
        step, n_cg = amg_k_fcg_solve(levels, -grad, wc, tol=1e-2, max_it=30)
        tot_cg += n_cg
        g_dot_s = float(np.dot(grad, step))
        if g_dot_s >= 0:
            break
        alpha = 1.0
        for _ in range(25):
            phi_new = phi + alpha * step
            obj_new = dual_obj_only(phi_new, u_arr, v_arr, caps, d, q, eps_back, delta)
            wc.add(m, 0.5)
            if obj_new <= obj + 1e-4 * alpha * g_dot_s:
                phi = phi_new
                break
            alpha *= 0.5
        else:
            phi = phi + alpha * step
    return {
        "cut_i": cut_i, "flow_i": flow_i, "tight_i": tight_i,
        "flow_wu": flow_wu, "tight_wu": tight_wu,
        "cg_avg": tot_cg / max(1, (tight_i or flow_i or max_iters)),
        "res": res, "cong": cong, "neg": neg, "tot_wu": wc.wu,
    }


def fmt(v, flt=False):
    if v is None:
        return "FAIL"
    return f"{v:.0f}" if flt else f"{v}"


def main():
    cases = [
        ("CompactRC(16)", build_compact_rc_ladder(16), False),
        ("CompactRC(32)", build_compact_rc_ladder(32), False),
        ("CompactRC(64)", build_compact_rc_ladder(64), False),
        ("CompactRC(128)", build_compact_rc_ladder(128), False),
        ("H5_fwd_rc(8)", build_h5_fwd_rc_ladder(8), False),
        ("H5_fwd_rc(12)", build_h5_fwd_rc_ladder(12), False),
        ("H5_fwd_rc(16)", build_h5_fwd_rc_ladder(16), False),
        ("NestedDiamond(16)", build_nested_diamond(16), False),
        ("NestedDiamond(32)", build_nested_diamond(32), False),
        ("NestedDiamond(64)", build_nested_diamond(64), False),
        ("SerialBottle(16)", build_serial_bottleneck(16), False),
        ("SerialBottle(32)", build_serial_bottleneck(32), False),
        ("SerialBottle(64)", build_serial_bottleneck(64), False),
        ("DinicTower(8)", build_dinic_tower(8), False),
        ("DinicTower(16)", build_dinic_tower(16), False),
        ("DinicTower(24)", build_dinic_tower(24), False),
        ("3DGrid_unit(4)", build_3d_grid(4, False), False),
        ("3DGrid_unit(6)", build_3d_grid(6, False), False),
        ("3DGrid_unit(8)", build_3d_grid(8, False), False),
        ("3DGrid_unit(10)", build_3d_grid(10, False), False),
        ("3DGrid_rand(4)", build_3d_grid(4, True), False),
        ("3DGrid_rand(6)", build_3d_grid(6, True), False),
        ("3DGrid_rand(8)", build_3d_grid(8, True), False),
        ("3DGrid_rand(10)", build_3d_grid(10, True), False),
        ("DiodeDomino(16)*", build_diode_domino(16), True),
        ("DiodeDomino(32)*", build_diode_domino(32), True),
        ("DiodeDomino(64)*", build_diode_domino(64), True),
    ]

    hdr = (
        f"{'Instance':18s} {'n':>5s} {'m':>5s} {'F*':>5s} | "
        f"{'Newt(F/T)':>9s} | "
        f"{'FAS-Vsm(F/T)[WU]':>17s} | "
        f"{'FAS-Ksm(F/T)[WU]':>17s} | "
        f"{'AMG-K-Newt(F/T)[WU,cg]':>24s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for name, (n, edges, s, t), cap_norm in cases:
        t0 = time.time()
        F_star = exact_max_flow(n, edges, s, t)
        # Note: for DiodeDomino*, use cap_norm_eps=True in Newton too? Let's keep direct newton standard unless cap_norm
        r_newt = run_direct_newton(n, edges, s, t, F_star, max_iters=80) if not cap_norm else {"flow": "-", "tight": "-"}
        r_vsm = run_fas_k(n, edges, s, t, F_star, k_calls=1, double_pass=True, smooth_p=True, max_cycles=80, cap_norm_eps=cap_norm)
        r_ksm = run_fas_k(n, edges, s, t, F_star, k_calls=2, double_pass=True, smooth_p=True, max_cycles=50, cap_norm_eps=cap_norm)
        r_amgk = run_amg_k_newton(n, edges, s, t, F_star, max_iters=60, cap_norm_eps=cap_norm)

        s_newt = f"{fmt(r_newt['flow'])}/{fmt(r_newt['tight'])}"
        s_vsm = f"{fmt(r_vsm['flow_c'])}/{fmt(r_vsm['tight_c'])}[{fmt(r_vsm['flow_wu'], True)}]"
        s_ksm = f"{fmt(r_ksm['flow_c'])}/{fmt(r_ksm['tight_c'])}[{fmt(r_ksm['flow_wu'], True)}]"
        s_amgk = f"{fmt(r_amgk['flow_i'])}/{fmt(r_amgk['tight_i'])}[{fmt(r_amgk['flow_wu'], True)},{r_amgk['cg_avg']:.1f}]"

        dt = time.time() - t0
        print(
            f"{name:18s} {n:5d} {len(edges):5d} {F_star:5.0f} | "
            f"{s_newt:>9s} | {s_vsm:>17s} | {s_ksm:>17s} | {s_amgk:>24s}  ({dt:.1f}s)",
            flush=True,
        )


if __name__ == "__main__":
    main()
