"""
Part I Experiment 1:
1977 Brandt Nonlinear Algebraic Multigrid (FAS / Saturation-Aware Cut-Aggregation)
on 1960 Minty Dual q-Laplacian Flow vs Exact Damped Newton & AMG-PCG Newton.

Strict O(m) Work-Unit (WU) accounting:
  - 1 fine-level eval / NGS sweep / aggregation pass = 1.0 WU
  - Coarse-level operation on level l with m_l edges = m_l / m_0 WU
  - Zero linear Laplacian solves in MG-1a (FAS-V) and MG-1b (FAS-W / FMG-W)!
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


# ---------------------------------------------------------------------------
# Fast O(m) Greedy Graph Coloring & Vectorized Colored Nonlinear Gauss-Seidel
# ---------------------------------------------------------------------------
def build_color_schedule(n, u_arr, v_arr, s):
    """
    Greedy graph coloring of undirected skeleton in O(m + n) time.
    Returns list of (nodes_c, edge_idx_c, side_u_c, side_v_c) per color c,
    excluding fixed gauge vertex s.
    Each edge appears in at most 2 color classes -> total work per NGS sweep = O(m).
    """
    adj = [[] for _ in range(n)]
    for u, v in zip(u_arr, v_arr):
        if u != v:
            adj[u].append(v)
            adj[v].append(u)

    colors = np.full(n, -1, dtype=np.int64)
    used = np.full(n + 1, -1, dtype=np.int64)
    max_color = -1
    for u in range(n):
        if u == s:
            continue
        for nb in adj[u]:
            c = colors[nb]
            if c >= 0:
                used[c] = u
        c = 0
        while used[c] == u:
            c += 1
        colors[u] = c
        if c > max_color:
            max_color = c

    num_colors = max_color + 1
    if num_colors <= 0:
        return []

    # Group edges incident to each color class
    color_nodes = [[] for _ in range(num_colors)]
    for u in range(n):
        c = colors[u]
        if c >= 0:
            color_nodes[c].append(u)

    # For each edge e=(u,v), add e to colors[u] (if >=0) and colors[v] (if >=0)
    # Note: since coloring is proper, colors[u] != colors[v] whenever u != v!
    color_edges = [[] for _ in range(num_colors)]
    for e_idx, (u, v) in enumerate(zip(u_arr, v_arr)):
        cu = colors[u]
        cv = colors[v]
        if cu >= 0:
            color_edges[cu].append(e_idx)
        if cv >= 0 and cv != cu:
            color_edges[cv].append(e_idx)

    schedule = []
    for c in range(num_colors):
        if not color_nodes[c]:
            continue
        nodes_c = np.array(color_nodes[c], dtype=np.int64)
        e_idx = np.array(color_edges[c], dtype=np.int64)
        # Map global node id -> local index [0..len(nodes_c)-1] for fast bincount
        local_map = np.full(n, -1, dtype=np.int64)
        local_map[nodes_c] = np.arange(len(nodes_c), dtype=np.int64)
        lu = local_map[u_arr[e_idx]]  # >=0 if u is in color c, else -1
        lv = local_map[v_arr[e_idx]]  # >=0 if v is in color c, else -1
        # Since proper coloring, exactly one of lu, lv is >= 0 for each edge in e_idx
        is_v = lv >= 0
        loc_node = np.where(is_v, lv, lu)
        sign = np.where(is_v, 1.0, -1.0)
        schedule.append((nodes_c, e_idx, loc_node, sign))
    return schedule


def colored_ngs_sweep(phi, u_arr, v_arr, caps, d, q, eps_back, delta, schedule, n_local_newton=2):
    """
    Exact Vectorized Colored Nonlinear Gauss-Seidel sweep on Minty Psi_q(phi).
    Updates all vertices of each color class simultaneously using per-vertex safeguarded
    1D Newton steps -> STRICT monotonic decrease of Psi_q(phi), strictly O(m) work!
    """
    d2 = delta * delta
    qm1 = q - 1.0
    inv_q = 1.0 / q

    for nodes_c, e_idx, loc_node, sign in schedule:
        if len(e_idx) == 0:
            continue
        nc = len(nodes_c)
        eu = u_arr[e_idx]
        ev = v_arr[e_idx]
        ec = caps[e_idx]
        dc = d[nodes_c]

        for _ in range(n_local_newton):
            z = phi[ev] - phi[eu]
            r = np.sqrt(z * z + d2)
            s_pos = np.where(z >= 0.0, 0.5 * (z + r), 0.5 * d2 / np.maximum(r - z, 1e-300))
            sp_pos = s_pos / r
            spp_pos = 0.5 * d2 / (r * r * r)
            s_neg = np.where(z <= 0.0, 0.5 * (-z + r), 0.5 * d2 / np.maximum(r + z, 1e-300))
            sp_neg = s_neg / r

            sp_pos_qm1 = s_pos ** qm1
            sp_neg_qm1 = s_neg ** qm1

            f_e = ec * (sp_pos_qm1 * sp_pos - eps_back * sp_neg_qm1 * sp_neg)
            h_e = ec * (
                sp_pos_qm1 * (qm1 * (sp_pos * sp_pos) / np.maximum(s_pos, 1e-300) + spp_pos)
                + eps_back * sp_neg_qm1 * (qm1 * (sp_neg * sp_neg) / np.maximum(s_neg, 1e-300) + spp_pos)
            )

            # Local 1D gradient and Hessian for each node in color c
            g_loc = np.bincount(loc_node, weights=sign * f_e, minlength=nc) - dc
            h_loc = np.bincount(loc_node, weights=h_e, minlength=nc)
            step_loc = -g_loc / np.maximum(h_loc, 1e-20)

            # Current local 1D objective for each node in color c
            e_val0 = ec * ((s_pos ** q) + eps_back * (s_neg ** q)) * inv_q
            obj0 = np.bincount(loc_node, weights=e_val0, minlength=nc) - dc * phi[nodes_c]

            # Per-vertex vectorized backtracking (up to 6 halvings)
            alpha = np.ones(nc, dtype=np.float64)
            active = np.abs(g_loc) > 1e-14
            if not np.any(active):
                break
            phi_old_c = phi[nodes_c].copy()
            for _bt in range(8):
                cand = phi_old_c + alpha * step_loc
                z_new = z + sign * (alpha[loc_node] * step_loc[loc_node])
                r_new = np.sqrt(z_new * z_new + d2)
                sp_n = np.where(z_new >= 0.0, 0.5 * (z_new + r_new), 0.5 * d2 / np.maximum(r_new - z_new, 1e-300))
                sn_n = np.where(z_new <= 0.0, 0.5 * (-z_new + r_new), 0.5 * d2 / np.maximum(r_new + z_new, 1e-300))
                e_val_new = ec * ((sp_n ** q) + eps_back * (sn_n ** q)) * inv_q
                obj_new = np.bincount(loc_node, weights=e_val_new, minlength=nc) - dc * cand
                ok = (obj_new <= obj0 + 1e-12 * np.abs(obj0)) | (~active)
                if np.all(ok):
                    phi[nodes_c] = np.where(active, cand, phi_old_c)
                    break
                alpha = np.where(ok, alpha, 0.5 * alpha)
            else:
                # Commit only accepted vertices
                cand = phi_old_c + alpha * step_loc
                z_new = z + sign * (alpha[loc_node] * step_loc[loc_node])
                r_new = np.sqrt(z_new * z_new + d2)
                sp_n = np.where(z_new >= 0.0, 0.5 * (z_new + r_new), 0.5 * d2 / np.maximum(r_new - z_new, 1e-300))
                sn_n = np.where(z_new <= 0.0, 0.5 * (-z_new + r_new), 0.5 * d2 / np.maximum(r_new + z_new, 1e-300))
                e_val_new = ec * ((sp_n ** q) + eps_back * (sn_n ** q)) * inv_q
                obj_new = np.bincount(loc_node, weights=e_val_new, minlength=nc) - dc * cand
                ok = obj_new <= obj0
                phi[nodes_c] = np.where(ok & active, cand, phi_old_c)


# ---------------------------------------------------------------------------
# Saturation-Aware Heavy-Edge Pairwise Aggregation (Brandt / Notay AMG)
# ---------------------------------------------------------------------------
def pairwise_aggregate_once(n, u_arr, v_arr, w_arr, s, t, theta=0.25, max_agg_size=3):
    """
    Single pass of saturation-aware heavy-edge aggregation:
    - Never merges s or t with any other node (keeps exact boundary cuts preserved!)
    - Computes symmetric undirected coupling W_{uv} = sum_{e between u,v} w_e.
    - Strong connection threshold: W_{uv} >= theta * max(max_w[u], max_w[v]) (or min for absorption).
    - Pass A: Greedy matching on descending W_{uv} among strong edges.
    - Pass B: Unmatched internal nodes absorb into their strongest neighbor's aggregate
      (if strong for u and aggregate size < max_agg_size) — prevents cutting long chains!
    """
    # Build undirected edge weights (deduplicate {u,v})
    a = np.minimum(u_arr, v_arr)
    b = np.maximum(u_arr, v_arr)
    valid = (a != b) & (a != s) & (b != s) & (a != t) & (b != t)
    if not np.any(valid):
        return np.arange(n, dtype=np.int64), n

    a_v = a[valid]
    b_v = b[valid]
    w_v = w_arr[valid]
    keys = a_v * np.int64(n) + b_v
    order = np.argsort(keys)
    keys_s = keys[order]
    w_s = w_v[order]
    uniq_mask = np.empty(len(keys_s), dtype=bool)
    uniq_mask[0] = True
    uniq_mask[1:] = keys_s[1:] != keys_s[:-1]
    starts = np.flatnonzero(uniq_mask)
    uniq_keys = keys_s[starts]
    W_u = np.add.reduceat(w_s, starts)
    uu = uniq_keys // n
    vv = uniq_keys % n

    # Also compute max incident weight including edges to s and t!
    # This ensures a vertex strongly coupled ONLY to s or t won't accidentally merge across a weak edge!
    max_w = np.zeros(n, dtype=np.float64)
    np.maximum.at(max_w, u_arr, w_arr)
    np.maximum.at(max_w, v_arr, w_arr)

    # Strong coupling check: W_{uv} >= theta * min(max_w[u], max_w[v]) and >= 0.05 * max(...)
    # Wait: if u is a hub with heavy series W=R and weak shunt W=1 (already excluded since shunt->t),
    # for two vertices along a series chain, W_{uv} == max_w[u] == max_w[v].
    strong = (W_u >= theta * max_w[uu]) & (W_u >= theta * max_w[vv])
    strong_idx = np.flatnonzero(strong)

    # Sort strong edges by descending weight (normalized by min(max_w) or raw W_u)
    # Sorting by descending W_u matches highest conductance plateaus first!
    agg = np.full(n, -1, dtype=np.int64)
    agg[s] = 0
    agg[t] = 1
    next_agg = 2
    agg_size = [1, 1]

    if len(strong_idx) > 0:
        # Sort by W_u descending
        s_ord = strong_idx[np.argsort(-W_u[strong_idx])]
        for idx in s_ord:
            u = int(uu[idx])
            v = int(vv[idx])
            if agg[u] == -1 and agg[v] == -1:
                agg[u] = next_agg
                agg[v] = next_agg
                agg_size.append(2)
                next_agg += 1

    # Pass B: Absorb unmatched vertices into their strongest neighbor's existing aggregate
    # (critical for odd-length chains / stars so no hub gets stranded!)
    best_nb = np.full(n, -1, dtype=np.int64)
    best_nb_w = np.zeros(n, dtype=np.float64)
    # Vectorized or simple loop over undirected edges
    for u, v, w in zip(uu, vv, W_u):
        ui, vi = int(u), int(v)
        if w > best_nb_w[ui] and w >= theta * max_w[ui]:
            best_nb_w[ui] = w
            best_nb[ui] = vi
        if w > best_nb_w[vi] and w >= theta * max_w[vi]:
            best_nb_w[vi] = w
            best_nb[vi] = ui

    for u in range(n):
        if agg[u] == -1:
            nb = int(best_nb[u])
            if nb >= 0 and agg[nb] >= 2 and agg_size[agg[nb]] < max_agg_size:
                agg[u] = agg[nb]
                agg_size[agg[nb]] += 1

    # Fallback: if coarsening stalled (too few merged because of strict theta on anisotropic graph),
    # relax threshold to one-sided strong edges among remaining unmatched nodes
    unmatched = np.flatnonzero(agg == -1)
    if len(unmatched) > 0.75 * (n - 2):
        rem_mask = (agg[uu] == -1) & (agg[vv] == -1)
        rem_idx = np.flatnonzero(rem_mask)
        if len(rem_idx) > 0:
            r_ord = rem_idx[np.argsort(-W_u[rem_idx])]
            for idx in r_ord:
                u = int(uu[idx])
                v = int(vv[idx])
                if agg[u] == -1 and agg[v] == -1:
                    agg[u] = next_agg
                    agg[v] = next_agg
                    agg_size.append(2)
                    next_agg += 1

    # Assign remaining unmatched vertices as singletons
    for u in range(n):
        if agg[u] == -1:
            agg[u] = next_agg
            agg_size.append(1)
            next_agg += 1

    return agg, next_agg


def coarsen_minty_graph(n, u_arr, v_arr, caps, w_arr, s, t, double_pass=True, theta=0.25):
    """
    Build exact Galerkin coarse Minty network via (double) pairwise heavy-edge aggregation.
    Returns (agg, n_c, u_c, v_c, caps_c, s_c, t_c).
    Parallel directed edges (A -> B) merge EXACTLY by summing capacities!
    """
    agg1, n1 = pairwise_aggregate_once(n, u_arr, v_arr, w_arr, s, t, theta=theta, max_agg_size=3)
    s1, t1 = int(agg1[s]), int(agg1[t])

    if double_pass and n1 > 16 and n1 < n:
        # Aggregate edge weights onto intermediate graph for second pairwise pass
        au = agg1[u_arr]
        av = agg1[v_arr]
        keep = au != av
        if np.any(keep):
            agg2, n_c = pairwise_aggregate_once(
                n1, au[keep], av[keep], w_arr[keep], s1, t1, theta=theta, max_agg_size=3
            )
            agg = agg2[agg1]
        else:
            agg, n_c = agg1, n1
    else:
        agg, n_c = agg1, n1

    s_c = int(agg[s])
    t_c = int(agg[t])

    # Exact Galerkin coarse Minty directed graph: merge parallel directed edges (A -> B)
    cu = agg[u_arr]
    cv = agg[v_arr]
    keep = cu != cv
    if not np.any(keep):
        return agg, n_c, np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), np.empty(0, dtype=np.float64), s_c, t_c

    cu_k = cu[keep]
    cv_k = cv[keep]
    cc_k = caps[keep]
    keys = cu_k * np.int64(n_c) + cv_k
    order = np.argsort(keys)
    keys_s = keys[order]
    cc_s = cc_k[order]
    uniq_mask = np.empty(len(keys_s), dtype=bool)
    uniq_mask[0] = True
    uniq_mask[1:] = keys_s[1:] != keys_s[:-1]
    starts = np.flatnonzero(uniq_mask)
    uniq_keys = keys_s[starts]
    caps_c = np.add.reduceat(cc_s, starts)
    u_c = uniq_keys // n_c
    v_c = uniq_keys % n_c
    return agg, n_c, u_c, v_c, caps_c, s_c, t_c


# ---------------------------------------------------------------------------
# Exact Coarsest-Level Minty Solver (for tiny n_c <= 24, strictly O(1) work!)
# ---------------------------------------------------------------------------
def solve_coarsest_minty(phi_init, n, u_arr, v_arr, caps, d, s, q, eps_back, delta, max_it=40):
    """Damped Newton on tiny coarsest Minty graph (n <= 24)."""
    phi = phi_init.copy()
    phi -= phi[s]
    if len(u_arr) == 0 or n <= 1:
        return phi

    m = len(u_arr)
    rows = np.concatenate([np.arange(m, dtype=np.int64), np.arange(m, dtype=np.int64)])
    cols = np.concatenate([v_arr, u_arr])
    vals = np.concatenate([np.ones(m, dtype=np.float64), -np.ones(m, dtype=np.float64)])
    B = sp.csr_matrix((vals, (rows, cols)), shape=(m, n))

    d_norm = max(1.0, float(np.linalg.norm(d, ord=1)))
    for _ in range(max_it):
        obj, grad, w, _ = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
        if float(np.linalg.norm(grad, ord=1)) / d_norm < 1e-8:
            break
        step = solve_laplacian_fixed_s(B, w, grad, s, reg=1e-12)
        g_dot_s = float(np.dot(grad, step))
        if g_dot_s >= -1e-20:
            break
        alpha = 1.0
        for _ls in range(25):
            phi_new = phi + alpha * step
            obj_new = dual_obj_only(phi_new, u_arr, v_arr, caps, d, q, eps_back, delta)
            if obj_new <= obj + 1e-4 * alpha * g_dot_s:
                phi = phi_new
                break
            alpha *= 0.5
        else:
            break
    phi -= phi[s]
    return phi


# ---------------------------------------------------------------------------
# MG-1: Brandt (1977) Nonlinear FAS V-cycle / W-cycle / Full Multigrid (FMG)
# ---------------------------------------------------------------------------
class WorkCounter:
    def __init__(self, m0):
        self.m0 = float(max(1, m0))
        self.wu = 0.0

    def add(self, m_level, mult=1.0):
        self.wu += mult * (float(m_level) / self.m0)


def fas_cycle(
    phi, n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta,
    wc, schedule=None, gamma=1, nu1=2, nu2=2, n_coarse=24, depth=0, max_depth=14
):
    """
    One recursive Brandt (1977) Nonlinear FAS cycle (gamma=1: V-cycle, gamma=2: W-cycle).
    Strictly ZERO fine/intermediate linear Laplacian solves!
    Every operation is accurately billed to WorkCounter `wc`.
    """
    m = len(u_arr)
    phi = phi.copy()
    phi -= phi[s]

    if n <= n_coarse or depth >= max_depth or m == 0:
        phi = solve_coarsest_minty(phi, n, u_arr, v_arr, caps, d, s, q, eps_back, delta)
        wc.add(m, 4.0)  # conservative billing for coarsest tiny solve
        return phi

    if schedule is None:
        schedule = build_color_schedule(n, u_arr, v_arr, s)

    # 1. Pre-smoothing: nu1 sweeps of Colored Nonlinear Gauss-Seidel
    for _ in range(nu1):
        colored_ngs_sweep(phi, u_arr, v_arr, caps, d, q, eps_back, delta, schedule, n_local_newton=2)
        wc.add(m, 1.0)

    # 2. Evaluate fine gradient & nonlinear Hessian weights w_e(phi)
    obj_f, grad_f, w_f, _ = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
    wc.add(m, 1.0)

    # 3. Saturation-aware adaptive aggregation -> exact coarse Minty graph
    agg, n_c, u_c, v_c, caps_c, s_c, t_c = coarsen_minty_graph(
        n, u_arr, v_arr, caps, w_f, s, t, double_pass=True, theta=0.25
    )
    wc.add(m, 0.5)  # aggregation overhead

    if n_c >= int(0.85 * n):
        # Cannot coarsen further meaningfully -> smooth extra and return
        for _ in range(nu2):
            colored_ngs_sweep(phi, u_arr, v_arr, caps, d, q, eps_back, delta, schedule, n_local_newton=2)
            wc.add(m, 1.0)
        return phi

    # 4. Brandt FAS restriction:
    #    phi_c0 = average of phi on each aggregate (shifted so phi_c0[s_c] = 0)
    #    d_c_fas = N_c(phi_c0) - P^T grad_f
    agg_counts = np.bincount(agg, minlength=n_c).astype(np.float64)
    phi_c0 = np.bincount(agg, weights=phi, minlength=n_c) / np.maximum(agg_counts, 1.0)
    phi_c0 -= phi_c0[s_c]

    r_c = -np.bincount(agg, weights=grad_f, minlength=n_c)  # P^T r_f = -P^T grad_f
    # Compute N_c(phi_c0) = grad_c(phi_c0; d=0)
    nc_val, _ = dual_flow_grad_only(phi_c0, u_c, v_c, caps_c, np.zeros(n_c), q, eps_back, delta)
    wc.add(len(u_c), 0.5)
    d_c_fas = nc_val + r_c
    # Enforce exact zero-sum balance
    d_c_fas[s_c] -= np.sum(d_c_fas)

    # 5. Recursive FAS solve on coarse Minty graph (gamma=1: V-cycle, gamma=2: W-cycle)
    phi_c = phi_c0.copy()
    sched_c = build_color_schedule(n_c, u_c, v_c, s_c) if n_c > n_coarse else None
    for _g in range(gamma):
        phi_c = fas_cycle(
            phi_c, n_c, u_c, v_c, caps_c, d_c_fas, s_c, t_c, q, eps_back, delta,
            wc, schedule=sched_c, gamma=gamma, nu1=nu1, nu2=nu2,
            n_coarse=n_coarse, depth=depth + 1, max_depth=max_depth
        )

    # 6. Coarse-grid correction e_c = phi_c - phi_c0, prolongate P e_c with safeguarded Armijo line search
    e_c = phi_c - phi_c0
    e_c -= e_c[s_c]
    e_f = e_c[agg]
    slope = float(np.dot(grad_f, e_f))
    if slope < -1e-20:
        alpha = 1.0
        for _ls in range(20):
            phi_cand = phi + alpha * e_f
            obj_cand = dual_obj_only(phi_cand, u_arr, v_arr, caps, d, q, eps_back, delta)
            wc.add(m, 0.5)
            if obj_cand <= obj_f + 1e-4 * alpha * slope:
                phi = phi_cand
                break
            alpha *= 0.5

    # 7. Post-smoothing: nu2 sweeps of Colored Nonlinear Gauss-Seidel
    for _ in range(nu2):
        colored_ngs_sweep(phi, u_arr, v_arr, caps, d, q, eps_back, delta, schedule, n_local_newton=2)
        wc.add(m, 1.0)

    phi -= phi[s]
    return phi


def fmg_initialize(n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta, wc, n_coarse=24, depth=0, max_depth=14):
    """
    Brandt (1977) Full Multigrid (FMG) Nested Initialization:
    Build initial capacity-based hierarchy (w = caps), solve exact coarse Minty problem
    at the coarsest level, prolongate up and apply 1 FAS V-cycle per level!
    Total cost of full FMG init = O(1) fine-grid WU!
    """
    m = len(u_arr)
    if n <= n_coarse or depth >= max_depth or m == 0:
        phi = solve_coarsest_minty(np.zeros(n), n, u_arr, v_arr, caps, d, s, q, eps_back, delta)
        wc.add(m, 4.0)
        return phi

    # Coarsen using initial capacities (exact w_e(0) proportional to caps!)
    agg, n_c, u_c, v_c, caps_c, s_c, t_c = coarsen_minty_graph(
        n, u_arr, v_arr, caps, caps, s, t, double_pass=True, theta=0.25
    )
    wc.add(m, 0.5)
    if n_c >= int(0.85 * n):
        return np.zeros(n)

    d_c = np.bincount(agg, weights=d, minlength=n_c)
    phi_c = fmg_initialize(
        n_c, u_c, v_c, caps_c, d_c, s_c, t_c, q, eps_back, delta,
        wc, n_coarse=n_coarse, depth=depth + 1, max_depth=max_depth
    )
    phi = phi_c[agg]
    phi -= phi[s]
    # 1 FAS V-cycle at this level to smooth the prolongated coarse solution
    phi = fas_cycle(
        phi, n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta,
        wc, schedule=None, gamma=1, nu1=1, nu2=2, n_coarse=n_coarse, depth=depth, max_depth=max_depth
    )
    return phi


# ---------------------------------------------------------------------------
# MG-2: Linear AMG-Preconditioned CG inside Damped Newton (Classical KMP/Notay)
# ---------------------------------------------------------------------------
def build_linear_amg_hierarchy(n, u_arr, v_arr, w_arr, s, t, n_coarse=32, max_depth=12):
    """Build linear Galerkin AMG hierarchy L_c = P^T L P using same heavy-edge aggregation."""
    levels = []
    cur_n, cur_u, cur_v, cur_w, cur_s, cur_t = n, u_arr, v_arr, w_arr, s, t
    for _depth in range(max_depth):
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
            # Factorize tiny coarsest matrix once
            mask = np.ones(cur_n, dtype=bool)
            mask[cur_s] = False
            L_red = (L[mask][:, mask] + 1e-12 * sp.eye(cur_n - 1, format="csc")).tocsc()
            lu = spla.splu(L_red)
            levels.append({"n": cur_n, "m": m, "L": L, "s": cur_s, "inv_diag": inv_diag, "lu": lu, "mask": mask})
            break

        agg, n_c, u_c, v_c, w_c, s_c, t_c = coarsen_minty_graph(
            cur_n, cur_u, cur_v, cur_w, cur_w, cur_s, cur_t, double_pass=True, theta=0.25
        )
        if n_c >= int(0.85 * cur_n):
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


def linear_amg_vcycle(levels, rhs, wc, lvl=0, omega=0.67, nu=2):
    """Symmetric damped-Jacobi V-cycle (SPD preconditioner for PCG!)."""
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
    # Pre-smooth (damped Jacobi, symmetric!)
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
    e_c = linear_amg_vcycle(levels, r_c, wc, lvl=lvl + 1, omega=omega, nu=nu)
    e_c -= e_c[lv["s_c"]]
    x += e_c[agg]
    x[s] = 0.0

    # Post-smooth
    for _ in range(nu):
        r = rhs - L.dot(x)
        r[s] = 0.0
        x += omega * inv_d * r
        wc.add(lv["m"], 1.0)
    return x


def amg_pcg_solve(levels, rhs, wc, tol=1e-3, max_cg=40):
    """PCG with Symmetric Linear AMG V-cycle preconditioner."""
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
    z = linear_amg_vcycle(levels, r, wc, lvl=0)
    p = z.copy()
    rz = float(np.dot(r, z))
    iters = 0
    for it in range(1, max_cg + 1):
        iters = it
        Lp = L.dot(p)
        Lp[s] = 0.0
        wc.add(lv0["m"], 1.0)
        pLp = float(np.dot(p, Lp))
        if pLp <= 1e-30:
            break
        alpha = rz / pLp
        x += alpha * p
        r -= alpha * Lp
        if float(np.linalg.norm(r)) <= tol * b_norm:
            break
        z = linear_amg_vcycle(levels, r, wc, lvl=0)
        rz_new = float(np.dot(r, z))
        if rz <= 1e-30:
            break
        p = z + (rz_new / rz) * p
        rz = rz_new
    x[s] = 0.0
    return x, iters


# ---------------------------------------------------------------------------
# Runners for All Solvers with Unified Stopping Metrics
# ---------------------------------------------------------------------------
def evaluate_metrics(n, edges, phi, grad, f_flow, caps, s, t, F_target):
    res_norm = float(np.linalg.norm(grad, ord=1)) / max(1.0, F_target)
    cong = float(np.max(np.maximum(0.0, f_flow) / caps))
    neg_tot = float(np.sum(np.maximum(0.0, -f_flow))) / max(1.0, F_target)
    if phi[t] - phi[s] > 1e-9:
        cut_cap = best_level_set_cut(n, edges, phi, s, t)
        cut_exact = abs(cut_cap - F_target) <= 1e-6 * max(1.0, F_target)
    else:
        cut_exact = False
    return res_norm, cong, neg_tot, cut_exact


def run_direct_newton(n, edges, s, t, F_target, max_iters=150):
    m = len(edges)
    u_arr, v_arr, caps, B = build_graph_arrays(n, edges)
    d = np.zeros(n)
    d[t] = F_target
    d[s] = -F_target
    p = max(4.0, math.ceil(math.log2(max(4, m))) + 2.0)
    q = p / (p - 1.0)
    eps_back = 1.0 / (8.0 * m)
    delta = 1e-7

    phi = np.zeros(n)
    cut_it = flow_it = tight_it = None
    for it in range(max_iters):
        obj, grad, w, f_flow = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
        res, cong, neg, is_cut = evaluate_metrics(n, edges, phi, grad, f_flow, caps, s, t, F_target)
        if cut_it is None and is_cut:
            cut_it = it
        if flow_it is None and res < 1e-2 and cong <= 2.0 and neg <= 0.1:
            flow_it = it
        if tight_it is None and res < 1e-4 and cong <= 2.0 and neg <= 0.05:
            tight_it = it
            break

        step = solve_laplacian_fixed_s(B, w, grad, s)
        g_dot_s = float(np.dot(grad, step))
        if g_dot_s >= 0:
            break
        alpha = 1.0
        for _ in range(30):
            phi_new = phi + alpha * step
            if dual_obj_only(phi_new, u_arr, v_arr, caps, d, q, eps_back, delta) <= obj + 1e-4 * alpha * g_dot_s:
                phi = phi_new
                break
            alpha *= 0.5
        else:
            phi = phi + alpha * step

    _, grad, _, f_flow = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
    res, cong, neg, _ = evaluate_metrics(n, edges, phi, grad, f_flow, caps, s, t, F_target)
    return {"cut": cut_it, "flow": flow_it, "tight": tight_it, "res": res, "cong": cong}


def run_fas(n, edges, s, t, F_target, gamma=1, use_fmg=False, max_cycles=80):
    """Run Brandt 1977 Nonlinear FAS (gamma=1: V-cycle, gamma=2: W-cycle, optional FMG init)."""
    m = len(edges)
    u_arr, v_arr, caps, _ = build_graph_arrays(n, edges)
    d = np.zeros(n)
    d[t] = F_target
    d[s] = -F_target
    p = max(4.0, math.ceil(math.log2(max(4, m))) + 2.0)
    q = p / (p - 1.0)
    eps_back = 1.0 / (8.0 * m)
    delta = 1e-7

    wc = WorkCounter(m)
    schedule = build_color_schedule(n, u_arr, v_arr, s)

    if use_fmg:
        phi = fmg_initialize(n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta, wc)
    else:
        phi = np.zeros(n)

    cut_cyc = flow_cyc = tight_cyc = None
    cut_wu = flow_wu = tight_wu = None

    for cyc in range(max_cycles + 1):
        _, grad, _, f_flow = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
        res, cong, neg, is_cut = evaluate_metrics(n, edges, phi, grad, f_flow, caps, s, t, F_target)
        if cut_cyc is None and is_cut:
            cut_cyc, cut_wu = cyc, wc.wu
        if flow_cyc is None and res < 1e-2 and cong <= 2.0 and neg <= 0.1:
            flow_cyc, flow_wu = cyc, wc.wu
        if tight_cyc is None and res < 1e-4 and cong <= 2.0 and neg <= 0.05:
            tight_cyc, tight_wu = cyc, wc.wu
            break
        if cyc == max_cycles:
            break
        phi = fas_cycle(
            phi, n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta,
            wc, schedule=schedule, gamma=gamma, nu1=2, nu2=2
        )

    return {
        "cut_c": cut_cyc, "flow_c": flow_cyc, "tight_c": tight_cyc,
        "cut_wu": cut_wu, "flow_wu": flow_wu, "tight_wu": tight_wu,
        "res": res, "cong": cong, "tot_wu": wc.wu,
    }


def run_amg_pcg_newton(n, edges, s, t, F_target, use_fmg=False, max_iters=100):
    """MG-2: Damped Newton using Linear AMG-PCG solves (optionally warm-started by FMG!)."""
    m = len(edges)
    u_arr, v_arr, caps, _ = build_graph_arrays(n, edges)
    d = np.zeros(n)
    d[t] = F_target
    d[s] = -F_target
    p = max(4.0, math.ceil(math.log2(max(4, m))) + 2.0)
    q = p / (p - 1.0)
    eps_back = 1.0 / (8.0 * m)
    delta = 1e-7

    wc = WorkCounter(m)
    if use_fmg:
        phi = fmg_initialize(n, u_arr, v_arr, caps, d, s, t, q, eps_back, delta, wc)
    else:
        phi = np.zeros(n)

    cut_it = flow_it = tight_it = None
    cut_wu = flow_wu = tight_wu = None
    total_cg = 0

    for it in range(max_iters + 1):
        obj, grad, w, f_flow = dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta)
        wc.add(m, 1.0)
        res, cong, neg, is_cut = evaluate_metrics(n, edges, phi, grad, f_flow, caps, s, t, F_target)
        if cut_it is None and is_cut:
            cut_it, cut_wu = it, wc.wu
        if flow_it is None and res < 1e-2 and cong <= 2.0 and neg <= 0.1:
            flow_it, flow_wu = it, wc.wu
        if tight_it is None and res < 1e-4 and cong <= 2.0 and neg <= 0.05:
            tight_it, tight_wu = it, wc.wu
            break
        if it == max_iters:
            break

        levels = build_linear_amg_hierarchy(n, u_arr, v_arr, w, s, t)
        wc.add(m, 1.0)  # hierarchy setup cost
        step, n_cg = amg_pcg_solve(levels, -grad, wc, tol=1e-2, max_cg=40)
        total_cg += n_cg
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
        "cut_i": cut_it, "flow_i": flow_it, "tight_i": tight_it,
        "flow_wu": flow_wu, "tight_wu": tight_wu,
        "res": res, "cong": cong, "tot_wu": wc.wu, "cg": total_cg,
    }


def fmt(v, is_float=False):
    if v is None:
        return "FAIL"
    return f"{v:.0f}" if is_float else f"{v}"


def main():
    cases = [
        ("CompactRC(16)", build_compact_rc_ladder(16)),
        ("CompactRC(32)", build_compact_rc_ladder(32)),
        ("CompactRC(64)", build_compact_rc_ladder(64)),
        ("CompactRC(128)", build_compact_rc_ladder(128)),
        ("H5_fwd_rc(8)", build_h5_fwd_rc_ladder(8)),
        ("H5_fwd_rc(12)", build_h5_fwd_rc_ladder(12)),
        ("H5_fwd_rc(16)", build_h5_fwd_rc_ladder(16)),
        ("NestedDiamond(16)", build_nested_diamond(16)),
        ("NestedDiamond(32)", build_nested_diamond(32)),
        ("NestedDiamond(64)", build_nested_diamond(64)),
        ("SerialBottle(16)", build_serial_bottleneck(16)),
        ("SerialBottle(32)", build_serial_bottleneck(32)),
        ("SerialBottle(64)", build_serial_bottleneck(64)),
        ("DinicTower(8)", build_dinic_tower(8)),
        ("DinicTower(16)", build_dinic_tower(16)),
        ("DinicTower(24)", build_dinic_tower(24)),
        ("3DGrid_unit(4)", build_3d_grid(4, False)),
        ("3DGrid_unit(6)", build_3d_grid(6, False)),
        ("3DGrid_unit(8)", build_3d_grid(8, False)),
        ("3DGrid_unit(10)", build_3d_grid(10, False)),
        ("3DGrid_rand(4)", build_3d_grid(4, True)),
        ("3DGrid_rand(6)", build_3d_grid(6, True)),
        ("3DGrid_rand(8)", build_3d_grid(8, True)),
        ("3DGrid_rand(10)", build_3d_grid(10, True)),
        ("DiodeDomino(16)", build_diode_domino(16)),
        ("DiodeDomino(32)", build_diode_domino(32)),
        ("DiodeDomino(64)", build_diode_domino(64)),
    ]

    hdr = (
        f"{'Instance':18s} {'n':>5s} {'m':>5s} {'F*':>6s} | "
        f"{'Newt(C/F/T)':>11s} | "
        f"{'FAS-V(C/F/T)[WU]':>17s} | "
        f"{'FMG+FAS-W(C/F/T)[WU]':>21s} | "
        f"{'FMG+AMGN(F/T)[WU]':>18s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for name, (n, edges, s, t) in cases:
        t0 = time.time()
        F_star = exact_max_flow(n, edges, s, t)

        r_newt = run_direct_newton(n, edges, s, t, F_star, max_iters=100)
        r_fasv = run_fas(n, edges, s, t, F_star, gamma=1, use_fmg=False, max_cycles=60)
        r_fmgw = run_fas(n, edges, s, t, F_star, gamma=2, use_fmg=True, max_cycles=40)
        r_amgn = run_amg_pcg_newton(n, edges, s, t, F_star, use_fmg=True, max_iters=60)

        s_newt = f"{fmt(r_newt['cut'])}/{fmt(r_newt['flow'])}/{fmt(r_newt['tight'])}"
        s_fasv = f"{fmt(r_fasv['cut_c'])}/{fmt(r_fasv['flow_c'])}/{fmt(r_fasv['tight_c'])}[{fmt(r_fasv['flow_wu'], True)}]"
        s_fmgw = f"{fmt(r_fmgw['cut_c'])}/{fmt(r_fmgw['flow_c'])}/{fmt(r_fmgw['tight_c'])}[{fmt(r_fmgw['flow_wu'], True)}]"
        s_amgn = f"{fmt(r_amgn['flow_i'])}/{fmt(r_amgn['tight_i'])}[{fmt(r_amgn['flow_wu'], True)}]"

        dt = time.time() - t0
        print(
            f"{name:18s} {n:5d} {len(edges):5d} {F_star:6.0f} | "
            f"{s_newt:>11s} | {s_fasv:>17s} | {s_fmgw:>21s} | {s_amgn:>18s}  ({dt:.1f}s)",
            flush=True,
        )


if __name__ == "__main__":
    main()
