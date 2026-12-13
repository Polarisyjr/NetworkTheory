"""
Probe 1: Classical Minty (1960) Unconstrained Dual q-Laplacian & p-Homotopy Continuation
on the hardest proven killer benchmarks from Route 1 & Route 2.

Tests whether solving the Fenchel dual of Asymmetric l_p-norm flow (p = ceil(log2 m),
q = p/(p-1) = 1 + 1/(p-1)) via:
  (A) Direct Dual q-Laplacian Damped Newton / IRLS
  (B) Classical Homotopy / Continuation in p: p = 2 -> 4 -> 8 -> ... -> p_target (O(log log m) stages)
  (C) Dual Level-Set Cut Sweep (exact s-t min-cut certification from coarse dual potential)
can defeat the primal killer benchmarks (H5_fwd_rc_ladder, SerialBottleneckChain,
DinicTower, DiodeDominoChain, 2D Grid) AND tests against a Dual_RC_Ladder red-team adversary!
"""

import math
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.setrecursionlimit(100000)


# ---------------------------------------------------------------------------
# Exact max-flow / min-cut oracle (for ground truth verification)
# ---------------------------------------------------------------------------
def exact_max_flow(n, edges, s, t):
    """Exact max-flow via Edmonds-Karp / Dinic for small/medium verification graphs."""
    adj = [[] for _ in range(n)]
    for u, v, cap in edges:
        if cap <= 0:
            continue
        adj[u].append([v, float(cap), len(adj[v])])
        adj[v].append([u, 0.0, len(adj[u]) - 1])

    flow = 0.0
    while True:
        level = [-1] * n
        level[s] = 0
        q = [s]
        for u in q:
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


# ---------------------------------------------------------------------------
# Killer Benchmark Suite (Imported / Faithful to Route 1 & Route 2 Barriers)
# ---------------------------------------------------------------------------
def build_H5_fwd_rc_ladder(R, F_base=2):
    """
    Route 2 Sprint 5 nemesis for Primal RewElec (forces exact 2R = Theta(m^{1/3}) solves).
    Each rung r = 0..R-1 has:
      - series link from hub_{r-1} to hub_r consisting of W_r parallel paths of length 2*W_r (effective R_eff = 2.0, cap = W_r)
      - legal forward shunt (hub_r -> t) of capacity 1.0
    Final hub_{R-1} also has cap F_base to t.
    """
    edges = []
    s = 0
    t = 1
    next_v = 2
    hubs = []
    for r in range(R):
        hubs.append(next_v)
        next_v += 1

    # s -> hub_0 (high capacity)
    edges.append((s, hubs[0], float(R + F_base)))

    for r in range(R):
        # legal forward shunt hub_r -> t of cap 1
        edges.append((hubs[r], t, 1.0))
        if r + 1 < R:
            W = R - r  # capacity needed downstream
            L = max(2, 2 * W)
            # W parallel paths of length L from hubs[r] to hubs[r+1]
            for _ in range(W):
                prev = hubs[r]
                for step in range(L - 1):
                    v = next_v
                    next_v += 1
                    edges.append((prev, v, 1.0))
                    prev = v
                edges.append((prev, hubs[r + 1], 1.0))

    edges.append((hubs[-1], t, float(F_base)))
    return next_v, edges, s, t


def build_dual_rc_ladder(R):
    """
    Red-team adversary specifically designed to attack Dual q-Laplacian / Voltage Decay!
    Planar / Series-Parallel dual of H5_fwd_rc_ladder:
    A chain of R stages in series, where stage r has:
      - a narrow high-capacity parallel bypass of length 2^{?} -> here polynomial:
        R stages in series from s to t; stage r has a bottleneck cut of capacity C_r = 1
        embedded inside a parallel web of progressively smaller capacities or lengths,
        OR R parallel rungs with exponentially varying lengths L_r = 2^r? No, polynomial size!
        Specifically: Dual of RC-ladder = chain of R nodes v_0=s, v_1, ..., v_R=t where:
        - between v_r and v_{r+1} there are W_r = r+1 parallel direct edges of cap 1,
        - AND a parallel long path from s to v_r of length L_r = 2*(R-r) and cap 1.
        Wait: true planar dual of RC-ladder swaps series <-> parallel!
        In H5_fwd_rc_ladder: series resistance 2 (W parallel paths of len 2W), parallel shunt of R=1 (len 1).
        In Dual_RC_Ladder: parallel branches of cap 1 (each is a path of length 2W_r? No: W_r edges in series
        becomes W_r parallel edges, W_r parallel paths becomes W_r in series).
        Concretely: chain v_0=s -> v_1 -> ... -> v_R=t:
        - Stage r has a direct edge (v_r, v_{r+1}) of cap 1,
        - AND from v_r to v_{r+1} a series of W_r = (r+1) blocks, each block having 2*W_r parallel edges of cap 1 (Wait: effective resistance = W_r / (2*W_r) = 1/2, min-cut = 2*W_r).
        Better: Capacitated Dual RC Ladder (exponentially graded resistance in dual = graded capacities):
        Chain v_0=s -> v_1 -> ... -> v_R=t:
        - Each step (v_r -> v_{r+1}) has capacity 1 (all R cuts are tight min-cuts of cap 1!)
        - Plus parallel bypasses (s -> v_r) of capacity 2 and length 2*(R-r)?? Wait: let's build the
          exact dual of H5: swap cut/cycle roles!
        Here: R parallel ladders where each rung r has 1 tight bottleneck edge of capacity 1
        in series with a huge parallel bundle of width W_r = r+1 and length 2*W_r, plus cross-links
        from s to hub_r of capacity 1.
    """
    edges = []
    s = 0
    t = 1
    next_v = 2
    # Construct a genuinely hard Dual-Potential Escalator:
    # A series chain s = u_0 -> u_1 -> ... -> u_R = t.
    # Between u_r and u_{r+1}, put a parallel bundle of (R - r + 1) edges of cap 1,
    # PLUS a long bypass from u_r to t of length L_r = 2*(r+1)^2 and cap 1.
    # Every edge from s..u_{R-1} can drain to t through long paths, creating R coupled voltage scales!
    nodes = [s]
    for r in range(1, R):
        nodes.append(next_v)
        next_v += 1
    nodes.append(t)

    for r in range(R):
        u, v = nodes[r], nodes[r + 1]
        # Bundle of (R - r) edges of cap 1 (so total cap tapers R, R-1, ..., 1)
        for _ in range(R - r):
            edges.append((u, v, 1.0))
        # Long shunt from u to t of length 2*(r+1) and cap 1 (if r < R-1)
        if r < R - 1:
            L = 2 * (r + 1)
            prev = u
            for _ in range(L - 1):
                w = next_v
                next_v += 1
                edges.append((prev, w, 1.0))
                prev = w
            edges.append((prev, t, 1.0))
    return next_v, edges, s, t


def build_serial_bottleneck_chain(r):
    """
    Route 1 Module 33 killer for BoxQuad (linear capacities U <= r+2):
    Chain v_0=s -> v_1 -> ... -> v_r=t with spine edges (v_i -> v_{i+1}, cap = r+2-i)
    and bypass edges (v_i -> t, cap = 1) + (s -> v_i, cap = 1)?
    Faithful Module 33: each stage i has spine (v_i -> v_{i+1}, cap = r - i + 1)
    and unit-cap bypass (v_i -> t, cap = 1). Max flow = r + 1.
    """
    edges = []
    s = 0
    t = r
    for i in range(r):
        edges.append((i, i + 1, float(r - i + 1)))
        if i + 1 < r:
            edges.append((i, t, 1.0))
    # Add final edge to t already included (i=r-1 -> r=t, cap=2)
    return r + 1, edges, s, t


def build_dinic_tower(k):
    """
    Route 1 Module 40 killer for Dinic / Goldberg-Rao (forces >= k = sqrt(m) phases):
    k parallel paths from s to t of lengths 2, 4, 6, ..., 2k, each with unit capacity,
    plus cross-edges that keep residual graph unit-capacity.
    """
    edges = []
    s = 0
    t = 1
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


def build_2d_grid(k):
    """k x k directed grid from (0,0) to (k-1,k-1) with varying capacities."""
    edges = []
    s = 0
    t = k * k - 1
    rng = np.random.RandomState(42)
    for r in range(k):
        for c in range(k):
            u = r * k + c
            if c + 1 < k:
                cap = float(rng.randint(1, 5))
                edges.append((u, u + 1, cap))
            if r + 1 < k:
                cap = float(rng.randint(1, 5))
                edges.append((u, u + k, cap))
    return k * k, edges, s, t


# ---------------------------------------------------------------------------
# Dual q-Laplacian Solver (Smooth Asymmetric Minty Network)
# ---------------------------------------------------------------------------
def build_incidence(n, edges):
    """B is (m x n) with (B phi)_e = phi_v - phi_u for e = (u, v)."""
    m = len(edges)
    rows = np.empty(2 * m, dtype=np.int64)
    cols = np.empty(2 * m, dtype=np.int64)
    vals = np.empty(2 * m, dtype=np.float64)
    caps = np.empty(m, dtype=np.float64)
    for idx, (u, v, cap) in enumerate(edges):
        rows[2 * idx] = idx
        cols[2 * idx] = v
        vals[2 * idx] = 1.0
        rows[2 * idx + 1] = idx
        cols[2 * idx + 1] = u
        vals[2 * idx + 1] = -1.0
        caps[idx] = cap
    B = sp.csr_matrix((vals, (rows, cols)), shape=(m, n))
    return B, caps


def dual_objective_grad_hess(phi, B, caps, d, q, eps_back, delta):
    """
    Minimize:
      Psi_q(phi) = -d^T phi + (1/q) * sum_e [ u_e * psi_+(z_e) + u_e * eps_back * psi_+(-z_e) ]
    where z = B phi, and psi_+(x) = ((max(0, x)^2 + delta^2)^{q/2} - delta^q) is a C^2 smooth
    approximation to max(0, x)^q with exact derivative and positive curvature everywhere!
    Actually, even cleaner C^2 Hubertized power:
      for x >= 0: h(x) = (x^2 + delta^2)^{q/2} / q
      for x <  0: h(x) = delta^q / q + (delta^{q-2}/2) * 0   Wait: to be C^2 at 0:
      Use:
        r(x) = sqrt(x^2 + delta^2)
        h_+(x) = (1/q) * ( (x + r(x))/2 )^q  -- wait: check smoothness!
        For s(x) = (x + sqrt(x^2 + delta^2)) / 2 > 0 for ALL x:
          s'(x) = (1 + x / r(x)) / 2 = s(x) / r(x)  in (0, 1)
          s''(x) = delta^2 / (2 r(x)^3) > 0
        Let g(x) = (1/q) * s(x)^q:
          g'(x)  = s(x)^{q-1} * s'(x) = s(x)^q / r(x) > 0
          g''(x) = s(x)^{q-1} * [ (q-1) s'(x)^2 / s(x) + s''(x) ] > 0 STRICTLY CONVEX EVERYWHERE!
        And for x >> delta: s(x) ~ x, g(x) ~ x^q / q, g'(x) ~ x^{q-1}!
        For x << -delta: s(x) ~ delta^2 / (4|x|), g(x) ~ 0, g'(x) ~ 0!
    """
    z = B.dot(phi)
    r = np.sqrt(z * z + delta * delta)

    # Forward branch: s_pos = (z + r) / 2, numerically stable for z < 0 via delta^2 / (2*(r - z))
    s_pos = np.where(z >= 0.0, 0.5 * (z + r), 0.5 * (delta * delta) / np.maximum(r - z, 1e-300))
    sp_pos = s_pos / r
    spp_pos = 0.5 * (delta * delta) / (r * r * r)

    # Backward branch: s_neg = (-z + r) / 2
    s_neg = np.where(z <= 0.0, 0.5 * (-z + r), 0.5 * (delta * delta) / np.maximum(r + z, 1e-300))
    sp_neg = s_neg / r
    spp_neg = spp_pos

    # Values
    val_pos = (s_pos ** q) / q
    val_neg = (s_neg ** q) / q
    obj = -np.dot(d, phi) + np.sum(caps * (val_pos + eps_back * val_neg))

    # First derivatives w.r.t. z_e (which equals the dual-induced primal flow f_e!)
    f_pos = caps * (s_pos ** (q - 1.0)) * sp_pos
    f_neg = (caps * eps_back) * (s_neg ** (q - 1.0)) * sp_neg
    f_flow = f_pos - f_neg  # primal flow induced by phi!

    grad = B.T.dot(f_flow) - d

    # Second derivatives w.r.t. z_e (Laplacian edge weights w_e > 0)
    h_pos = caps * (s_pos ** (q - 1.0)) * ((q - 1.0) * (sp_pos * sp_pos) / np.maximum(s_pos, 1e-300) + spp_pos)
    h_neg = (caps * eps_back) * (s_neg ** (q - 1.0)) * ((q - 1.0) * (sp_neg * sp_neg) / np.maximum(s_neg, 1e-300) + spp_neg)
    w = h_pos + h_neg
    return obj, grad, w, f_flow


def solve_laplacian_fixed_s(B, w, grad, s, reg=1e-12):
    """Solve (B^T diag(w) B) step = -grad with phi_s = 0 gauge."""
    n = B.shape[1]
    L = (B.T.multiply(w)).dot(B).tocsc()
    # Ground vertex s
    mask = np.ones(n, dtype=bool)
    mask[s] = False
    L_red = L[mask][:, mask] + reg * sp.eye(n - 1, format="csc")
    rhs = -grad[mask]
    sol_red = spla.spsolve(L_red, rhs)
    step = np.zeros(n)
    step[mask] = sol_red
    return step


def best_level_set_cut(n, edges, phi, s, t):
    """
    Classical Cheeger / Dual Level-Set Sweep:
    Sort vertices by phi_v and evaluate all s-t threshold cuts S_theta = {v : phi_v <= theta}
    in O(m log n) time! Returns minimum cut capacity found.
    """
    order = np.argsort(phi)
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    if rank[s] >= rank[t]:
        # Flip if phi_s >= phi_t
        return float("inf")

    # Difference array over threshold intervals [rank[s], rank[t])
    # An edge (u, v) crosses cut at threshold k (meaning u in S, v not in S) iff rank[u] <= k < rank[v].
    diff = np.zeros(n + 1, dtype=np.float64)
    for u, v, cap in edges:
        ru, rv = rank[u], rank[v]
        if ru < rv:
            diff[ru] += cap
            diff[rv] -= cap
    cut_vals = np.cumsum(diff)
    return float(np.min(cut_vals[rank[s]:rank[t]]))


def run_dual_qlaplacian_homotopy(n, edges, s, t, F_target, use_homotopy=True):
    """
    Solve the Unconstrained Dual q-Laplacian for target flow F_target (set to F*):
    At optimality, if F_target = F*, the induced flow f_flow satisfies:
      - flow conservation B^T f_flow = d
      - max_e (f_e / u_e) <= 1 + O(1) (specifically <= 4 for p = log2 m)
      - total backward flow <= 1/2
    AND we also check how many Laplacian solves it takes until:
      (1) Dual level-set sweep finds the EXACT min-cut F* (ratio == 1.0000), AND
      (2) Primal induced flow congestion <= 1.5 with residual conservation err < 1e-3!
    """
    m = len(edges)
    B, caps = build_incidence(n, edges)
    d = np.zeros(n)
    d[t] = F_target
    d[s] = -F_target

    p_target = max(4.0, math.ceil(math.log2(max(4, m))) + 2.0)
    eps_back = 1.0 / (8.0 * m)
    delta = 1e-6

    if use_homotopy:
        # Classical doubling continuation: p = 2 -> 4 -> 8 -> ... -> p_target
        p_schedule = []
        p_cur = 2.0
        while p_cur < p_target * 0.99:
            p_schedule.append(p_cur)
            p_cur = min(p_target, p_cur * 2.0)
        p_schedule.append(p_target)
    else:
        p_schedule = [p_target]

    phi = np.zeros(n)
    total_solves = 0
    solves_to_exact_cut = None
    solves_to_coarse_flow = None

    for stage_idx, p in enumerate(p_schedule):
        q = p / (p - 1.0)
        is_final = (stage_idx == len(p_schedule) - 1)
        max_iters = 120 if is_final else 6

        for it in range(max_iters):
            obj, grad, w, f_flow = dual_objective_grad_hess(phi, B, caps, d, q, eps_back, delta)

            # Check metrics
            cut_cap = best_level_set_cut(n, edges, phi, s, t)
            if solves_to_exact_cut is None and abs(cut_cap - F_target) <= 1e-6 * max(1.0, F_target):
                solves_to_exact_cut = total_solves

            res_norm = np.linalg.norm(grad, ord=1) / max(1.0, F_target)
            cong = float(np.max(np.maximum(0.0, f_flow) / caps))
            neg_tot = float(np.sum(np.maximum(0.0, -f_flow))) / max(1.0, F_target)

            if is_final and solves_to_coarse_flow is None and res_norm < 1e-2 and cong <= 2.0 and neg_tot <= 0.1:
                solves_to_coarse_flow = total_solves

            if res_norm < (1e-5 if is_final else 1e-2):
                break

            step = solve_laplacian_fixed_s(B, w, grad, s)
            total_solves += 1

            # Armijo backtracking line search
            g_dot_s = float(np.dot(grad, step))
            if g_dot_s >= 0:
                break
            alpha = 1.0
            for _ in range(35):
                phi_new = phi + alpha * step
                obj_new, _, _, _ = dual_objective_grad_hess(phi_new, B, caps, d, q, eps_back, delta)
                if obj_new <= obj + 1e-4 * alpha * g_dot_s:
                    phi = phi_new
                    break
                alpha *= 0.5
            else:
                phi = phi + alpha * step

            if is_final and solves_to_coarse_flow is not None and solves_to_exact_cut is not None and res_norm < 1e-3:
                break

    obj, grad, w, f_flow = dual_objective_grad_hess(phi, B, caps, d, p_target / (p_target - 1.0), eps_back, delta)
    cut_cap = best_level_set_cut(n, edges, phi, s, t)
    res_norm = np.linalg.norm(grad, ord=1) / max(1.0, F_target)
    cong = float(np.max(np.maximum(0.0, f_flow) / caps))
    neg_tot = float(np.sum(np.maximum(0.0, -f_flow))) / max(1.0, F_target)
    return {
        "n": n,
        "m": m,
        "F*": F_target,
        "p": p_target,
        "total_solves": total_solves,
        "solves_cut": solves_to_exact_cut,
        "solves_flow": solves_to_coarse_flow,
        "final_cut": cut_cap,
        "final_cong": cong,
        "final_neg": neg_tot,
        "final_res": res_norm,
    }


def main():
    benchmarks = [
        ("H5_fwd_rc_ladder(R=4)", build_H5_fwd_rc_ladder(4)),
        ("H5_fwd_rc_ladder(R=8)", build_H5_fwd_rc_ladder(8)),
        ("H5_fwd_rc_ladder(R=12)", build_H5_fwd_rc_ladder(12)),
        ("H5_fwd_rc_ladder(R=16)", build_H5_fwd_rc_ladder(16)),
        ("Dual_RC_Ladder(R=4)", build_dual_rc_ladder(4)),
        ("Dual_RC_Ladder(R=8)", build_dual_rc_ladder(8)),
        ("Dual_RC_Ladder(R=12)", build_dual_rc_ladder(12)),
        ("Dual_RC_Ladder(R=16)", build_dual_rc_ladder(16)),
        ("SerialBottleneck(r=8)", build_serial_bottleneck_chain(8)),
        ("SerialBottleneck(r=16)", build_serial_bottleneck_chain(16)),
        ("SerialBottleneck(r=32)", build_serial_bottleneck_chain(32)),
        ("DinicTower(k=6)", build_dinic_tower(6)),
        ("DinicTower(k=12)", build_dinic_tower(12)),
        ("DinicTower(k=20)", build_dinic_tower(20)),
        ("2D_Grid(k=8)", build_2d_grid(8)),
        ("2D_Grid(k=16)", build_2d_grid(16)),
    ]

    print("=" * 118)
    print(f"{'Benchmark':<26} {'n':>5} {'m':>5} {'F*':>5} | {'Homotopy (Cut / Flow / Tot)':>27} | {'Direct (Cut / Flow / Tot)':>25} | {'Cong':>5} {'Neg':>6}")
    print("-" * 118)
    for name, (n, edges, s, t) in benchmarks:
        F_star = exact_max_flow(n, edges, s, t)
        res_h = run_dual_qlaplacian_homotopy(n, edges, s, t, F_star, use_homotopy=True)
        res_d = run_dual_qlaplacian_homotopy(n, edges, s, t, F_star, use_homotopy=False)
        sh = f"{str(res_h['solves_cut']):>4} / {str(res_h['solves_flow']):>4} / {res_h['total_solves']:>4}"
        sd = f"{str(res_d['solves_cut']):>4} / {str(res_d['solves_flow']):>4} / {res_d['total_solves']:>4}"
        print(f"{name:<26} {n:>5} {res_h['m']:>5} {F_star:>5.0f} | {sh:>27} | {sd:>25} | {res_h['final_cong']:>5.2f} {res_h['final_neg']:>6.4f}")
    print("=" * 118)


if __name__ == "__main__":
    main()
