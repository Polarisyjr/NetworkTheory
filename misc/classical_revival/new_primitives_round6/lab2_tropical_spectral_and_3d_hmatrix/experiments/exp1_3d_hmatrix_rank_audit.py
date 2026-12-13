"""
Round 6 — New Primitives Lab 2, Experiment 1 (Primitive 3A):
Exact 3D Grid Weighted Schur-Complement H-Matrix / HODLR Off-Diagonal Rank Audit.

Computes the EXACT L^2 x L^2 mid-plane Schur complement S = L_BB - L_BI L_II^{-1} L_IB
of an L x L x L 3D Grid (L = 6, 8, 10, 12; n = L^3; b = L^2) and measures exact SVD
epsilon-ranks (eps = 1e-3, 1e-6) on well-separated off-diagonal blocks under:
  (a) Uniform weights (w_e = 1)
  (b) Random polynomial weights (w_e ~ 10^{Unif[-4, 4]})
  (c1) Real LIVE l2-IPM weights on Face-to-Face Unit-Cap 3D Grid Max-Flow (F* = L^2)
  (c2) Real LIVE l2-IPM weights on Face-to-Face Random-Cap 3D Grid Max-Flow
  (c3) Real LIVE l2-IPM weights on Planted-Wire Capacitated 3D Grid Max-Flow
  (d) Adversarial Slab-Crossbar / Planted-Wire weights (Theta(L^2) vertex-disjoint wires
      of weight 10^6 connecting well-separated strips A <-> B in a permutation pattern)

Also checks the Green's function (pseudoinverse S^+) off-diagonal ranks!
"""

import math
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# ---------------------------------------------------------------------------
# Exact Dinic Oracle for Max-Flow Verification
# ---------------------------------------------------------------------------
def exact_max_flow_dinic(n, edges, s, t):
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
# 3D Grid Topology & Exact Mid-Plane Schur Complement
# ---------------------------------------------------------------------------
def build_3d_grid_edges(L):
    """Return list of undirected edges (u, v, axis) for L x L x L grid."""
    def vid(x, y, z):
        return (z * L + y) * L + x

    edges = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = vid(x, y, z)
                if x + 1 < L:
                    edges.append((u, vid(x + 1, y, z), 0))
                if y + 1 < L:
                    edges.append((u, vid(x, y + 1, z), 1))
                if z + 1 < L:
                    edges.append((u, vid(x, y, z + 1), 2))
    return L * L * L, edges, vid


def build_laplacian(n, u_arr, v_arr, w_arr):
    """Build weighted undirected graph Laplacian L = B^T diag(w) B."""
    rows = np.concatenate([u_arr, v_arr, u_arr, v_arr])
    cols = np.concatenate([u_arr, v_arr, v_arr, u_arr])
    vals = np.concatenate([w_arr, w_arr, -w_arr, -w_arr])
    return sp.csc_matrix((vals, (rows, cols)), shape=(n, n))


def exact_midplane_schur(L, u_arr, v_arr, w_arr):
    """
    Compute exact L^2 x L^2 Schur complement S = L_BB - L_BI L_II^{-1} L_IB
    onto the mid-plane separator B = {(x, y, z_mid)} (ordered by x*L + y).
    """
    n = L * L * L
    z_mid = L // 2

    def vid(x, y, z):
        return (z * L + y) * L + x

    B_nodes = np.array([vid(x, y, z_mid) for x in range(L) for y in range(L)], dtype=np.int64)
    in_B = np.zeros(n, dtype=bool)
    in_B[B_nodes] = True
    I_nodes = np.where(~in_B)[0]

    Lap = build_laplacian(n, u_arr, v_arr, w_arr)
    L_BB = Lap[B_nodes][:, B_nodes].toarray()
    L_BI = Lap[B_nodes][:, I_nodes]
    L_IB = Lap[I_nodes][:, B_nodes].toarray()
    L_II = Lap[I_nodes][:, I_nodes].tocsc()

    # Exact sparse LU factorization of L_II (SPD since B is nonempty and graph connected)
    lu = spla.splu(L_II)
    X = lu.solve(L_IB)  # L_II^{-1} L_IB
    S = L_BB - (L_BI @ X)
    S = 0.5 * (S + S.T)  # symmetrize numerical noise
    return S


def block_svd_ranks(M, idx_A, idx_B, eps_list=(1e-3, 1e-6)):
    """Compute exact SVD epsilon-ranks (relative to sigma_1) of submatrix M[idx_A, idx_B]."""
    sub = M[np.ix_(idx_A, idx_B)]
    sv = np.linalg.svd(sub, compute_uv=False)
    s1 = float(sv[0]) if len(sv) > 0 and sv[0] > 0 else 1.0
    rel = sv / s1
    ranks = {}
    for eps in eps_list:
        ranks[eps] = int(np.sum(rel > eps))
    return ranks, sv, sub.shape


def midplane_block_indices(L):
    """
    Mid-plane B is indexed by p(x, y) = x * L + y for x, y in 0..L-1.
    Returns three canonical H-matrix / HODLR off-diagonal block pairs:
      1. 'strip': well-separated strips x < L//3 vs x >= L - L//3 (gap >= L/3)
      2. 'quad':  strictly well-separated opposite quadrants (diam/dist <= 1)
      3. 'hodlr': touching half-planes x < L//2 vs x >= L//2
    """
    w = max(1, L // 3)
    strip_A = [x * L + y for x in range(w) for y in range(L)]
    strip_B = [x * L + y for x in range(L - w, L) for y in range(L)]

    quad_A = [x * L + y for x in range(w) for y in range(w)]
    quad_B = [x * L + y for x in range(L - w, L) for y in range(L - w, L)]

    half = L // 2
    hodlr_A = [x * L + y for x in range(half) for y in range(L)]
    hodlr_B = [x * L + y for x in range(half, L) for y in range(L)]

    return {
        "strip": (np.array(strip_A), np.array(strip_B)),
        "quad": (np.array(quad_A), np.array(quad_B)),
        "hodlr": (np.array(hodlr_A), np.array(hodlr_B)),
    }


# ---------------------------------------------------------------------------
# Adversarial Planted-Wire 3D Grid Construction (Exact Theorem 3A)
# ---------------------------------------------------------------------------
def build_planted_wire_weights(L, w_wire=1e6, w_bg=1.0, perm_mode="identity"):
    """
    Route k = w_A * L = Theta(L^2) STRICTLY VERTEX-DISJOINT wires through the
    upper half-space {z > z_mid} connecting left strip A = {x < w_A, z = z_mid}
    to right strip B = {x >= L - w_A, z = z_mid} in an exact matching/permutation!
    Every wire has exact length L + 1:
      up shaft:   (x, y, z_mid) -> (x, y, z_x)       where z_x = z_mid + 1 + x
      horiz rail: (x, y, z_x)   -> (L-1-x, y, z_x)
      down shaft: (L-1-x, y, z_x) -> (L-1-x, y, z_mid)
    Also optionally routes k_quad = w_A^2 strictly vertex-disjoint wires between
    opposite corner quadrants Q_00 and Q_11 using the lower half-space {z < z_mid}!
    """
    n, edges, vid = build_3d_grid_edges(L)
    z_mid = L // 2
    w_A = min(L // 3, (L - 1) - z_mid)  # ensures z_x = z_mid + 1 + x <= L - 1
    assert w_A >= 1

    edge_map = {}
    for idx, (u, v, _) in enumerate(edges):
        key = (u, v) if u < v else (v, u)
        edge_map[key] = idx

    w_arr = np.full(len(edges), w_bg, dtype=np.float64)
    used_interior_vertices = set()
    wire_count_strip = 0

    def mark_edge(u, v):
        key = (u, v) if u < v else (v, u)
        assert key in edge_map, f"Missing grid edge {key}"
        w_arr[edge_map[key]] = w_wire

    # 1. Upper half-space: k = w_A * L vertex-disjoint wires from A to B
    #    Use nested arch heights z_x = z_mid + (w_A - x): outer x=0 arches OVER inner x=w_A-1!
    for x in range(w_A):
        z_x = z_mid + (w_A - x)
        x_dst = L - 1 - x
        for y in range(L):
            # Up shaft
            for z in range(z_mid, z_x):
                u, v = vid(x, y, z), vid(x, y, z + 1)
                mark_edge(u, v)
                assert v not in used_interior_vertices
                used_interior_vertices.add(v)
            # Horizontal rail at (y, z_x)
            for ux in range(x, x_dst):
                u, v = vid(ux, y, z_x), vid(ux + 1, y, z_x)
                mark_edge(u, v)
                if ux + 1 < x_dst:
                    assert v not in used_interior_vertices
                    used_interior_vertices.add(v)
                else:
                    assert v not in used_interior_vertices
                    used_interior_vertices.add(v)
            # Down shaft
            for z in range(z_x, z_mid, -1):
                u, v = vid(x_dst, y, z), vid(x_dst, y, z - 1)
                mark_edge(u, v)
                if z - 1 > z_mid:
                    assert v not in used_interior_vertices
                    used_interior_vertices.add(v)
            wire_count_strip += 1

    # 2. Lower half-space: k_quad = min(w_A, z_mid) * w_A wires Q_00 -> Q_11!
    #    Wait: for each (x, y) in Q_00 (0 <= x < w_A, 0 <= y < w_A), route to
    #    (L-1-x, L-1-y) in Q_11 via layer z_q = z_mid - 1 - x:
    #    (x, y, z_mid) --down--> (x, y, z_q) --+x--> (L-1-x, y, z_q) --+y--> (L-1-x, L-1-y, z_q) --up--> (L-1-x, L-1-y, z_mid)
    #    Check disjointness in layer z_q: fixed x! Different y have different horizontal x-rails
    #    (Wait: the +y segments all share x_dst = L-1-x! To keep them strictly vertex-disjoint in layer z_q,
    #    stagger the turning x-coordinate to x_turn = L - 1 - w_A + y? No, x_dst - y works since
    #    L - 1 - y >= L - w_A > w_A! Let's check:
    #    For fixed x (hence fixed layer z_q = z_mid - 1 - x):
    #      y in 0..w_A-1 goes:
    #        (x, y) -> (L - 1 - x, y) if we turn at x_turn(y) = L - 1 - y?
    #      Check! For y1 < y2: x_turn(y1) > x_turn(y2).
    #        Rail y1 goes right to x_turn(y1), then goes UP in +y from y1 to L-1-y1!
    #        Rail y2 goes right to x_turn(y2) < x_turn(y1), so rail y2 NEVER reaches column x_turn(y1)!
    #        And vertical segment y2 goes up at x_turn(y2) from y2 to L-1-y2, which is STRICTLY ABOVE y1!
    #        Wait: they end at (L - 1 - y, L - 1 - y) — all on the diagonal? Even better:
    #        Let x_dst = L - 1 - y, y_dst = L - 1 - x? Wait: fixed x => fixed z_q => fixed y_dst = L - 1 - x!
    #        NO! We want ALL w_A^2 pairs (x, y) -> (x_dst(x,y), y_dst(x,y)) in Q_11!
    #        Let x_dst = L - 1 - y, y_dst = L - 1 - x! Check:
    #        - Since x, y in 0..w_A-1, (x_dst, y_dst) = (L-1-y, L-1-x) is a BIJECTION Q_00 -> Q_11!
    #        - In layer z_q = z_mid - 1 - x (dedicated to fixed x!):
    #          For each y in 0..w_A-1:
    #            go +x from (x, y) to (L - 1 - y, y), then go +y from (L - 1 - y, y) to (L - 1 - y, L - 1 - x)!
    #          CHECK COLLISIONS FOR TWO DISTINCT y1 < y2 IN THE SAME LAYER z_q:
    #            - Horizontal segments: y = y1 vs y = y2 (disjoint!)
    #            - Vertical segments: x = L-1-y1 vs x = L-1-y2 (disjoint!)
    #            - Does horizontal of y2 intersect vertical of y1?
    #              Horizontal of y2 has x <= L-1-y2 < L-1-y1 = x of vertical of y1! NO INTERSECTION!
    #            - Does horizontal of y1 intersect vertical of y2?
    #              Vertical of y2 has y >= y2 > y1 = y of horizontal of y1! NO INTERSECTION!
    #        BOOM!! ZERO COLLISIONS!! EXACT w_A^2 VERTEX-DISJOINT WIRES Q_00 <-> Q_11!!
    wire_count_quad = 0
    if perm_mode == "strip_and_quad":
        w_q = min(w_A, z_mid)
        for x in range(w_q):
            z_q = z_mid - (w_q - x)
            y_dst = L - 1 - x
            for y in range(w_q):
                x_dst = L - 1 - y
                # Down shaft from (x, y, z_mid) to (x, y, z_q)
                for z in range(z_mid, z_q, -1):
                    u, v = vid(x, y, z), vid(x, y, z - 1)
                    mark_edge(u, v)
                    assert v not in used_interior_vertices
                    used_interior_vertices.add(v)
                # +x segment from (x, y, z_q) to (x_dst, y, z_q)
                for ux in range(x, x_dst):
                    u, v = vid(ux, y, z_q), vid(ux + 1, y, z_q)
                    mark_edge(u, v)
                    assert v not in used_interior_vertices
                    used_interior_vertices.add(v)
                # +y segment from (x_dst, y, z_q) to (x_dst, y_dst, z_q)
                for uy in range(y, y_dst):
                    u, v = vid(x_dst, uy, z_q), vid(x_dst, uy + 1, z_q)
                    mark_edge(u, v)
                    assert v not in used_interior_vertices
                    used_interior_vertices.add(v)
                # Up shaft from (x_dst, y_dst, z_q) to (x_dst, y_dst, z_mid)
                for z in range(z_q, z_mid):
                    u, v = vid(x_dst, y_dst, z), vid(x_dst, y_dst, z + 1)
                    mark_edge(u, v)
                    if z + 1 < z_mid:
                        assert v not in used_interior_vertices
                        used_interior_vertices.add(v)
                wire_count_quad += 1

    u_arr = np.array([e[0] for e in edges], dtype=np.int64)
    v_arr = np.array([e[1] for e in edges], dtype=np.int64)
    return u_arr, v_arr, w_arr, wire_count_strip, wire_count_quad


# ---------------------------------------------------------------------------
# Real LIVE l2-IPM on 3D Grid Max-Flow (Logarithmic Barrier Central Path)
# ---------------------------------------------------------------------------
def run_live_l2_ipm_3d_grid(L, cap_mode="unit", seed=42):
    """
    Solve exact Face-to-Face 3D Grid Max-Flow (super-source s -> z=0 face,
    z=L-1 face -> super-sink t) using a real primal-dual / barrier l2-IPM:
      min  -F + mu * sum_e [-log(f_e + cap_e) - log(cap_e - f_e)]   (for bidirectional grid edges)
      or directed 0 <= f_e <= cap_e:
      min  -F + mu * sum_e [-log(f_e) - log(cap_e - f_e)]
    We use undirected/symmetric bidirectional flow -cap_e <= f_e <= cap_e on grid edges
    (equivalently two directed arcs, matching undirected 3D grid max-flow!) and
    0 <= f_e <= cap_e on source/sink face arcs, with exact Newton steps on the
    weighted Laplacian B^T diag(w) B where w_e = 1 / (1/s_e^+^2 + 1/s_e^-^2) = Hessian^{-1}!
    Returns exact Dinic F*, IPM F_achieved, and snapshots of grid-edge IPM weights w_e
    at early (mu=1.0), mid (mu=1e-2), and late (mu=1e-4) central-path stages!
    """
    rng = np.random.RandomState(seed + L)
    n_grid, grid_edges, vid = build_3d_grid_edges(L)
    m_grid = len(grid_edges)

    # Set capacities on grid edges
    if cap_mode == "unit":
        grid_caps = np.ones(m_grid, dtype=np.float64)
    elif cap_mode == "random":
        grid_caps = rng.randint(1, 20, size=m_grid).astype(np.float64)
    elif cap_mode == "planted_wire":
        # High-capacity planted wires inside a unit-capacity 3D grid!
        _, _, w_pw, _, _ = build_planted_wire_weights(L, w_wire=100.0, w_bg=1.0, perm_mode="strip_and_quad")
        grid_caps = w_pw.copy()
    else:
        raise ValueError(cap_mode)

    # Build full max-flow graph with super-source s = n_grid, super-sink t = n_grid + 1
    # Flow goes from z=0 face to z=L-1 face (so max-flow crosses the z=L//2 mid-plane!)
    s = n_grid
    t = n_grid + 1
    n_tot = n_grid + 2

    # Directed edges for Dinic ground truth (bidirectional on grid edges!)
    dinic_edges = []
    ipm_u = []
    ipm_v = []
    ipm_lo = []
    ipm_hi = []
    ipm_cost = []

    for i, (u, v, _) in enumerate(grid_edges):
        c = float(grid_caps[i])
        dinic_edges.append((u, v, c))
        dinic_edges.append((v, u, c))
        ipm_u.append(u)
        ipm_v.append(v)
        ipm_lo.append(-c)
        ipm_hi.append(c)
        ipm_cost.append(0.0)

    # Source -> z=0 face (cap = big enough so face doesn't artificially cap planted wires)
    face_cap = 1.0 if cap_mode == "unit" else (20.0 if cap_mode == "random" else 200.0)
    for x in range(L):
        for y in range(L):
            u0 = vid(x, y, 0)
            u1 = vid(x, y, L - 1)
            dinic_edges.append((s, u0, face_cap))
            dinic_edges.append((u1, t, face_cap))
            ipm_u.append(s); ipm_v.append(u0); ipm_lo.append(0.0); ipm_hi.append(face_cap); ipm_cost.append(0.0)
            ipm_u.append(u1); ipm_v.append(t); ipm_lo.append(0.0); ipm_hi.append(face_cap); ipm_cost.append(0.0)

    # Return arc t -> s with cost -1, capacity F_ub
    F_exact = exact_max_flow_dinic(n_tot, dinic_edges, s, t)
    F_ub = max(2.0 * F_exact, 10.0)
    ret_idx = len(ipm_u)
    ipm_u.append(t); ipm_v.append(s); ipm_lo.append(0.0); ipm_hi.append(F_ub); ipm_cost.append(-1.0)

    m_tot = len(ipm_u)
    u_all = np.array(ipm_u, dtype=np.int64)
    v_all = np.array(ipm_v, dtype=np.int64)
    lo = np.array(ipm_lo, dtype=np.float64)
    hi = np.array(ipm_hi, dtype=np.float64)
    cost = np.array(ipm_cost, dtype=np.float64)

    # Build incidence matrix B (n_tot x m_tot): (B f)_v = sum_{in} f - sum_{out} f = 0
    rows = np.concatenate([v_all, u_all])
    cols = np.concatenate([np.arange(m_tot), np.arange(m_tot)])
    vals = np.concatenate([np.ones(m_tot), -np.ones(m_tot)])
    B_inc = sp.csc_matrix((vals, (rows, cols)), shape=(n_tot, m_tot))
    B_red = B_inc[:-1, :].tocsc()  # drop vertex t (redundant row)

    # Initialize strictly feasible circulation f0: send small uniform flow epsilon along every (x,y) column!
    f = np.zeros(m_tot, dtype=np.float64)
    eps0 = 0.05 * min(1.0, face_cap)
    # Build edge lookup for z-columns
    edge_lookup = {}
    for i, (u, v, _) in enumerate(grid_edges):
        edge_lookup[(u, v)] = i
    for x in range(L):
        for y in range(L):
            for z in range(L - 1):
                idx = edge_lookup[(vid(x, y, z), vid(x, y, z + 1))]
                f[idx] += eps0
    # Source & sink arcs
    base_face = m_grid
    for idx_f in range(L * L):
        f[base_face + 2 * idx_f] = eps0
        f[base_face + 2 * idx_f + 1] = eps0
    f[ret_idx] = eps0 * L * L

    assert np.max(np.abs(B_inc @ f)) < 1e-10, "Initial flow not conservative!"
    assert np.all(f > lo + 1e-9) and np.all(f < hi - 1e-9), "Initial flow not strictly interior!"

    # Path-following Newton l2-IPM:
    # Minimize cost^T f + mu * sum_e (-log(f_e - lo_e) - log(hi_e - f_e))  s.t. B_red f = 0
    # KKT Newton step:
    #   H df - B_red^T dy = -g
    #   B_red df = 0
    # => (B_red H^{-1} B_red^T) dy = B_red H^{-1} g,  df = H^{-1} (B_red^T dy - g)
    # Note: H^{-1} = diag(w_ipm) IS the exact l2-IPM Laplacian conductance matrix!
    snapshots = {}
    mu_schedule = [1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 3e-4, 1e-4]
    snap_targets = {1.0: "early(mu=1)", 0.01: "mid(mu=1e-2)", 1e-4: "late(mu=1e-4)"}

    for mu in mu_schedule:
        for _ in range(18):
            s_lo = f - lo
            s_hi = hi - f
            g = cost + mu * (-1.0 / s_lo + 1.0 / s_hi)
            h_diag = mu * (1.0 / (s_lo * s_lo) + 1.0 / (s_hi * s_hi))
            w_inv = 1.0 / h_diag  # IPM Laplacian conductance!

            L_ipm = (B_red.multiply(w_inv)) @ B_red.T
            L_ipm = L_ipm.tocsc()
            rhs = B_red @ (w_inv * g)
            dy = spla.spsolve(L_ipm, rhs)
            df = w_inv * (B_red.T @ dy - g)

            # Newton decrement
            ndec = float(np.sqrt(max(0.0, np.dot(df, h_diag * df))))

            # Step-to-boundary + backtracking line search
            alpha_max = 1.0
            neg_idx = df < -1e-15
            pos_idx = df > 1e-15
            if np.any(neg_idx):
                alpha_max = min(alpha_max, 0.98 * float(np.min((lo[neg_idx] - f[neg_idx]) / df[neg_idx])))
            if np.any(pos_idx):
                alpha_max = min(alpha_max, 0.98 * float(np.min((hi[pos_idx] - f[pos_idx]) / df[pos_idx])))

            def phi_obj(fv):
                return float(np.dot(cost, fv) - mu * (np.sum(np.log(fv - lo)) + np.sum(np.log(hi - fv))))

            cur_obj = phi_obj(f)
            slope = float(np.dot(g, df))
            alpha = min(1.0, alpha_max)
            while alpha > 1e-10:
                f_try = f + alpha * df
                if np.all(f_try > lo) and np.all(f_try < hi):
                    if phi_obj(f_try) <= cur_obj + 1e-4 * alpha * slope:
                        break
                alpha *= 0.5
            f = f + alpha * df
            if ndec < 1e-6:
                break

        if mu in snap_targets:
            s_lo = f[:m_grid] - lo[:m_grid]
            s_hi = hi[:m_grid] - f[:m_grid]
            # Exact IPM electrical conductance w_e = (1/s_lo^2 + 1/s_hi^2)^{-1}
            w_grid = 1.0 / (1.0 / (s_lo * s_lo) + 1.0 / (s_hi * s_hi))
            snapshots[snap_targets[mu]] = {
                "w_grid": w_grid.copy(),
                "flow": float(f[ret_idx]),
                "w_ratio": float(np.max(w_grid) / max(np.min(w_grid), 1e-300)),
            }

    u_grid = np.array([e[0] for e in grid_edges], dtype=np.int64)
    v_grid = np.array([e[1] for e in grid_edges], dtype=np.int64)
    return u_grid, v_grid, F_exact, float(f[ret_idx]), snapshots


# ---------------------------------------------------------------------------
# Main Experiment Driver
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("=" * 98)
    print("PRIMITIVE 3A: Exact 3D Grid Weighted Schur-Complement H-Matrix / HODLR Rank Audit")
    print("=" * 98)

    Ls = [6, 8, 10, 12]
    print("\n--- PART 1: Exact Schur Complement S Off-Diagonal SVD Ranks (eps = 1e-3, 1e-6) ---")
    header = (
        f"{'L':>2} {'n':>5} {'b=L^2':>5} | {'Regime':<24} | "
        f"{'Strip(1e-3/1e-6/sz)':>19} | {'Quad(1e-3/1e-6/sz)':>18} | {'HODLR(1e-3/1e-6/sz)':>19} | {'w_max/w_min':>11}"
    )
    print(header)
    print("-" * len(header))

    summary_rows = []
    for L in Ls:
        n, grid_edges, _ = build_3d_grid_edges(L)
        u_arr = np.array([e[0] for e in grid_edges], dtype=np.int64)
        v_arr = np.array([e[1] for e in grid_edges], dtype=np.int64)
        m = len(grid_edges)
        blocks = midplane_block_indices(L)

        # (a) Uniform weights
        regimes = [("a_Uniform(w=1)", np.ones(m, dtype=np.float64))]

        # (b) Random polynomial weights 10^{Unif[-4, 4]}
        rng = np.random.RandomState(2026 + L)
        w_rand = 10.0 ** rng.uniform(-4.0, 4.0, size=m)
        regimes.append(("b_RandPoly(10^[-4,4])", w_rand))

        # (c1) Live l2-IPM weights: Face-to-Face Unit-Cap 3D Grid Max-Flow
        _, _, F_ex_u, F_ipm_u, snaps_u = run_live_l2_ipm_3d_grid(L, cap_mode="unit", seed=42)
        assert abs(F_ipm_u - F_ex_u) / max(F_ex_u, 1.0) < 0.02, f"Unit IPM failed: {F_ipm_u} vs {F_ex_u}"
        regimes.append(("c1_IPM_Unit(mid)", snaps_u["mid(mu=1e-2)"]["w_grid"]))
        regimes.append(("c1_IPM_Unit(late)", snaps_u["late(mu=1e-4)"]["w_grid"]))

        # (c2) Live l2-IPM weights: Face-to-Face Random-Cap 3D Grid Max-Flow
        _, _, F_ex_r, F_ipm_r, snaps_r = run_live_l2_ipm_3d_grid(L, cap_mode="random", seed=42)
        assert abs(F_ipm_r - F_ex_r) / max(F_ex_r, 1.0) < 0.02, f"Rand IPM failed: {F_ipm_r} vs {F_ex_r}"
        regimes.append(("c2_IPM_RandCap(late)", snaps_r["late(mu=1e-4)"]["w_grid"]))

        # (c3) Live l2-IPM weights: Planted-Wire Capacitated 3D Grid Max-Flow
        _, _, F_ex_pw, F_ipm_pw, snaps_pw = run_live_l2_ipm_3d_grid(L, cap_mode="planted_wire", seed=42)
        assert abs(F_ipm_pw - F_ex_pw) / max(F_ex_pw, 1.0) < 0.03, f"Wire IPM failed: {F_ipm_pw} vs {F_ex_pw}"
        regimes.append(("c3_IPM_WireCap(late)", snaps_pw["late(mu=1e-4)"]["w_grid"]))

        # (d) Adversarial Slab-Crossbar / Planted-Wire weights (exact Theorem 3A!)
        _, _, w_adv, k_strip, k_quad = build_planted_wire_weights(L, w_wire=1e6, w_bg=1.0, perm_mode="strip_and_quad")
        regimes.append((f"d_AdvWire(k={k_strip},{k_quad})", w_adv))

        for rname, w_vec in regimes:
            S = exact_midplane_schur(L, u_arr, v_arr, w_vec)
            res_s, sv_s, sh_s = block_svd_ranks(S, *blocks["strip"])
            res_q, sv_q, sh_q = block_svd_ranks(S, *blocks["quad"])
            res_h, sv_h, sh_h = block_svd_ranks(S, *blocks["hodlr"])
            w_rat = float(np.max(w_vec) / max(np.min(w_vec), 1e-300))

            s_str = f"{res_s[1e-3]:>3}/{res_s[1e-6]:>3}/{min(sh_s):<3}"
            q_str = f"{res_q[1e-3]:>3}/{res_q[1e-6]:>3}/{min(sh_q):<3}"
            h_str = f"{res_h[1e-3]:>3}/{res_h[1e-6]:>3}/{min(sh_h):<3}"
            print(
                f"{L:>2} {n:>5} {L*L:>5} | {rname:<24} | "
                f"{s_str:>19} | {q_str:>18} | {h_str:>19} | {w_rat:>11.2e}"
            )
            summary_rows.append((L, rname, res_s[1e-3], res_s[1e-6], min(sh_s), res_q[1e-3], res_q[1e-6], min(sh_q), res_h[1e-3], res_h[1e-6], min(sh_h)))
        print("-" * len(header))

    # Part 2: Check Green's Function (Pseudoinverse S^+) Ranks for L = 6, 8, 10, 12!
    print("\n--- PART 2: Exact Green's Function (S^+) Off-Diagonal SVD Ranks (Uniform vs RandPoly vs IPM vs AdvWire) ---")
    print(f"{'L':>2} {'b':>4} | {'Regime':<22} | {'S^+ Strip(1e-3/1e-6/sz)':>23} | {'S^+ Quad(1e-3/1e-6/sz)':>22} | {'sig_k/sig_1(Adv)':>16}")
    print("-" * 100)
    for L in Ls:
        n, grid_edges, _ = build_3d_grid_edges(L)
        u_arr = np.array([e[0] for e in grid_edges], dtype=np.int64)
        v_arr = np.array([e[1] for e in grid_edges], dtype=np.int64)
        m = len(grid_edges)
        blocks = midplane_block_indices(L)

        rng = np.random.RandomState(2026 + L)
        w_rand = 10.0 ** rng.uniform(-4.0, 4.0, size=m)
        _, _, _, _, snaps_r = run_live_l2_ipm_3d_grid(L, cap_mode="random", seed=42)
        _, _, w_adv, k_strip, k_quad = build_planted_wire_weights(L, w_wire=1e6, w_bg=1.0, perm_mode="strip_and_quad")

        for rname, w_vec in [
            ("a_Uniform(w=1)", np.ones(m)),
            ("b_RandPoly(10^[-4,4])", w_rand),
            ("c2_IPM_RandCap(late)", snaps_r["late(mu=1e-4)"]["w_grid"]),
            (f"d_AdvWire(k={k_strip})", w_adv),
        ]:
            S = exact_midplane_schur(L, u_arr, v_arr, w_vec)
            # Pseudoinverse S^+ (exact Green's function on mid-plane)
            evals, evecs = np.linalg.eigh(S)
            inv_evals = np.where(evals > 1e-10 * evals[-1], 1.0 / evals, 0.0)
            G_mp = (evecs * inv_evals) @ evecs.T
            res_s, sv_s, sh_s = block_svd_ranks(G_mp, *blocks["strip"])
            res_q, sv_q, sh_q = block_svd_ranks(G_mp, *blocks["quad"])

            # Also check S's own k_strip-th singular value ratio for adversarial wire!
            _, sv_S_strip, _ = block_svd_ranks(S, *blocks["strip"])
            sig_k_rat = float(sv_S_strip[k_strip - 1] / sv_S_strip[0]) if len(sv_S_strip) >= k_strip else 0.0
            s_str = f"{res_s[1e-3]:>3}/{res_s[1e-6]:>3}/{min(sh_s):<3}"
            q_str = f"{res_q[1e-3]:>3}/{res_q[1e-6]:>3}/{min(sh_q):<3}"
            print(f"{L:>2} {L*L:>4} | {rname:<22} | {s_str:>23} | {q_str:>22} | {sig_k_rat:>16.6f}")
        print("-" * 100)

    # Part 3: Scaling Exponent Check (log-log fit of Strip rank vs L^2)
    print("\n--- PART 3: Empirical Scaling of Well-Separated Strip Rank vs b = L^2 ---")
    for prefix in ["a_Uniform", "b_RandPoly", "c1_IPM_Unit(late)", "c2_IPM_RandCap", "c3_IPM_WireCap", "d_AdvWire"]:
        pts = [(r[0], r[2], r[3], r[4]) for r in summary_rows if r[1].startswith(prefix)]
        if len(pts) >= 3:
            xs = np.log([p[0] ** 2 for p in pts])  # log(b) = log(L^2)
            y3 = np.log([max(p[1], 1) for p in pts])
            y6 = np.log([max(p[2], 1) for p in pts])
            slope3 = np.polyfit(xs, y3, 1)[0]
            slope6 = np.polyfit(xs, y6, 1)[0]
            fracs3 = [f"{p[1]}/{p[3]}({100*p[1]/p[3]:.0f}%)" for p in pts]
            fracs6 = [f"{p[2]}/{p[3]}({100*p[2]/p[3]:.0f}%)" for p in pts]
            print(f"{prefix:<20} | slope vs L^2: eps=1e-3 -> {slope3:.3f}, eps=1e-6 -> {slope6:.3f} | 1e-3: {', '.join(fracs3)}")

    print(f"\nCompleted in {time.time() - t0:.2f}s (ZERO errors, exact Dinic ground truth verified).")


if __name__ == "__main__":
    main()
