"""
Flow Benchmark Suite & Minty (1960) Dual q-Laplacian Core for Track C2 (Round 5).
100% Pure Classical — ZERO CKLPGS22, ZERO expanders, ZERO dynamic spanners.
"""

import math
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.setrecursionlimit(200000)


# ---------------------------------------------------------------------------
# Exact Max-Flow / Min-Cut Oracle (Dinic) for Ground-Truth Verification
# ---------------------------------------------------------------------------
def exact_max_flow(n, edges, s, t):
    """Exact max-flow via Dinic's algorithm (1970) for ground-truth verification."""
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


def best_level_set_cut(n, edges, phi, s, t):
    """Exact s-t threshold cut sweep over sorted potentials in O(m log n)."""
    order = np.argsort(phi)
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    if rank[s] >= rank[t]:
        return float("inf")

    diff = np.zeros(n + 1, dtype=np.float64)
    for u, v, cap in edges:
        ru, rv = rank[u], rank[v]
        if ru < rv:
            diff[ru] += cap
            diff[rv] -= cap
    cut_vals = np.cumsum(diff)
    return float(np.min(cut_vals[rank[s]:rank[t]]))


# ---------------------------------------------------------------------------
# Compact Edge-Array Graph Representation & Minty Dual q-Laplacian Operator
# ---------------------------------------------------------------------------
def build_graph_arrays(n, edges):
    """Return compact numpy arrays (u_arr, v_arr, caps) and sparse incidence B."""
    m = len(edges)
    u_arr = np.empty(m, dtype=np.int64)
    v_arr = np.empty(m, dtype=np.int64)
    caps = np.empty(m, dtype=np.float64)
    for i, (u, v, c) in enumerate(edges):
        u_arr[i] = u
        v_arr[i] = v
        caps[i] = float(c)
    rows = np.concatenate([np.arange(m, dtype=np.int64), np.arange(m, dtype=np.int64)])
    cols = np.concatenate([v_arr, u_arr])
    vals = np.concatenate([np.ones(m, dtype=np.float64), -np.ones(m, dtype=np.float64)])
    B = sp.csr_matrix((vals, (rows, cols)), shape=(m, n))
    return u_arr, v_arr, caps, B


def dual_eval(phi, u_arr, v_arr, caps, d, q, eps_back, delta):
    """
    Evaluate Minty (1960) smooth Dual q-Laplacian:
      Psi_q(phi) = -d^T phi + (1/q) sum_e u_e [ s_+(z_e)^q + eps_back * s_+(-z_e)^q ]
    where z_e = phi[v_e] - phi[u_e], s_+(x) = (x + sqrt(x^2 + delta^2)) / 2.
    Returns (obj, grad, w, f_flow).
    Strictly O(m) vectorized work!
    """
    n = len(phi)
    z = phi[v_arr] - phi[u_arr]
    r = np.sqrt(z * z + delta * delta)

    d2 = delta * delta
    s_pos = np.where(z >= 0.0, 0.5 * (z + r), 0.5 * d2 / np.maximum(r - z, 1e-300))
    sp_pos = s_pos / r
    spp_pos = 0.5 * d2 / (r * r * r)

    s_neg = np.where(z <= 0.0, 0.5 * (-z + r), 0.5 * d2 / np.maximum(r + z, 1e-300))
    sp_neg = s_neg / r

    val_pos = (s_pos ** q) / q
    val_neg = (s_neg ** q) / q
    obj = -float(np.dot(d, phi)) + float(np.sum(caps * (val_pos + eps_back * val_neg)))

    qm1 = q - 1.0
    sp_pos_qm1 = s_pos ** qm1
    sp_neg_qm1 = s_neg ** qm1

    f_pos = caps * sp_pos_qm1 * sp_pos
    f_neg = (caps * eps_back) * sp_neg_qm1 * sp_neg
    f_flow = f_pos - f_neg

    grad = -d.copy()
    np.add.at(grad, v_arr, f_flow)
    np.add.at(grad, u_arr, -f_flow)

    h_pos = caps * sp_pos_qm1 * (qm1 * (sp_pos * sp_pos) / np.maximum(s_pos, 1e-300) + spp_pos)
    h_neg = (caps * eps_back) * sp_neg_qm1 * (qm1 * (sp_neg * sp_neg) / np.maximum(s_neg, 1e-300) + spp_pos)
    w = h_pos + h_neg
    return obj, grad, w, f_flow


def dual_obj_only(phi, u_arr, v_arr, caps, d, q, eps_back, delta):
    """Fast O(m) objective-only evaluation for line search."""
    z = phi[v_arr] - phi[u_arr]
    r = np.sqrt(z * z + delta * delta)
    d2 = delta * delta
    s_pos = np.where(z >= 0.0, 0.5 * (z + r), 0.5 * d2 / np.maximum(r - z, 1e-300))
    s_neg = np.where(z <= 0.0, 0.5 * (-z + r), 0.5 * d2 / np.maximum(r + z, 1e-300))
    return -float(np.dot(d, phi)) + float(np.sum(caps * ((s_pos ** q) + eps_back * (s_neg ** q)))) / q


def dual_flow_grad_only(phi, u_arr, v_arr, caps, d, q, eps_back, delta):
    """Fast O(m) gradient & flow evaluation."""
    z = phi[v_arr] - phi[u_arr]
    r = np.sqrt(z * z + delta * delta)
    d2 = delta * delta
    s_pos = np.where(z >= 0.0, 0.5 * (z + r), 0.5 * d2 / np.maximum(r - z, 1e-300))
    s_neg = np.where(z <= 0.0, 0.5 * (-z + r), 0.5 * d2 / np.maximum(r + z, 1e-300))
    qm1 = q - 1.0
    f_flow = caps * ((s_pos ** qm1) * (s_pos / r) - eps_back * (s_neg ** qm1) * (s_neg / r))
    grad = -d.copy()
    np.add.at(grad, v_arr, f_flow)
    np.add.at(grad, u_arr, -f_flow)
    return grad, f_flow


def solve_laplacian_fixed_s(B, w, grad, s, reg=1e-12):
    """Exact sparse Laplacian solve (B^T diag(w) B) step = -grad with phi_s = 0."""
    n = B.shape[1]
    L = (B.T.multiply(w)).dot(B).tocsc()
    mask = np.ones(n, dtype=bool)
    mask[s] = False
    L_red = L[mask][:, mask] + reg * sp.eye(n - 1, format="csc")
    rhs = -grad[mask]
    sol_red = spla.spsolve(L_red, rhs)
    step = np.zeros(n)
    step[mask] = sol_red
    return step


# ---------------------------------------------------------------------------
# Killer Benchmark Suite (Faithful to Probe 1 & Probe 1B + 3D Grid)
# ---------------------------------------------------------------------------
def build_compact_rc_ladder(R):
    """Probe 1B CompactRC(R): m = R^2 + 2R, series conductance 0.5, shunt 1.0."""
    edges = []
    s, t = 0, 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R
    edges.append((s, hubs[0], float(R + 1)))
    for r in range(R):
        edges.append((hubs[r], t, 1.0))
        if r + 1 < R:
            W = float(R - r)
            L = 2 * (R - r)
            prev = hubs[r]
            for _ in range(L - 1):
                v = next_v
                next_v += 1
                edges.append((prev, v, W))
                prev = v
            edges.append((prev, hubs[r + 1], W))
    edges.append((hubs[-1], t, 1.0))
    return next_v, edges, s, t


def build_h5_fwd_rc_ladder(R, F_base=2):
    """Unit-capacity H5_fwd_rc_ladder(R): series links are W parallel paths of cap 1, len 2W."""
    edges = []
    s, t = 0, 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R
    edges.append((s, hubs[0], float(R + F_base)))
    for r in range(R):
        edges.append((hubs[r], t, 1.0))
        if r + 1 < R:
            W = R - r
            L = max(2, 2 * W)
            for _ in range(W):
                prev = hubs[r]
                for _ in range(L - 1):
                    v = next_v
                    next_v += 1
                    edges.append((prev, v, 1.0))
                    prev = v
                edges.append((prev, hubs[r + 1], 1.0))
    edges.append((hubs[-1], t, float(F_base)))
    return next_v, edges, s, t


def build_nested_diamond(k):
    """Probe 1B NestedDiamond(k) (BCLL/AKPS hard multi-scale graph): caps 1..k^2, all edges tight."""
    edges = []
    s, t = 0, 1
    next_v = 2
    u = [next_v + i for i in range(k + 1)]
    next_v += k + 1
    edges.append((s, u[0], float(k * k)))
    for i in range(k):
        c_spine = float((k - i) ** 2)
        c_shunt = float(2 * (k - i) - 1)
        L_sp = max(2, 2 * (k - i))
        prev = u[i]
        for _ in range(L_sp - 1):
            w = next_v
            next_v += 1
            edges.append((prev, w, c_spine))
            prev = w
        edges.append((prev, u[i + 1], c_spine))
        edges.append((u[i], t, c_shunt))
    edges.append((u[k], t, 1.0))
    return next_v, edges, s, t


def build_serial_bottleneck(r):
    """Probe 1 SerialBottleneck(r): spine caps r+1..2, unit shunts to t."""
    edges = []
    s, t = 0, r
    for i in range(r):
        edges.append((i, i + 1, float(r - i + 1)))
        if i + 1 < r:
            edges.append((i, t, 1.0))
    return r + 1, edges, s, t


def build_dinic_tower(k):
    """Probe 1 DinicTower(k): k parallel s-t paths of lengths 2, 4, ..., 2k."""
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


def build_3d_grid(L, random_caps=False, seed=42):
    """Directed L x L x L 3D Grid from (0,0,0) to (L-1,L-1,L-1) (unit or random integer caps)."""
    rng = np.random.RandomState(seed)
    edges = []
    n = L * L * L
    s = 0
    t = n - 1

    def vid(x, y, z):
        return (x * L + y) * L + z

    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = vid(x, y, z)
                if x + 1 < L:
                    c = float(rng.randint(1, 10)) if random_caps else 1.0
                    edges.append((u, vid(x + 1, y, z), c))
                if y + 1 < L:
                    c = float(rng.randint(1, 10)) if random_caps else 1.0
                    edges.append((u, vid(x, y + 1, z), c))
                if z + 1 < L:
                    c = float(rng.randint(1, 10)) if random_caps else 1.0
                    edges.append((u, vid(x, y, z + 1), c))
    return n, edges, s, t


def build_diode_domino(R):
    """Probe 1B DiodeDomino(R): forward paths of length 3 with 100R reverse diode traps."""
    edges = []
    s, t = 0, 1
    next_v = 2
    v = [next_v + i for i in range(R + 1)]
    next_v += R + 1
    edges.append((s, v[0], float(R)))
    edges.append((v[R], t, float(R)))
    for i in range(R):
        a = next_v
        b = next_v + 1
        next_v += 2
        edges.append((v[i], a, float(R)))
        edges.append((a, b, float(R)))
        edges.append((b, v[i + 1], float(R)))
        edges.append((v[i + 1], v[i], float(100 * R)))
        if i > 0:
            edges.append((s, v[i], 1.0))
        if i < R:
            edges.append((v[i], t, 1.0))
    return next_v, edges, s, t


if __name__ == "__main__":
    tests = [
        ("CompactRC(16)", build_compact_rc_ladder(16)),
        ("H5_fwd_rc(8)", build_h5_fwd_rc_ladder(8)),
        ("NestedDiamond(16)", build_nested_diamond(16)),
        ("SerialBottleneck(16)", build_serial_bottleneck(16)),
        ("DinicTower(8)", build_dinic_tower(8)),
        ("3DGrid_unit(4)", build_3d_grid(4, False)),
        ("3DGrid_rand(4)", build_3d_grid(4, True)),
        ("DiodeDomino(16)", build_diode_domino(16)),
    ]
    for name, (n, edges, s, t) in tests:
        f = exact_max_flow(n, edges, s, t)
        print(f"{name:22s}: n={n:5d}, m={len(edges):5d}, F*={f:.1f}")
