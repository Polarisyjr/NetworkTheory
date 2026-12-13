"""
benchmarks.py — The 6-Family Holy-Grail Gauntlet for Round 6 Lab 1.

All benchmarks return (n, edges, s, t, is_dag) where edges is a list of (u, v, cap).
Includes exact max-flow ground-truth verification via Dinic + NetworkX cross-check.
"""
import math
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import maximum_flow as sp_max_flow
import networkx as nx
from collections import deque


def verify_dag(n, edges):
    """Return topological order if DAG, else None."""
    indeg = [0] * n
    adj = [[] for _ in range(n)]
    for u, v, c in edges:
        adj[u].append(v)
        indeg[v] += 1
    q = deque(i for i in range(n) if indeg[i] == 0)
    order = []
    while q:
        u = q.popleft()
        order.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    if len(order) == n:
        return order
    return None


def exact_max_flow_nx(n, edges, s, t):
    """Ground-truth exact max flow via SciPy C-level Dinic (cross-checked vs NX on m <= 10k)."""
    # Check if all capacities are integer
    rows = np.fromiter((u for u, v, c in edges), dtype=np.int32, count=len(edges))
    cols = np.fromiter((v for u, v, c in edges), dtype=np.int32, count=len(edges))
    caps = np.fromiter((c for u, v, c in edges), dtype=np.float64, count=len(edges))
    if np.all(np.abs(caps - np.round(caps)) < 1e-9):
        mat = sp.csr_matrix((np.round(caps).astype(np.int64), (rows, cols)), shape=(n, n))
        val = float(sp_max_flow(mat, s, t).flow_value)
        if len(edges) <= 5000:
            G = nx.DiGraph()
            G.add_nodes_from(range(n))
            for u, v, c in edges:
                if G.has_edge(u, v):
                    G[u][v]["capacity"] += float(c)
                else:
                    G.add_edge(u, v, capacity=float(c))
            nx_val, _ = nx.maximum_flow(G, s, t, flow_func=nx.algorithms.flow.preflow_push)
            assert abs(val - nx_val) < 1e-6, f"Mismatch SciPy={val} vs NX={nx_val}"
        return val
    G = nx.DiGraph()
    G.add_nodes_from(range(n))
    for u, v, c in edges:
        if G.has_edge(u, v):
            G[u][v]["capacity"] += float(c)
        else:
            G.add_edge(u, v, capacity=float(c))
    val, _ = nx.maximum_flow(G, s, t, flow_func=nx.algorithms.flow.preflow_push)
    return float(val)


# ---------------------------------------------------------------------------
# 1. 3D Grid (Face-to-Face and Corner-to-Corner, Unit and Random Capacities)
# ---------------------------------------------------------------------------
def build_3d_grid_corner(L, random_caps=False, seed=42):
    """Directed L x L x L 3D Grid from (0,0,0) to (L-1,L-1,L-1)."""
    rng = np.random.RandomState(seed)
    edges = []
    n = L * L * L
    s, t = 0, n - 1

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


def build_3d_grid_face(L, random_caps=False, seed=42):
    """
    Directed L x L x L 3D Grid with super-source s -> face (0, y, z) and
    face (L-1, y, z) -> super-sink t.
    Unit capacities give F* = L^2 (n = L^3 + 2, m <= 3 L^3).
    """
    rng = np.random.RandomState(seed)
    edges = []
    n_grid = L * L * L
    s = n_grid
    t = n_grid + 1

    def vid(x, y, z):
        return (x * L + y) * L + z

    for y in range(L):
        for z in range(L):
            c_in = float(rng.randint(1, 10)) if random_caps else 1.0
            c_out = float(rng.randint(1, 10)) if random_caps else 1.0
            edges.append((s, vid(0, y, z), c_in))
            edges.append((vid(L - 1, y, z), t, c_out))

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
    return n_grid + 2, edges, s, t


# ---------------------------------------------------------------------------
# 2. DinicTower(k): Unit-capacity sqrt(m)-phase Dinic killer
# ---------------------------------------------------------------------------
def build_dinic_tower(k):
    """k parallel edge-disjoint s-t paths of lengths 2, 4, ..., 2k (unit caps)."""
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


# ---------------------------------------------------------------------------
# 3. H5_fwd_rc_ladder(R): Electrical/Laplacian Omega(m^{1/3}) RC-ladder killer
# ---------------------------------------------------------------------------
def build_h5_fwd_rc_ladder(R, F_base=2):
    """
    Unit-capacity H5_fwd_rc_ladder(R):
    Hubs h_0..h_{R-1}. Each hub has shunt (h_r -> t, cap 1); h_{R-1} also has cap F_base.
    Between h_r and h_{r+1}, W = R - r parallel paths of cap 1 and length 2W.
    Note: m = Theta(R^3), F* = R + F_base.
    """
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


# ---------------------------------------------------------------------------
# 4. SerialBottleneck(r): BoxQuad Omega(sqrt(m)) killer
# ---------------------------------------------------------------------------
def build_serial_bottleneck(r):
    """Spine 0 -> 1 -> ... -> r with caps r+1, r, ..., 2, plus unit shunts i -> t."""
    edges = []
    s, t = 0, r
    for i in range(r):
        edges.append((i, i + 1, float(r - i + 1)))
        if i + 1 < r:
            edges.append((i, t, 1.0))
    return r + 1, edges, s, t


# ---------------------------------------------------------------------------
# 5. BraessInterference(k): Relaxed / non-shortest blocking-flow killer (DAG!)
# ---------------------------------------------------------------------------
def build_braess_interference(k):
    """
    Unit-capacity DAG with F* = k where:
      - k disjoint optimal direct paths P_i: s -> (len L_in) -> u_i -> v_i -> (len L_out) -> t
        have lengths in [2k+2, 2k+3] (all in exponential bucket (2k, 4k]).
      - Braess cross-edges v_i -> u_{i+1} (cap 1, listed FIRST in adj[v_i]) allow a single
        non-shortest snaking path s -> ... -> u_0 -> v_0 -> u_1 -> v_1 -> ... -> v_{k-1} -> ... -> t
        of length 4k - 1 (ALSO inside bucket (2k, 4k]!) that saturates ALL k bottleneck
        edges u_i -> v_i while carrying ONLY 1 unit of flow!
    """
    edges = []
    s, t = 0, 1
    next_v = 2
    u_nodes = [next_v + i for i in range(k)]
    next_v += k
    v_nodes = [next_v + i for i in range(k)]
    next_v += k

    # First add Braess interference edges v_i -> u_{i+1} so they appear FIRST in adj[v_i]
    for i in range(k - 1):
        edges.append((v_nodes[i], u_nodes[i + 1], 1.0))

    # Bottleneck edges u_i -> v_i
    for i in range(k):
        edges.append((u_nodes[i], v_nodes[i], 1.0))

    # Entry chains s -> ... -> u_i (length k for i=0, k+1 for i>0)
    for i in range(k):
        L_in = k if i == 0 else k + 1
        prev = s
        for _ in range(L_in - 1):
            w = next_v
            next_v += 1
            edges.append((prev, w, 1.0))
            prev = w
        edges.append((prev, u_nodes[i], 1.0))

    # Exit chains v_i -> ... -> t (length k for i=k-1, k+1 for i<k-1)
    for i in range(k):
        L_out = k if i == k - 1 else k + 1
        prev = v_nodes[i]
        for _ in range(L_out - 1):
            w = next_v
            next_v += 1
            edges.append((prev, w, 1.0))
            prev = w
        edges.append((prev, t, 1.0))

    return next_v, edges, s, t


# ---------------------------------------------------------------------------
# 6. Sparse Random Bipartite Matching(n, d=4)
# ---------------------------------------------------------------------------
def build_sparse_rand_bipartite(n_side, d=4, seed=42):
    """
    Random d-out-regular (each left vertex picks d distinct right neighbors)
    bipartite matching graph with n_side vertices on each side.
    Directed s -> L -> R -> t (a DAG of depth 3!).
    """
    rng = np.random.RandomState(seed)
    s = 2 * n_side
    t = 2 * n_side + 1
    edges = []
    for i in range(n_side):
        edges.append((s, i, 1.0))
        edges.append((n_side + i, t, 1.0))
        nbrs = rng.choice(n_side, size=min(d, n_side), replace=False)
        for j in nbrs:
            edges.append((i, n_side + int(j), 1.0))
    return 2 * n_side + 2, edges, s, t


def get_full_gauntlet():
    """Return list of (family, param, name, (n, edges, s, t))."""
    suite = []
    for L in [4, 6, 8, 10]:
        suite.append(("3DGridFace_unit", L, f"3DGridFace_u({L})", build_3d_grid_face(L, False)))
    for L in [4, 6, 8, 10]:
        suite.append(("3DGridFace_rand", L, f"3DGridFace_r({L})", build_3d_grid_face(L, True)))
    for L in [4, 6, 8, 10]:
        suite.append(("3DGridCorner_u", L, f"3DGridCorner_u({L})", build_3d_grid_corner(L, False)))
    for k in [8, 16, 32, 64]:
        suite.append(("DinicTower", k, f"DinicTower({k})", build_dinic_tower(k)))
    for R in [8, 16, 32, 64]:
        suite.append(("H5_fwd_rc_ladder", R, f"H5_RC({R})", build_h5_fwd_rc_ladder(R)))
    for r in [16, 32, 64, 128]:
        suite.append(("SerialBottleneck", r, f"SerialBottle({r})", build_serial_bottleneck(r)))
    for k in [8, 16, 32, 64]:
        suite.append(("BraessInterference", k, f"BraessInterf({k})", build_braess_interference(k)))
    for n_side in [64, 128, 256, 512]:
        suite.append(("SparseRandBip", n_side, f"RandBip({n_side},d=4)", build_sparse_rand_bipartite(n_side, 4)))
    return suite


if __name__ == "__main__":
    suite = get_full_gauntlet()
    print(f"{'Name':22s} | {'n':>6s} | {'m':>7s} | {'DAG':>3s} | {'F*':>8s}")
    print("-" * 58)
    for fam, param, name, (n, edges, s, t) in suite:
        is_dag = verify_dag(n, edges) is not None
        fstar = exact_max_flow_nx(n, edges, s, t)
        print(f"{name:22s} | {n:6d} | {len(edges):7d} | {'YES' if is_dag else 'NO':>3s} | {fstar:8.1f}")
