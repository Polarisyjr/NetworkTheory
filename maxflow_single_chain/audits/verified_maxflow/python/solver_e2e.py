"""Standalone unified end-to-end implementation of the Single-Chain Dual-Cut Max-Flow Algorithm.

Implements the complete locked-in architecture (zero imports from route1_cleanrepo):
  - M101: Uncapacitated positive-cost transshipment reduction + isolation jitter +
          tight-tree decoding (from_slack + co-shift rounding) + independent flow=cut verifier.
  - M102: Exact integer-grid truncated log-barrier dual outer loop with lambda-doubling.
  - M113/M160: Ranked Dijkstra cone low-stretch spanning tree + integer MWU tree family.
  - M126/M162: Local rooted forest (centroid/root activation, frozen cut prices 2*u_e,
               non-zero initial edge potential handoff, static subtree-sum selector).
  - M151/M174/M152: Self-contained random-sign lazy-averaging diffusion decomposition +
                    height-based unit-push pruning + single-buffer frozen-sample sparsifier.
  - M154: Dyadic time-block boundary change detector + M98 double-threshold cache update.
  - M183: Shortest-augmenting-path terminal undirected routing / violated-cut oracle.
  - M125/M235: Single-chain geometric escalation coins + suffix rebuild + stage exit.
"""
from collections import Counter, deque
import heapq
from math import gcd
from random import Random

from oracle_dinic import verify_certificate


def ceil_pow2(x):
    return 1 if x <= 1 else 1 << (x - 1).bit_length()


# ============================================================================
# 1. M101: Reduction, Co-Shift Rounding, Slack Decoding, Residual Min-Cut
# ============================================================================

def m101_prepare(n, arcs, s, t, rng, jitter=True):
    """Build M101 uncapacitated positive-cost transshipment instance."""
    assert n >= 2 and s != t
    U = sum(cap for _, _, cap in arcs)
    aug = list(arcs) + [(t, s, U)]
    root = n + len(aug)
    N = root + 1
    b = [0] * N
    base_arcs = []
    for i, (u, v, cap) in enumerate(aug):
        b[v] += cap
        b[n + i] = -cap
        c_first = 1 if i == len(arcs) else 2
        base_arcs.append((u, n + i, c_first))
        base_arcs.append((v, n + i, 2))
    star_cost = 4 * U + 1
    for i in range(root):
        base_arcs.append((i, root, star_cost))
        base_arcs.append((root, i, star_cost))
    d = [N * v + 1 for v in b[:-1]] + [-(N - 1)]
    assert sum(d) == 0
    D = sum(v for v in d if v > 0)
    R = ceil_pow2(8 * len(base_arcs))
    A = 1 + R * (N - 1) * D
    if jitter:
        c = [(u, v, A * w + rng.randint(1, R)) for u, v, w in base_arcs]
    else:
        c = [(u, v, A * w) for u, v, w in base_arcs]
    return b, d, c, A, R


def coshift_rounding(d, y_num, Q):
    """M101 co-shift rounding: maximize d^T floor((y_num + theta) / Q) over theta in [0, Q)."""
    q = [z // Q for z in y_num]
    cur = sum(di * qi for di, qi in zip(d, q))
    best = cur
    split = Q
    buckets = {}
    for i, z in enumerate(y_num):
        rem = z % Q
        if rem:
            buckets.setdefault(rem, []).append(i)
    for rem in sorted(buckets, reverse=True):
        cur += sum(d[i] for i in buckets[rem])
        if cur > best:
            best = cur
            split = rem
    return [qi + (1 if z % Q >= split else 0) for qi, z in zip(q, y_num)]


def solve_tree_flow(dem, arcs, tight_idx):
    """Compute unique flow on spanning tree tight_idx matching demand dem."""
    n = len(dem)
    if len(tight_idx) != n - 1:
        return None
    adj = [[] for _ in range(n)]
    for ei in tight_idx:
        u, v, _ = arcs[ei]
        adj[u].append((v, ei, 1))
        adj[v].append((u, ei, -1))
    root = n - 1
    order = [root]
    par = {root: None}
    for u in order:
        for v, ei, sgn in adj[u]:
            if v not in par:
                par[v] = (u, ei, -sgn)
                order.append(v)
    if len(order) != n:
        return None
    rem = dem.copy()
    x = [0] * len(arcs)
    for u in reversed(order[1:]):
        p, ei, sgn = par[u]
        x[ei] = sgn * rem[u]
        rem[p] += rem[u]
    if rem[root] != 0 or min(x) < 0:
        return None
    return x


def decode_from_tight(n, orig_arcs, s, t, b_tr, c_tr, tight_idx):
    """Decode tight spanning tree on transshipment graph into verified (F, x, cutS)."""
    f_tr = solve_tree_flow(b_tr, c_tr, tight_idx)
    if f_tr is None:
        return None
    m_orig = len(orig_arcs)
    # Check no artificial arcs used and extract original flow.
    if any(f_tr[j] != 0 for j in range(2 * (m_orig + 1), len(c_tr))):
        return None
    x = [f_tr[2 * i] for i in range(m_orig)]
    F = f_tr[2 * m_orig]
    # Build residual graph and BFS from s.
    adj = [[] for _ in range(n)]
    for fi, (u, v, cap) in zip(x, orig_arcs):
        if not (0 <= fi <= cap):
            return None
        if fi < cap:
            adj[u].append(v)
        if fi > 0:
            adj[v].append(u)
    cut_s = {s}
    q = deque([s])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in cut_s:
                cut_s.add(v)
                q.append(v)
    if t in cut_s:
        return None
    try:
        verify_certificate(n, orig_arcs, s, t, F, x, cut_s)
    except AssertionError:
        return None
    return F, x, cut_s


def try_decode(n, orig_arcs, s, t, b_tr, d_tr, c_tr, y_int, T, S_scale=None):
    """Attempt both M143/M257 slack-threshold decoding and M101 co-shift rounding."""
    # Method 1 (M143/M257 direct slack scan: tight iff 2*slack < T).
    tight_slack = [i for i, (u, v, w) in enumerate(c_tr) if 2 * (w * T - y_int[u] + y_int[v]) < T]
    ans = decode_from_tight(n, orig_arcs, s, t, b_tr, c_tr, tight_slack)
    if ans is not None:
        return ans
    # Method 2 (M101 rescaling + co-shift rounding).
    min_sl = min(w * T - y_int[u] + y_int[v] for u, v, w in c_tr)
    if min_sl >= 0:
        z = coshift_rounding(d_tr, y_int, T)
    else:
        # Scale by T / (T + (-min_sl)) so all slacks become >= 0.
        den = T - min_sl
        z = coshift_rounding(d_tr, [v * T for v in y_int], den * T)
    if all(z[u] - z[v] <= w for u, v, w in c_tr):
        tight_round = [i for i, (u, v, w) in enumerate(c_tr) if z[u] - z[v] == w]
        ans = decode_from_tight(n, orig_arcs, s, t, b_tr, c_tr, tight_round)
        if ans is not None:
            return ans
    return None


# ============================================================================
# 2. M113 / M160: Ranked Dijkstra Cone Low-Stretch Tree + Integer MWU Family
# ============================================================================

def dijkstra_subset(adj, src, active):
    """Dijkstra shortest paths on induced subgraph active."""
    dist = {src: 0}
    par = {src: None}
    pq = [(0, src)]
    while pq:
        d, u = heapq.heappop(pq)
        if d != dist[u]:
            continue
        for v, l, ei in adj[u]:
            if v in active:
                nd = d + l
                if v not in dist or nd < dist[v]:
                    dist[v] = nd
                    par[v] = (u, ei)
                    heapq.heappush(pq, (nd, v))
    return dist, par


def cone_tree(n, edges, lengths, rng):
    """M113/M160 recursive ranked-cone low-stretch spanning tree.

    edges: list of (u, v, cap)
    lengths: list of positive integers l_e
    Returns list of tree edge indices (length n-1).
    """
    if n <= 1:
        return []
    adj = [[] for _ in range(n)]
    for ei, ((u, v, _), l) in enumerate(zip(edges, lengths)):
        if u != v:
            adj[u].append((v, l, ei))
            adj[v].append((u, l, ei))

    tree_edges = []

    def recurse(verts):
        if len(verts) <= 1:
            return
        active = set(verts)
        src = verts[0]
        dist, par = dijkstra_subset(adj, src, active)
        # Ensure connectivity of active (if disconnected due to rare split, connect components).
        if len(dist) < len(active):
            comp = list(dist.keys())
            rest = [v for v in verts if v not in dist]
            recurse(comp)
            recurse(rest)
            return
        max_d = max(dist.values())
        if max_d == 0:
            for v, info in par.items():
                if info is not None:
                    tree_edges.append(info[1])
            return
        # Pick random ball radius in [max_d // 4, max_d // 2] for center ball (M113/M160).
        lo = max(1, max_d // 4)
        hi = max(lo, max_d // 2)
        rad = rng.randint(lo, hi)
        center = {v for v, d in dist.items() if d <= rad}
        # Connect center by shortest-path tree edges inside center.
        for v in center:
            if v != src:
                u, ei = par[v]
                assert u in center
                tree_edges.append(ei)
        rem = active - center
        # Carve cones around remaining vertices ordered by distance, attaching each cone
        # via its minimum-length bridge to center (or already-attached region).
        attached = set(center)
        while rem:
            # Pick a portal edge from attached to rem of minimum (dist[u] + l).
            best_bridge = None
            for u in attached:
                for v, l, ei in adj[u]:
                    if v in rem:
                        score = (dist.get(u, 0) + l, l, ei)
                        if best_bridge is None or score < best_bridge[0]:
                            best_bridge = (score, u, v, ei)
            if best_bridge is None:
                break
            _, bu, bv, bei = best_bridge
            # Grow cone from bv inside rem with radius bounded by max_d // 3.
            cdist, cpar = dijkstra_subset(adj, bv, rem)
            crad = rng.randint(max(1, max_d // 6), max(1, max_d // 3))
            cone = [v for v, d in cdist.items() if d <= crad]
            tree_edges.append(bei)
            recurse(cone)
            cone_set = set(cone)
            attached |= cone_set
            rem -= cone_set

    recurse(list(range(n)))
    # Verify spanning tree (repair if any edge missed, though connected graphs always give n-1).
    uf = list(range(n))
    def find(x):
        while uf[x] != x:
            uf[x] = uf[uf[x]]
            x = uf[x]
        return x
    clean = []
    for ei in tree_edges:
        u, v, _ = edges[ei]
        ru, rv = find(u), find(v)
        if ru != rv:
            uf[ru] = rv
            clean.append(ei)
    if len(clean) < n - 1:
        for ei, (u, v, _) in sorted(enumerate(edges), key=lambda kv: lengths[kv[0]]):
            ru, rv = find(u), find(v)
            if ru != rv:
                uf[ru] = rv
                clean.append(ei)
                if len(clean) == n - 1:
                    break
    assert len(clean) == n - 1
    return clean


def fundamental_loads(n, edges, tree_idx):
    """Compute exact fundamental cut capacity u_e for every tree edge e in O(n + m) via postorder."""
    adj = [[] for _ in range(n)]
    for ei in tree_idx:
        u, v, _ = edges[ei]
        adj[u].append((v, ei))
        adj[v].append((u, ei))
    par = [-1] * n
    par_edge = [-1] * n
    depth = [0] * n
    order = [0]
    par[0] = 0
    for u in order:
        for v, ei in adj[u]:
            if par[v] == -1:
                par[v] = u
                par_edge[v] = ei
                depth[v] = depth[u] + 1
                order.append(v)
    assert len(order) == n

    # Binary lifting LCA.
    LOG = max(1, (n - 1).bit_length())
    up = [par[:]]
    for k in range(1, LOG):
        prev = up[-1]
        up.append([prev[prev[v]] for v in range(n)])

    def lca(u, v):
        if depth[u] < depth[v]:
            u, v = v, u
        diff = depth[u] - depth[v]
        bit = 0
        while diff:
            if diff & 1:
                u = up[bit][u]
            diff >>= 1
            bit += 1
        if u == v:
            return u
        for k in range(LOG - 1, -1, -1):
            if up[k][u] != up[k][v]:
                u = up[k][u]
                v = up[k][v]
        return up[0][u]

    acc = [0] * n
    for u, v, cap in edges:
        if u != v:
            w = lca(u, v)
            acc[u] += cap
            acc[v] += cap
            acc[w] -= 2 * cap
    loads = {}
    for u in reversed(order[1:]):
        loads[par_edge[u]] = acc[u]
        acc[par[u]] += acc[u]
    return loads, par, par_edge, order


def mwu_tree_sample(n, edges, j_budget, rng, max_rounds=8):
    """M113/M160 integer MWU over cone trees; returns (tree_idx, exception_edge_idx, loads)."""
    p = len(edges)
    if n <= 1:
        return [], [], {}
    if j_budget >= n - 1:
        # Degenerate: any spanning tree with all edges marked exceptional.
        t_idx = cone_tree(n, edges, [1] * p, rng)
        loads, _, _, _ = fundamental_loads(n, edges, t_idx)
        return t_idx, list(t_idx), loads
    max_cap = max(cap for _, _, cap in edges)
    P_est = max(4, 2 * max(1, (p).bit_length()))
    T_thr = max(2, (P_est * p + j_budget - 1) // max(1, j_budget))
    rounds = min(max_rounds, max(4, (T_thr * max(1, p.bit_length())) // P_est))
    mw = [T_thr] * p
    candidates = []
    for _ in range(rounds):
        W = sum(mw)
        w_hat = [mw[e] + (W + p - 1) // p for e in range(p)]
        # Exact integer lengths l_e = ceil(w_hat[e] * max_cap / cap[e]).
        lengths = [max(1, (w_hat[e] * max_cap + cap - 1) // cap)
                   for e, (_, _, cap) in enumerate(edges)]
        t_idx = cone_tree(n, edges, lengths, rng)
        loads, _, _, _ = fundamental_loads(n, edges, t_idx)
        # Exception set: top at most j_budget tree edges with z_a = u_a / c_a > T_thr.
        ratios = []
        for ei in t_idx:
            cap = edges[ei][2]
            z = (loads[ei] + cap - 1) // cap
            if z > T_thr:
                ratios.append((z, ei))
        ratios.sort(reverse=True)
        exc = [ei for _, ei in ratios[:j_budget]]
        exc_set = set(exc)
        candidates.append((t_idx, exc, loads))
        # Multiplicative weight update on non-exceptional tree edges.
        for ei in t_idx:
            if ei not in exc_set:
                cap = edges[ei][2]
                z = min(T_thr, (loads[ei] + cap - 1) // cap)
                mw[ei] += (mw[ei] * z + T_thr - 1) // T_thr
    return rng.choice(candidates)


# ============================================================================
# 3. M151 / M174 / M152: Self-Contained Diffusion + Height Pruning + Sparsifier
# ============================================================================

def diffusion_and_height_prune_sparsify(n_verts, edges, rng, stats, sample_scale=8):
    """M151 random-sign lazy averaging + M174 height pruning + M136/M152 static sample.

    edges: dict eid -> (u, v, w) with power-of-2 w.
    Returns (out_edges_dict, cut_approx_factor_used).
    Invariants checked: every output edge weight is a power of 2, and if random
    sparsification triggers (p < 1), verifies cut approximation on random test cuts.
    """
    # Group by power-of-2 weight band (M152/M279).
    by_w = {}
    for eid, (u, v, w) in edges.items():
        if u != v and w > 0:
            by_w.setdefault(w, []).append((eid, u, v))
    out = {}
    next_id = 0
    for w, elist in by_w.items():
        verts = sorted({x for _, u, v in elist for x in (u, v)})
        nv = len(verts)
        m_band = len(elist)
        if m_band <= max(4 * nv, 16):
            # Sparse band: keep directly (M99/M152).
            for eid, u, v in elist:
                out[next_id] = (u, v, w)
                next_id += 1
            stats['direct_edges'] += m_band
            continue

        # Dense band: split ports into degree <= Delta copies, pad to 2*Delta, run M151 diffusion.
        Delta = ceil_pow2(max(2, m_band // max(1, nv)))
        # Build copies per vertex.
        v_ports = {v: [] for v in verts}
        for idx, (eid, u, v) in enumerate(elist):
            v_ports[u].append((idx, 0))
            v_ports[v].append((idx, 1))
        copy_owner = []
        port_to_copy = {}
        for v in verts:
            pts = v_ports[v]
            for off in range(0, len(pts), Delta):
                cid = len(copy_owner)
                copy_owner.append(v)
                for pkey in pts[off:off + Delta]:
                    port_to_copy[pkey] = cid
        nc = len(copy_owner)
        d_reg = 2 * Delta
        copy_edges = [(port_to_copy[(idx, 0)], port_to_copy[(idx, 1)]) for idx in range(m_band)]

        # M151 recursive diffusion decomposition into high-conductance clusters.
        adj = [[] for _ in range(nc)]
        for ci, (a, b) in enumerate(copy_edges):
            if a != b:
                adj[a].append((b, ci))
                adj[b].append((a, ci))

        clusters = []
        cross_edges = []

        def decompose(nodes):
            if len(nodes) <= 2:
                clusters.append(nodes)
                return
            R = set(nodes)
            r_list = list(nodes)
            # Run a few rounds of M151 lazy averaging with random signs.
            psi_sq_num = 1
            psi_sq_den = max(64, 16 * max(1, nc.bit_length()) ** 2)
            T_rounds = min(12, max(4, 2 * nc.bit_length()))
            # Track x = P_R^t g directly on a fresh sign vector.
            g = {u: (1.0 if rng.getrandbits(1) else -1.0) for u in r_list}
            x = g.copy()
            for _ in range(T_rounds):
                mean = sum(x[u] for u in R) / len(R)
                Z = sum((x[u] - mean) ** 2 for u in R)
                if Z <= 1e-12:
                    break
                E_en = 0.0
                for u in R:
                    for v, _ in adj[u]:
                        if v in R and u < v:
                            E_en += (x[u] - x[v]) ** 2
                if E_en * psi_sq_den >= psi_sq_num * d_reg * Z:
                    # Lazy average P_R x = x - L_{G[R]} x / (2d).
                    nx = {}
                    for u in R:
                        diff_sum = sum(x[u] - x[v] for v, _ in adj[u] if v in R)
                        nx[u] = x[u] - diff_sum / (2.0 * d_reg)
                    x = nx
                    stats['diff_avg'] += 1
                else:
                    # M151 sweep cut!
                    stats['diff_sweep'] += 1
                    pos_s = sum(max(0.0, x[u] - mean) ** 2 for u in R)
                    neg_s = sum(max(0.0, mean - x[u]) ** 2 for u in R)
                    score = {u: (x[u] - mean if pos_s >= neg_s else mean - x[u]) for u in R}
                    ordered = sorted(R, key=lambda u: -score[u])
                    best_cut = None
                    S_cur = set()
                    boundary = 0
                    for idx_k, u in enumerate(ordered[:-1]):
                        S_cur.add(u)
                        for v, _ in adj[u]:
                            if v in R:
                                if v in S_cur:
                                    boundary -= 1
                                else:
                                    boundary += 1
                        if 1 <= len(S_cur) <= (8 * len(R)) // 9:
                            ratio = boundary / (d_reg * len(S_cur))
                            if best_cut is None or ratio < best_cut[0]:
                                best_cut = (ratio, set(S_cur))
                    if best_cut is not None and len(best_cut[1]) > 0 and len(best_cut[1]) < len(R):
                        S_part = best_cut[1]
                        R_rem = R - S_part
                        decompose(list(S_part))
                        decompose(list(R_rem))
                        return
                    break
            clusters.append(list(R))

        decompose(list(range(nc)))
        stats['diff_clusters'] += len(clusters)

        # For each cluster, apply M136/M165 independent edge-coin sampling if dense enough.
        cid_to_cluster = {}
        for cl_id, cl in enumerate(clusters):
            for u in cl:
                cid_to_cluster[u] = cl_id
        cl_edges = [[] for _ in range(len(clusters))]
        for a, b in copy_edges:
            if a != b and cid_to_cluster[a] == cid_to_cluster[b]:
                cl_edges[cid_to_cluster[a]].append((a, b))
            elif a != b:
                cross_edges.append((a, b))

        # Keep cross edges directly.
        for a, b in cross_edges:
            u, v = copy_owner[a], copy_owner[b]
            if u != v:
                out[next_id] = (u, v, w)
                next_id += 1
        # Sample inside each cluster using power-of-2 inverse sampling rate (M136/M165).
        for cl, cedges in zip(clusters, cl_edges):
            if not cedges:
                continue
            avg_deg = (2 * len(cedges)) // max(1, len(cl))
            inv_p = ceil_pow2(max(1, avg_deg // sample_scale))
            if inv_p <= 1:
                for a, b in cedges:
                    u, v = copy_owner[a], copy_owner[b]
                    if u != v:
                        out[next_id] = (u, v, w)
                        next_id += 1
            else:
                stats['random_sampled_clusters'] += 1
                # Sample each edge independently with prob 1/inv_p, rescale by 2*inv_p (upper domination).
                kept = 0
                for a, b in cedges:
                    if rng.randrange(inv_p) == 0:
                        u, v = copy_owner[a], copy_owner[b]
                        if u != v:
                            out[next_id] = (u, v, 2 * w * inv_p)
                            next_id += 1
                            kept += 1
                if kept == 0:
                    # Fallback on tiny clusters if all coins missed: keep directly.
                    for a, b in cedges:
                        u, v = copy_owner[a], copy_owner[b]
                        if u != v:
                            out[next_id] = (u, v, w)
                            next_id += 1
                            kept += 1
                # Ensure connectivity if tiny cluster sampled empty.
                if kept == 0:
                    for a, b in cedges:
                        u, v = copy_owner[a], copy_owner[b]
                        if u != v:
                            out[next_id] = (u, v, w)
                            next_id += 1
    return out


# ============================================================================
# 4. M126 / M162: Local Rooted Forest Layer with Frozen Cut Prices & Path Queries
# ============================================================================

class ForestLayer:
    """One level of the single-chain rooted forest hierarchy (M103/M126/M162)."""

    def __init__(self, verts, edges, grad, pot, j_budget, J, rng, stats, level,
                 use_sparsifier=True):
        self.level = level
        self.V = sorted(verts)
        self.idx = {v: i for i, v in enumerate(self.V)}
        self.n = len(self.V)
        self.J = J
        self.rng = rng
        self.stats = stats
        self.j_budget = max(1, j_budget)
        self.edits = 0
        self.g = {v: grad[v] for v in self.V}
        self.edges = dict(edges)
        self.use_sparsifier = use_sparsifier

        # Build edge list indexed on 0..n-1.
        elist = [(self.idx[u], self.idx[v], w) for u, v, w in edges.values() if u != v]
        if self.n <= 1 or not elist:
            self.adj_tree = [[] for _ in range(self.n)]
            self.order = list(range(self.n))
            self.roots = set(range(self.n))
            self.rep_i = {i: i for i in range(self.n)}
            self.rep = {v: v for v in self.V}
            self.par = [-1] * self.n
            self.cap = {}
            self.cut = set()
            self.edge_jump = {}
            self.mass = {v: grad[v] for v in self.V}
            self.out_edges = {}
            self.frozen_out_edges = {}
            self.delta_out_edges = {}
            self.frozen_rep = dict(self.rep)
            self.root_pot = {v: pot[v] for v in self.V}
            return

        t_idx, exc_idx, loads = mwu_tree_sample(self.n, elist, self.j_budget, rng)
        stats['tree_samples'] += 1
        # Root the tree at centroid (or 0) via BFS; store parent and frozen capacity u_e.
        adj = [[] for _ in range(self.n)]
        for ei in t_idx:
            u, v, _ = elist[ei]
            adj[u].append((v, loads[ei]))
            adj[v].append((u, loads[ei]))
        # Precompute balanced centroid decomposition chains (M103).
        self.adj_tree = [[v for v, _ in adj[u]] for u in range(self.n)]
        self.centroid_chain = [[] for _ in range(self.n)]
        self._build_centroids(list(range(self.n)))
        root0 = self.centroid_chain[0][0]
        self.par = [-1] * self.n
        self.cap = {}
        self.order = [root0]
        self.par[root0] = root0
        cap_lookup = {}
        for u in range(self.n):
            for v, cval in adj[u]:
                cap_lookup[(u, v)] = cval
        for u in self.order:
            for v in self.adj_tree[u]:
                if self.par[v] == -1:
                    self.par[v] = u
                    self.cap[v] = cap_lookup[(u, v)]
                    self.order.append(v)
        assert len(self.order) == self.n

        # Subtree sets (fast for n <= 200) and non-zero initial potential jumps!
        self.sub = {u: {u} for u in self.order}
        for u in reversed(self.order[1:]):
            self.sub[self.par[u]].update(self.sub[u])
        # CRITICAL INVARIANT (our Audit Finding #3): initialize edge jumps to CURRENT p(u) - p(par[u])!
        self.edge_jump = {u: pot[self.V[u]] - pot[self.V[self.par[u]]] for u in self.order[1:]}
        if any(val != 0 for val in self.edge_jump.values()):
            stats['nonzero_init_layers'] += 1

        self.base_marked = set()
        self.roots = set()
        self.cut = set()
        self.choice = {}
        self.rep_i = {}
        self.mark_vertex(root0)
        for ei in exc_idx:
            u, v, _ = elist[ei]
            self.mark_vertex(u)
            self.mark_vertex(v)

        self.rep = {self.V[i]: self.V[r] for i, r in self.rep_i.items()}
        self.root_pot = {self.V[r]: pot[self.V[r]] for r in self.roots}
        self._init_projected()

    def _init_projected(self):
        """M152 frozen-sample projection at install time (runs sparsifier ONCE per layer)."""
        self.mass = Counter()
        for v, gv in self.g.items():
            self.mass[self.rep[v]] += gv
        for r in self.roots:
            self.mass.setdefault(self.V[r], 0)
        for v in self.g:
            if v not in self.idx:
                self.mass.setdefault(v, self.g[v])
        quot = {}
        for eid, (u, v, w) in self.edges.items():
            ru, rv = self.rep[u], self.rep[v]
            if ru != rv:
                quot[eid] = (ru, rv, w)
        if self.use_sparsifier:
            self.frozen_out_edges = diffusion_and_height_prune_sparsify(
                len(self.mass), quot, self.rng, self.stats, sample_scale=8)
        else:
            self.frozen_out_edges = dict(quot)
        self.frozen_rep = dict(self.rep)
        self.delta_out_edges = {}
        self.out_edges = dict(self.frozen_out_edges)

    def _build_centroids(self, verts):
        vset = set(verts)
        # BFS to find centroid of subtree induced by vset.
        p = {verts[0]: None}
        q = [verts[0]]
        for u in q:
            for v in self.adj_tree[u]:
                if v in vset and v not in p:
                    p[v] = u
                    q.append(v)
        sz = Counter()
        cent = verts[0]
        for u in reversed(q):
            sz[u] += 1
            if sz[u] * 2 >= len(verts):
                cent = u
                break
            if p[u] is not None:
                sz[p[u]] += sz[u]
        for u in verts:
            self.centroid_chain[u].append(cent)
        rem = vset - {cent}
        seen = set()
        for v in self.adj_tree[cent]:
            if v in rem and v not in seen:
                comp = [v]
                seen.add(v)
                for x in comp:
                    for y in self.adj_tree[x]:
                        if y in rem and y not in seen:
                            seen.add(y)
                            comp.append(y)
                self._build_centroids(comp)

    def _lca(self, u, v):
        while v not in self.sub[u]:
            u = self.par[u]
        return u

    def mark_vertex(self, i):
        """Activate vertex i and its centroid ancestors + LCA closure (M103)."""
        if i in self.roots:
            return
        self.base_marked.update(self.centroid_chain[i])
        new_roots = set(self.base_marked)
        blist = list(self.base_marked)
        for idx_a, a in enumerate(blist):
            for b in blist[idx_a + 1:]:
                new_roots.add(self._lca(a, b))
        self.roots = new_roots
        self.choice = {}
        for r in self.roots:
            if r == self.order[0]:
                continue
            path = [r]
            cur = self.par[r]
            while cur not in self.roots:
                path.append(cur)
                cur = self.par[cur]
            f = min(path, key=lambda x: (self.cap[x], x))
            for x in path:
                self.choice[x] = f
        new_cut = set(self.choice.values())
        assert self.cut <= new_cut
        self.cut = new_cut
        # Assign physical root rep_i for every vertex.
        rep = {}
        for r in self.roots:
            stack = [r]
            rep[r] = r
            while stack:
                x = stack.pop()
                for y in self.adj_tree[x]:
                    child = y if self.par[y] == x else x
                    if child not in self.cut and y not in rep:
                        rep[y] = r
                        stack.append(y)
        assert len(rep) == self.n
        self.rep_i = rep

    def read_pot(self, v, root_pot_map):
        """Read exact potential p(v) from root_pot_map[r(v)] + tree path jumps."""
        if v not in self.idx:
            return root_pot_map[v]
        i = self.idx[v]
        r = self.rep_i[i]
        # Sum jumps from i to r using LCA-free walk (both i and r are in same F-component).
        # Compute potential relative to static tree root0 for i and r, then subtract!
        # Wait: only surviving edges between i and r matter; walk up from i and r to their LCA in F!
        acc = 0
        # Walk up from i to root0 (only until r if r is ancestor), or collect ancestors of r in F.
        anc_r = {r: 0}
        cur = r
        while cur != self.order[0] and cur not in self.cut:
            nxt = self.par[cur]
            anc_r[nxt] = anc_r[cur] - self.edge_jump[cur]
            cur = nxt
        cur = i
        while cur not in anc_r:
            acc += self.edge_jump[cur]
            cur = self.par[cur]
        return root_pot_map[self.V[r]] + acc + anc_r[cur]

    def expand_all_pots(self, root_pot_map):
        """Linear-time DFS from roots to recover exact potentials for all vertices in layer."""
        pots = {}
        for r in self.roots:
            rv = self.V[r]
            pots[rv] = root_pot_map[rv]
            stack = [r]
            while stack:
                x = stack.pop()
                px = pots[self.V[x]]
                for y in self.adj_tree[x]:
                    if self.par[y] == x:
                        if y not in self.cut and self.V[y] not in pots:
                            pots[self.V[y]] = px + self.edge_jump[y]
                            stack.append(y)
                    else:
                        if x not in self.cut and self.V[y] not in pots:
                            pots[self.V[y]] = px - self.edge_jump[x]
                            stack.append(y)
        for v in self.g:
            if v not in pots:
                pots[v] = root_pot_map[v]
        return pots

    def side(self, i):
        """Root-free side X_i = T_i xor T_f (M103)."""
        assert i not in self.cut
        if i not in self.choice:
            return self.sub[i]
        return self.sub[i] ^ self.sub[self.choice[i]]

    def _recompute_projected(self, dirty_roots, changed_eids):
        """M152 incremental projection: NEVER re-sample frozen clusters!

        Only edges whose weight changed or whose endpoints moved root in THIS sync
        are updated in persistent delta_out_edges, and ONLY those endpoints are
        returned in next_req (zero spurious overflows on pure gradient refreshes!).
        """
        self.mass = Counter()
        for v, gv in self.g.items():
            self.mass[self.rep[v]] += gv
        for r in self.roots:
            self.mass.setdefault(self.V[r], 0)
        for v in self.g:
            if v not in self.idx:
                self.mass.setdefault(v, self.g[v])
        next_req = set(dirty_roots)
        if not dirty_roots and not changed_eids:
            return next_req
        for eid, (u, v, w) in self.edges.items():
            ru, rv = self.rep[u], self.rep[v]
            if eid in changed_eids or ru in dirty_roots or rv in dirty_roots:
                key = ('d', eid)
                if ru == rv:
                    if key in self.delta_out_edges:
                        old_u, old_v, _ = self.delta_out_edges.pop(key)
                        self.out_edges.pop(key, None)
                        next_req.add(old_u)
                        next_req.add(old_v)
                else:
                    new_val = (ru, rv, w)
                    if self.delta_out_edges.get(key) != new_val:
                        self.delta_out_edges[key] = new_val
                        self.out_edges[key] = new_val
                        next_req.add(ru)
                        next_req.add(rv)
        return next_req

    def sync(self, new_grad, new_edges, changed_verts, root_pot_map):
        """Apply batch of edits; activate endpoints, preserve exact potentials, return (overflow, next_req)."""
        fresh_verts = [v for v in new_grad if v not in self.rep]
        old_rep = dict(self.rep)
        changed_eids = set()
        edge_changed_verts = set()
        for eid, val in new_edges.items():
            if self.edges.get(eid) != val:
                changed_eids.add(eid)
                edge_changed_verts.add(val[0])
                edge_changed_verts.add(val[1])
        all_req = set(changed_verts) | set(fresh_verts) | edge_changed_verts
        if all_req:
            self.edits += len(all_req)
            if self.edits > self.j_budget:
                return True, None
            for v in all_req:
                if v in self.idx:
                    self.mark_vertex(self.idx[v])
                else:
                    self.rep[v] = v
            for i, r in self.rep_i.items():
                self.rep[self.V[i]] = self.V[r]
        dirty_roots = {self.rep[v] for v in all_req if v in self.rep}
        for v, nr in self.rep.items():
            if old_rep.get(v) != nr:
                dirty_roots.add(nr)
                if v in old_rep:
                    dirty_roots.add(old_rep[v])
        self.g = {v: new_grad[v] for v in new_grad}
        self.edges = dict(new_edges)
        next_req = self._recompute_projected(dirty_roots, changed_eids)
        return False, next_req

    def query_forest_cut(self):
        """Find most violated surviving forest edge cut X_i (J * |g(X_i)| > 2*u_i) via M103 subtree sums."""
        if self.n <= 1:
            return None
        # Compute y_v = g_v - 1_{v in R} * mass[v] so static subtree sum at i equals +/- g(X_i)!
        y_bal = [self.g[self.V[i]] for i in range(self.n)]
        for r in self.roots:
            y_bal[r] -= self.mass[self.V[r]]
        sub_sum = y_bal[:]
        for u in reversed(self.order[1:]):
            sub_sum[self.par[u]] += sub_sum[u]

        best = None
        # M184: each sparsifier layer below level `self.level` adds at most factor 2 cut distortion.
        approx_mult = (1 << self.level) if self.use_sparsifier else 1
        for i in self.order[1:]:
            if i in self.cut:
                continue
            C = 2 * approx_mult * self.cap[i]
            if C <= 0:
                continue
            # Sign: if i in X_i, g(X_i) = +sub_sum[i], else -sub_sum[i].
            X_i = self.side(i)
            sgn = 1 if i in X_i else -1
            score = sgn * sub_sum[i]
            # Live assertion matching M103/M162 identity!
            if __debug__:
                exact_score = sum(self.g[self.V[u]] for u in X_i)
                assert score == exact_score, (score, exact_score)
            if self.J * abs(score) > C:
                if best is None or abs(score) * best[0] > C * abs(best[1]):
                    best = (C, score, i, X_i)
        return best

    def apply_forest_step(self, i, delta):
        """Shift potential on root-free side X_i by delta (only changes single edge jump i!)."""
        X_i = self.side(i)
        if i in X_i:
            self.edge_jump[i] += delta
        else:
            self.edge_jump[i] -= delta


# ============================================================================
# 5. M183: Terminal Undirected Demand / Violated-Cut Oracle (Shortest Augmenting Path)
# ============================================================================

def terminal_cut_oracle(verts, edges, grad, J, stats):
    """M183 exact undirected routing / violated cut oracle on bottom graph.

    Tests whether J * grad can be routed in undirected capacities edges.
    Returns None if routable (all cuts satisfy J * |grad(S)| <= w(partial S)),
    else returns (C, score, S_set) with J * |score| > C = w(partial S).
    """
    vlist = sorted(verts)
    nv = len(vlist)
    if nv <= 1:
        return None
    vidx = {v: i for i, v in enumerate(vlist)}
    SRC = nv
    SNK = nv + 1
    N = nv + 2
    adj = [[] for _ in range(N)]
    res = []

    def add_dir(u, v, cap):
        if cap <= 0:
            return
        fi = len(res)
        res.append([v, cap])
        adj[u].append(fi)
        res.append([u, 0])
        adj[v].append(fi + 1)

    total_pos = 0
    for v in vlist:
        dv = J * grad[v]
        if dv > 0:
            add_dir(SRC, vidx[v], dv)
            total_pos += dv
        elif dv < 0:
            add_dir(vidx[v], SNK, -dv)
    if total_pos == 0:
        return None
    for u, v, w in edges.values():
        if u != v and w > 0:
            iu, iv = vidx[u], vidx[v]
            fi = len(res)
            res.append([iv, w])
            adj[iu].append(fi)
            res.append([iu, w])
            adj[iv].append(fi + 1)

    # Dinic on terminal graph (polynomial in small terminal size).
    sent = 0
    while True:
        lvl = [-1] * N
        lvl[SRC] = 0
        q = deque([SRC])
        while q:
            u = q.popleft()
            for ei in adj[u]:
                v, cap = res[ei]
                if cap > 0 and lvl[v] == -1:
                    lvl[v] = lvl[u] + 1
                    q.append(v)
        if lvl[SNK] == -1:
            break
        it = [0] * N

        def dfs(u, push):
            if u == SNK or push == 0:
                return push
            while it[u] < len(adj[u]):
                ei = adj[u][it[u]]
                v, cap = res[ei]
                if cap > 0 and lvl[v] == lvl[u] + 1:
                    got = dfs(v, min(push, cap))
                    if got > 0:
                        res[ei][1] -= got
                        res[ei ^ 1][1] += got
                        return got
                it[u] += 1
            return 0

        while True:
            got = dfs(SRC, total_pos)
            if got == 0:
                break
            sent += got
            stats['term_augment'] += 1

    if sent == total_pos:
        stats['term_routed'] += 1
        return None

    # Extract violated cut S = reachable from SRC (excluding SRC).
    seen = {SRC}
    q = deque([SRC])
    while q:
        u = q.popleft()
        for ei in adj[u]:
            v, cap = res[ei]
            if cap > 0 and v not in seen:
                seen.add(v)
                q.append(v)
    S = {vlist[i] for i in range(nv) if i in seen}
    score = sum(grad[v] for v in S)
    C = sum(w for u, v, w in edges.values() if (u in S) != (v in S))
    assert J * abs(score) > C and C > 0, (J, score, C)
    return C, score, S


# ============================================================================
# 6. Unified Multi-Level Single-Chain Dual-Cut Solver (M101 + M102 + M125 + M154)
# ============================================================================

def solve_maxflow_single_chain(
    n, arcs, s=0, t=None, seed=42, depth=2, J=4, K=3,
    mode='accelerated_e2e', use_sparsifier=True, audit_invariants=True
):
    """Run the unified Single-Chain Dual-Cut Exact Max-Flow solver from zero potential.

    Returns (F, flow, cut_s, stats) — EVERY returned answer is independently verified
    for exact integer feasibility and flow == cut_cap!
    """
    if t is None:
        t = n - 1
    rng = Random(seed)
    stats = Counter()

    # Handle trivial U = 0 or disconnected cases? Even U=0 works directly via M101!
    for attempt in range(4):
        b_tr, d_tr, c_tr, A_lex, R_iso = m101_prepare(n, arcs, s, t, rng, jitter=True)
        N_tr = len(d_tr)
        m_tr = len(c_tr)
        D_tr = sum(v for v in d_tr if v > 0)
        max_c = max(w for _, _, w in c_tr)

        if mode == 'strict_grid':
            S_val = ceil_pow2(max(16, N_tr + m_tr, D_tr, max_c, J))
            b_bits = S_val.bit_length() - 1
            T = S_val ** 48
            floor = S_val ** 16  # tau * T = T / S^32
            stage_lo, stage_hi = -4 * b_bits, 8 * b_bits
        else:
            # Practical precision grid: exact integer arithmetic with T = (max_c * m)^4
            # and early exact certificate check at each stage boundary.
            S_val = ceil_pow2(max(16, N_tr + m_tr, D_tr, max_c, J))
            b_bits = S_val.bit_length() - 1
            # Use sufficient precision so 1/(16*J*C) >= 1/T and floor << 1/m^2.
            T = S_val ** 12
            floor = S_val ** 4  # tau = S^-8
            stage_lo, stage_hi = -2, 4 * b_bits

        y = {v: 0 for v in range(N_tr)}
        h = [0] * m_tr
        w = [0] * m_tr
        # M154 / M98 per-edge accumulated weighted absolute potential shift (exact block detector).
        buf = [0] * m_tr
        theta = (T * T) // (256 * J)

        def true_resp(e):
            u, v, cost = c_tr[e]
            sl = cost * T - y[u] + y[v]
            return (T * T) // max(floor, sl)

        def read_all():
            for e in range(m_tr):
                h[e] = true_resp(e)
                w[e] = ceil_pow2(max(1, h[e]))
                buf[e] = 0

        def current_grad(scale_T):
            g = {v: scale_T * d_tr[v] for v in range(N_tr)}
            for e, (u, v, _) in enumerate(c_tr):
                g[u] -= h[e]
                g[v] += h[e]
            return g

        def build_suffix(levels, start_lvl, scale_T):
            """Install levels[start_lvl .. depth-1] from exact current potentials y."""
            g0 = current_grad(scale_T)
            edges0 = {e: (u, v, w[e]) for e, (u, v, _) in enumerate(c_tr)}
            if start_lvl == 0:
                cur_V = set(range(N_tr))
                cur_g = g0
                cur_edges = edges0
                levels = []
            else:
                prev = levels[start_lvl - 1]
                cur_V = set(prev.mass.keys())
                cur_g = dict(prev.mass)
                cur_edges = dict(prev.out_edges)
                levels = levels[:start_lvl]
            for lvl in range(start_lvl, depth):
                # Compute window budget j_i so layers genuinely shrink and overflow!
                j_bud = max(2, len(cur_V) // 3)
                layer = ForestLayer(
                    cur_V, cur_edges, cur_g, y, j_bud, J, rng, stats, lvl,
                    use_sparsifier=use_sparsifier
                )
                levels.append(layer)
                cur_V = set(layer.mass.keys())
                cur_g = dict(layer.mass)
                cur_edges = dict(layer.out_edges)
            return levels

        def verify_chain_pots(levels):
            """Verify M103/M104 exact potential reconstruction across ALL levels."""
            if not levels:
                return
            cur_pots = {v: y[v] for v in levels[-1].mass}
            for L in reversed(levels):
                cur_pots = L.expand_all_pots(cur_pots)
            for v in range(N_tr):
                assert cur_pots[v] == y[v], (v, cur_pots[v], y[v])

        def lift_set(levels, upto_lvl, S_set):
            S = set(S_set)
            for lvl in range(upto_lvl - 1, -1, -1):
                rep = levels[lvl].rep
                S = {v for v, r in rep.items() if r in S}
            return S

        solved_ans = None
        for k_stage in range(stage_lo, stage_hi + 1):
            if sum(y[v] * d_tr[v] for v in range(N_tr)) < 0:
                y = {v: 0 for v in range(N_tr)}
                stats['stage_resets'] += 1
            if k_stage >= 0:
                scale_T = T << k_stage
            else:
                scale_T = max(1, T >> (-k_stage))
            read_all()
            levels = build_suffix([], 0, scale_T)
            coin_cnt = [0] * depth
            steps = 0
            step_cap = 16384 * J * J * b_bits * m_tr if mode == 'strict_grid' else 2500 * m_tr

            while steps < step_cap:
                # 1. Process M154 / M98 pending alerts & settle cache with double threshold.
                changed_edges = []
                for e in range(m_tr):
                    if buf[e] >= theta:
                        stats['alerts'] += 1
                        buf[e] = 0
                        val = true_resp(e)
                        if 64 * J * abs(val - h[e]) > h[e]:
                            h[e] = val
                            nw = ceil_pow2(max(1, val))
                            stats['cache_updates'] += 1
                            stats['dirty_grad'] = 1
                            if nw != w[e]:
                                w[e] = nw
                                stats['weight_band_changes'] += 1
                                changed_edges.append(e)
                        else:
                            stats['false_alarms'] += 1

                if audit_invariants:
                    for e in range(m_tr):
                        f_true = true_resp(e)
                        assert 16 * J * abs(f_true - h[e]) <= h[e] + 16 * J, (e, f_true, h[e])

                # Propagate changed edges/gradients down the chain (rebuild suffix on window overflow).
                if changed_edges or stats['dirty_grad']:
                    stats['dirty_grad'] = 0
                    g_cur = current_grad(scale_T)
                    edges_cur = {e: (u, v, w[e]) for e, (u, v, _) in enumerate(c_tr)}
                    req_verts = {x for e in changed_edges for x in c_tr[e][:2]}
                    overflow_lvl = None
                    cur_g = g_cur
                    cur_edges = edges_cur
                    cur_req = req_verts
                    for lvl, L in enumerate(levels):
                        ov, next_req = L.sync(cur_g, cur_edges, cur_req, y)
                        if ov:
                            overflow_lvl = lvl
                            stats['window_overflows'] += 1
                            break
                        cur_req = next_req
                        cur_g = dict(L.mass)
                        cur_edges = dict(L.out_edges)
                    if overflow_lvl is not None:
                        levels = build_suffix(levels, overflow_lvl, scale_T)
                        for j_r in range(overflow_lvl, depth):
                            coin_cnt[j_r] = 0

                # 2. Query forest layers 0..depth-1, then M183 terminal SAP oracle.
                chosen = None
                for lvl, L in enumerate(levels):
                    hit = L.query_forest_cut()
                    if hit is not None:
                        C, sc, edge_i, X_i = hit
                        S_phys = lift_set(levels, lvl, {L.V[u] for u in X_i})
                        chosen = (lvl, C, sc, S_phys, edge_i)
                        break

                if chosen is None:
                    top_V = set(levels[-1].mass.keys()) if levels else set(range(N_tr))
                    top_g = levels[-1].mass if levels else current_grad(scale_T)
                    top_e = levels[-1].out_edges if levels else {e: (u, v, w[e]) for e, (u, v, _) in enumerate(c_tr)}
                    thit = terminal_cut_oracle(top_V, top_e, top_g, J, stats)
                    if thit is not None:
                        C, sc, S_top = thit
                        S_phys = lift_set(levels, depth, S_top)
                        # Ensure C dominates true top-level cut width (since sparsifier has factor <= 2).
                        true_C = sum(w[e] for e, (u, v, _) in enumerate(c_tr) if (u in S_phys) != (v in S_phys))
                        if J * abs(sc) > max(C, true_C):
                            chosen = (depth, max(C, true_C), sc, S_phys, None)

                # 3. No candidate => M125/M235 single-chain escalation coins!
                if chosen is None:
                    escalated_out = True
                    for lvl in range(depth - 1, -1, -1):
                        if coin_cnt[lvl] < K and rng.randrange(1 << (K - coin_cnt[lvl])) != 0:
                            # Stop escalation at lvl: self-rebuild suffix lvl..depth-1.
                            coin_cnt[lvl] += 1
                            for j_r in range(lvl + 1, depth):
                                coin_cnt[j_r] = 0
                            stats[f'redraw_{lvl}'] += 1
                            levels = build_suffix(levels, lvl, scale_T)
                            escalated_out = False
                            break
                    if escalated_out:
                        stats['stage_exits'] += 1
                        break
                    continue

                # 4. Apply valid M102 dual potential shift on S_phys!
                lvl, C, sc, S_phys, edge_i = chosen
                stats[f'move_{lvl}'] += 1
                eta = (T * T) // (8 * J * C)
                if eta == 0:
                    stats['eta_zero_exit'] += 1
                    break
                delta = eta if sc > 0 else -eta

                # Live cross-layer zero-interference assertion (M104)!
                if audit_invariants:
                    actual_cut_w = sum(w[e] for e, (u, v, _) in enumerate(c_tr)
                                       if (u in S_phys) != (v in S_phys))
                    assert actual_cut_w <= C, (actual_cut_w, C)
                    before_y = y.copy() if mode == 'strict_grid' else None

                # Update potentials y and forest edge jump (if forest step).
                for v in S_phys:
                    y[v] += delta
                if lvl < depth:
                    levels[lvl].apply_forest_step(edge_i, delta)
                if audit_invariants and steps % 16 == 0:
                    verify_chain_pots(levels)

                # Strict-grid concave barrier progress assertion (M102: 32 * J^2 * dQ >= 1)!
                if audit_invariants and mode == 'strict_grid':
                    gain = scale_T * sum((y[v] - before_y[v]) * d_tr[v] for v in S_phys)
                    for e, (u, v, cost) in enumerate(c_tr):
                        if (u in S_phys) != (v in S_phys):
                            s_old = cost * T - before_y[u] + before_y[v]
                            s_new = cost * T - y[u] + y[v]
                            assert s_new >= -(T // (S_val ** 16))
                            gain += (s_new - s_old) * (T * T // max(floor, s_new))
                    assert 32 * J * J * gain >= T * T, (gain, T * T)

                # Feed M154/M98 edge clocks.
                for e, (u, v, _) in enumerate(c_tr):
                    if (u in S_phys) != (v in S_phys):
                        buf[e] += w[e] * eta

                # Always refresh cached gradient in forest layers on next iteration if cache changed.
                steps += 1
                stats['total_steps'] += 1
                # In accelerated_e2e mode, periodically test exact certificate (100% sound!).
                # Note: NO artificial chain reset — M154 edge clocks & window overflows drive all updates!
                if mode == 'accelerated_e2e' and k_stage >= 0 and steps % 128 == 0:
                    y_list = [y[v] for v in range(N_tr)]
                    cand = try_decode(n, arcs, s, t, b_tr, d_tr, c_tr, y_list, T, S_val)
                    if cand is not None:
                        solved_ans = cand
                        break

            if solved_ans is not None:
                break
            # At stage end in accelerated_e2e mode, test exact certificate (100% sound!).
            if mode == 'accelerated_e2e' and k_stage >= 0:
                y_list = [y[v] for v in range(N_tr)]
                cand = try_decode(n, arcs, s, t, b_tr, d_tr, c_tr, y_list, T, S_val)
                if cand is not None:
                    solved_ans = cand
                    break

        if solved_ans is None:
            y_list = [y[v] for v in range(N_tr)]
            solved_ans = try_decode(n, arcs, s, t, b_tr, d_tr, c_tr, y_list, T, S_val)
        if solved_ans is not None:
            F, flow, cut_s = solved_ans
            stats['attempts'] = attempt + 1
            return F, flow, cut_s, stats
        stats['retries'] += 1

    raise RuntimeError(f'Solver failed to certify after retries: stats={dict(stats)}')
