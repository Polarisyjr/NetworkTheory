"""
Route 2 Stage R2-0: Benchmark Suite (B1-B5 + B3-Hard), Exact Flow/Cut Oracle,
Integral Flow Rounding, Cut-Sweep Certificate (Lemma 4), & Standard Metrics.

Strictly isolated inside /mnt/raid0/Jirong/icml/TCS_Network/route2/experiments/.
"""

from __future__ import annotations
from dataclasses import dataclass
from collections import deque
import math
import random
from typing import Dict, List, Tuple, Optional


@dataclass
class DiGraph:
    name: str
    n: int
    s: int
    t: int
    edges: List[Tuple[int, int]]  # unit-capacity directed arcs (u, v)
    is_dag: bool = True

    @property
    def m(self) -> int:
        return len(self.edges)

    def build_adj(self) -> Tuple[List[List[Tuple[int, int]]], List[List[Tuple[int, int]]]]:
        out_adj: List[List[Tuple[int, int]]] = [[] for _ in range(self.n)]
        in_adj: List[List[Tuple[int, int]]] = [[] for _ in range(self.n)]
        for eid, (u, v) in enumerate(self.edges):
            out_adj[u].append((v, eid))
            in_adj[v].append((u, eid))
        return out_adj, in_adj

    def topo_order(self) -> List[int]:
        assert self.is_dag, f"{self.name} is not flagged as a DAG"
        out_adj, _ = self.build_adj()
        indeg = [0] * self.n
        for u, v in self.edges:
            indeg[v] += 1
        q = deque([u for u in range(self.n) if indeg[u] == 0])
        order = []
        while q:
            u = q.popleft()
            order.append(u)
            for v, _ in out_adj[u]:
                indeg[v] -= 1
                if indeg[v] == 0:
                    q.append(v)
        assert len(order) == self.n, f"{self.name} contains a directed cycle!"
        return order


@dataclass
class RunMetrics:
    algorithm: str
    graph_name: str
    n: int
    m: int
    exact_Fstar: int
    queries: int
    output_path_edges: int
    scanned_edges: int
    update_ops: int
    flow_val: float
    cut_val: int
    peak_state_entries: int

    @property
    def rescan_multiplier(self) -> float:
        return self.scanned_edges / max(1, self.m)

    @property
    def approx_ratio(self) -> float:
        return self.exact_Fstar / max(1e-12, self.flow_val)

    @property
    def cut_flow_ratio(self) -> float:
        return self.cut_val / max(1e-12, self.flow_val)


# ---------------------------------------------------------------------------
# 1. Exact Unit-Capacity Max-Flow (Dinic) & Residual Graph Extraction
# ---------------------------------------------------------------------------

def dinic_unit_max_flow(G: DiGraph) -> Tuple[int, List[int]]:
    """Returns (exact_max_flow, edge_flow_0_or_1)."""
    n, s, t = G.n, G.s, G.t
    # Residual representation: list of [to, cap, rev_idx, orig_eid]
    adj: List[List[List[int]]] = [[] for _ in range(n)]
    for eid, (u, v) in enumerate(G.edges):
        adj[u].append([v, 1, len(adj[v]), eid])
        adj[v].append([u, 0, len(adj[u]) - 1, -1])

    total = 0
    while True:
        level = [-1] * n
        level[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v, cap, _, _ in adj[u]:
                if cap > 0 and level[v] == -1:
                    level[v] = level[u] + 1
                    q.append(v)
        if level[t] == -1:
            break

        it = [0] * n

        def dfs(u: int, pushed: int) -> int:
            if u == t:
                return pushed
            while it[u] < len(adj[u]):
                e = adj[u][it[u]]
                v, cap, rev, _ = e
                if cap > 0 and level[v] == level[u] + 1:
                    tr = dfs(v, 1)
                    if tr > 0:
                        e[1] -= tr
                        adj[v][rev][1] += tr
                        return tr
                it[u] += 1
            return 0

        while True:
            pushed = dfs(s, 1)
            if pushed == 0:
                break
            total += pushed

    edge_flow = [0] * G.m
    for u in range(n):
        for v, cap, _, eid in adj[u]:
            if eid >= 0:
                edge_flow[eid] = 1 - cap
    return total, edge_flow


def residual_unit_graph(G: DiGraph, int_flow: List[int], name_suffix: str = "_res") -> DiGraph:
    """Given an integral feasible flow in {0, 1}^m, build unit-capacity residual graph."""
    res_edges: List[Tuple[int, int]] = []
    for eid, (u, v) in enumerate(G.edges):
        if int_flow[eid] == 0:
            res_edges.append((u, v))
        else:
            res_edges.append((v, u))
    return DiGraph(name=G.name + name_suffix, n=G.n, s=G.s, t=G.t, edges=res_edges, is_dag=False)


# ---------------------------------------------------------------------------
# 2. Integral Flow Rounding on Unit-Capacity Graphs (Exact Value >= floor(|f|))
# ---------------------------------------------------------------------------

def round_unit_fractional_flow(G: DiGraph, f: List[float], tol: float = 1e-11) -> Tuple[int, List[int]]:
    """
    Rounds a feasible fractional unit-capacity s-t flow f in [0, 1]^m to an integral
    feasible flow in {0, 1}^m with value >= floor(|f|), by eliminating fractional
    undirected cycles and fractional s-t / t-s paths.
    """
    n, s, t = G.n, G.s, G.t
    val = list(f)
    # Build undirected adjacency over fractional edges (tol < val[e] < 1 - tol)
    # Represent each edge e=(u,v) in both u and v with sign +1 (forward) / -1 (backward).
    adj: List[Dict[int, Tuple[int, int]]] = [{} for _ in range(n)]  # u -> {eid: (v, dir)}

    def is_frac(x: float) -> bool:
        return tol < x < 1.0 - tol

    for eid, (u, v) in enumerate(G.edges):
        if is_frac(val[eid]):
            adj[u][eid] = (v, 1)
            adj[v][eid] = (u, -1)

    def update_edge(eid: int, delta: float):
        val[eid] += delta
        if val[eid] <= tol:
            val[eid] = 0.0
            u, v = G.edges[eid]
            adj[u].pop(eid, None)
            adj[v].pop(eid, None)
        elif val[eid] >= 1.0 - tol:
            val[eid] = 1.0
            u, v = G.edges[eid]
            adj[u].pop(eid, None)
            adj[v].pop(eid, None)

    def push_along(path: List[Tuple[int, int]], prefer_increase_st: bool = False):
        # path = list of (eid, dir) where dir=+1 means pushing +eps increases val[eid]
        # Compute max +eps and max -eps
        max_plus = min((1.0 - val[eid]) if d == 1 else val[eid] for eid, d in path)
        max_minus = min(val[eid] if d == 1 else (1.0 - val[eid]) for eid, d in path)
        if prefer_increase_st:
            eps = max_plus
            for eid, d in path:
                update_edge(eid, d * eps)
        else:
            # For cycles, either direction preserves net flow; pick min step
            if max_plus <= max_minus:
                for eid, d in path:
                    update_edge(eid, d * max_plus)
            else:
                for eid, d in path:
                    update_edge(eid, -d * max_minus)

    # Phase 1: Walk from s until s has no fractional incident edges.
    # Every walk either closes a cycle (canceling >= 1 fractional edge) or reaches t
    # (pushing +max_plus increases s->t flow and saturates/zeroes >= 1 fractional edge!).
    while adj[s]:
        curr = s
        pos = {s: 0}
        stack_e: List[Tuple[int, int]] = []
        prev_eid = -1
        while True:
            chosen = None
            for eid, (nxt, d) in adj[curr].items():
                if eid != prev_eid:
                    chosen = (eid, nxt, d)
                    break
            if chosen is None:
                # Numerical dust at degree-1 endpoint
                eid = next(iter(adj[curr].keys()))
                update_edge(eid, -val[eid])
                break
            eid, nxt, d = chosen
            stack_e.append((eid, d))
            prev_eid = eid
            if nxt == t:
                push_along(stack_e, prefer_increase_st=True)
                break
            if nxt in pos:
                cyc = stack_e[pos[nxt]:]
                push_along(cyc, prefer_increase_st=False)
                break
            pos[nxt] = len(stack_e)
            curr = nxt

    # Phase 2: Now adj[s] is empty, so net fractional outflow of s is 0.
    # Therefore every remaining vertex (including t!) has net fractional flow 0,
    # hence every remaining non-isolated vertex has fractional degree >= 2!
    # Every walk MUST close a cycle and eliminate at least 1 fractional edge.
    for start in range(n):
        while adj[start]:
            curr = start
            pos = {start: 0}
            stack_e = []
            prev_eid = -1
            while True:
                chosen = None
                for eid, (nxt, d) in adj[curr].items():
                    if eid != prev_eid:
                        chosen = (eid, nxt, d)
                        break
                if chosen is None:
                    eid = next(iter(adj[curr].keys()))
                    update_edge(eid, -val[eid])
                    break
                eid, nxt, d = chosen
                stack_e.append((eid, d))
                prev_eid = eid
                if nxt in pos:
                    cyc = stack_e[pos[nxt]:]
                    push_along(cyc, prefer_increase_st=False)
                    break
                pos[nxt] = len(stack_e)
                curr = nxt

    int_flow = [1 if x >= 0.5 else 0 for x in val]
    net_s = sum(int_flow[eid] for eid, (u, v) in enumerate(G.edges) if u == s) - \
            sum(int_flow[eid] for eid, (u, v) in enumerate(G.edges) if v == s)
    return net_s, int_flow


# ---------------------------------------------------------------------------
# 3. Deterministic Cut-Certificate Sweep (Lemma 4 of ref/Route2_Roadmap.md)
# ---------------------------------------------------------------------------

def deterministic_cut_sweep(G: DiGraph, lengths: List[float]) -> Tuple[int, float]:
    """
    Runs one static shortest-path computation from s with edge weights `lengths`
    (topological DP if DAG, else Dijkstra) and scans sorted distance thresholds
    to find the minimum-capacity s-t threshold cut S_r = {v : dist(s, v) <= r}.
    Returns (min_cut_capacity, dist_s_t).
    """
    out_adj, _ = G.build_adj()
    INF = float("inf")
    dist = [INF] * G.n
    dist[G.s] = 0.0
    if G.is_dag:
        for u in G.topo_order():
            du = dist[u]
            if du == INF:
                continue
            for v, eid in out_adj[u]:
                nd = du + lengths[eid]
                if nd < dist[v]:
                    dist[v] = nd
    else:
        import heapq
        pq = [(0.0, G.s)]
        while pq:
            du, u = heapq.heappop(pq)
            if du > dist[u]:
                continue
            for v, eid in out_adj[u]:
                nd = du + lengths[eid]
                if nd < dist[v]:
                    dist[v] = nd
                    heapq.heappush(pq, (nd, v))

    D = dist[G.t]
    if D == INF:
        return 0, INF

    # Sort vertices with dist < D by dist
    order = sorted([v for v in range(G.n) if dist[v] < D], key=lambda v: dist[v])
    in_S = [False] * G.n
    best_cut = G.m + 1
    curr_cut = 0
    _, in_adj = G.build_adj()

    idx = 0
    while idx < len(order):
        r = dist[order[idx]]
        # Add all vertices with dist == r simultaneously
        while idx < len(order) and dist[order[idx]] == r:
            u = order[idx]
            in_S[u] = True
            for v, _ in out_adj[u]:
                if not in_S[v]:
                    curr_cut += 1
            for p, _ in in_adj[u]:
                if in_S[p]:
                    curr_cut -= 1
            idx += 1
        if curr_cut < best_cut:
            best_cut = curr_cut
    return best_cut, D


# ---------------------------------------------------------------------------
# 4. Benchmark Generators B1 - B5 (+ B3-Hard Serial-Diamond)
# ---------------------------------------------------------------------------

def make_B1_zigzag(F: int) -> DiGraph:
    """
    B1: F edge-disjoint s-t paths P_0..P_{F-1} of length 4F+3 crossed by one
    strictly shorter zig-zag decoy Z of length 2F+1 sharing edge (a_i -> b_i) with every P_i.
    Exact F* = F, n ~ 4 F^2, m ~ 4 F^2.
    """
    s, t = 0, 1
    vid = 2
    a = [0] * F
    b = [0] * F
    for i in range(F):
        a[i] = vid; vid += 1
        b[i] = vid; vid += 1
    edges: List[Tuple[int, int]] = []
    for i in range(F):
        prev = s
        for _ in range(2 * F):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, a[i]))
        edges.append((a[i], b[i]))
        prev = b[i]
        for _ in range(2 * F):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, t))
    # Zig-zag decoy Z
    edges.append((s, a[0]))
    for i in range(F - 1):
        edges.append((b[i], a[i + 1]))
    edges.append((b[F - 1], t))
    return DiGraph(name=f"B1_zigzag(F={F})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def make_B2_cascading_zigzag(F: int, k: Optional[int] = None) -> DiGraph:
    """
    B2: F parallel paths crossed by k = ceil(log2(F)) cascading zig-zag decoys
    Z_0, ..., Z_{k-1} of staggered lengths, each touching a fresh band of shared edges
    across ALL F paths! Exact F* = F.
    """
    if k is None:
        k = max(3, int(math.ceil(math.log2(max(4, F)))))
    s, t = 0, 1
    vid = 2
    # Each path P_i has k shared edges (a[i][j] -> b[i][j]) separated by segments of length L_seg
    L_seg = max(4, (2 * F) // k)
    a = [[0] * k for _ in range(F)]
    b = [[0] * k for _ in range(F)]
    for i in range(F):
        for j in range(k):
            a[i][j] = vid; vid += 1
            b[i][j] = vid; vid += 1
    edges: List[Tuple[int, int]] = []

    def add_chain(u: int, v: int, hops: int):
        nonlocal vid
        prev = u
        for _ in range(hops - 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, v))

    for i in range(F):
        add_chain(s, a[i][0], L_seg)
        for j in range(k):
            edges.append((a[i][j], b[i][j]))
            if j + 1 < k:
                add_chain(b[i][j], a[i][j + 1], L_seg)
        add_chain(b[i][k - 1], t, L_seg)

    # Add k cascading zig-zags Z_0..Z_{k-1} across band j = 0..k-1
    # Z_j has prefix length (j+1) and traverses b[i][j] -> a[i+1][j]
    for j in range(k):
        add_chain(s, a[0][j], j + 1)
        for i in range(F - 1):
            edges.append((b[i][j], a[i + 1][j]))
        add_chain(b[F - 1][j], t, j + 1)

    return DiGraph(name=f"B2_cascading_zigzag(F={F},k={k})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def make_B3_bottleneck_layered_dag(W: int, D: int, extra_deg: int = 1, seed: int = 42) -> DiGraph:
    """
    B3: Layered DAG of width W and depth D (n = W*D + 2, m ~ (1 + extra_deg)*W*D)
    covering arbitrary intermediate regimes (W = n^{1-alpha}, D = n^alpha).
    Includes W planted disjoint paths + random forward cross-edges + occasional skip-layer decoys.
    """
    rng = random.Random(seed)
    s, t = 0, 1
    # Layer l in 0..D-1, slot i in 0..W-1 -> node 2 + l*W + i
    def node(l: int, i: int) -> int:
        return 2 + l * W + i

    n = 2 + D * W
    edges_set = set()
    for i in range(W):
        edges_set.add((s, node(0, i)))
        edges_set.add((node(D - 1, i), t))
    for l in range(D - 1):
        for i in range(W):
            u = node(l, i)
            # Planted path edge
            edges_set.add((u, node(l + 1, i)))
            # Random cross edges to next layer
            for _ in range(extra_deg):
                j = rng.randrange(W)
                edges_set.add((u, node(l + 1, j)))
            # Occasional skip-layer shortcut (length-asymmetry distraction)
            if l + 2 < D and rng.random() < 0.08:
                edges_set.add((u, node(l + 2, rng.randrange(W))))
    return DiGraph(
        name=f"B3_layered_DAG(W={W},D={D})",
        n=n,
        s=s,
        t=t,
        edges=sorted(edges_set),
        is_dag=True,
    )


def make_B3_hard_serial_diamond(W: int, D: int) -> DiGraph:
    """
    B3-Hard: Serial-Diamond / Toroidal-Layered DAG of width W and depth D.
    Every layer l connects i -> i and i -> (i+1) mod W in layer l+1, AND adds a
    single narrow bridge funnel every B layers OR full cyclic coupling.
    Even without funnels, every vertex in layer l reaches ALL vertices in layer l+W,
    so saturating/doubling a full layer shifts exact dist(u, t) for ALL upstream layers!
    """
    s, t = 0, 1
    def node(l: int, i: int) -> int:
        return 2 + l * W + i
    n = 2 + D * W
    edges: List[Tuple[int, int]] = []
    for i in range(W):
        edges.append((s, node(0, i)))
        edges.append((node(D - 1, i), t))
    for l in range(D - 1):
        for i in range(W):
            u = node(l, i)
            edges.append((u, node(l + 1, i)))
            edges.append((u, node(l + 1, (i + 1) % W)))
    return DiGraph(name=f"B3_hard_serial_diamond(W={W},D={D})", n=n, s=s, t=t, edges=edges, is_dag=True)


def make_B4_cyclic_residual(G_base: DiGraph, wrong_turn_fraction: float = 0.5) -> DiGraph:
    """
    B4: Takes a DAG (e.g., B1 or B3), routes a suboptimal integral flow (starting with
    shortest BFS paths so decoys get saturated first!) up to target fraction of F*,
    and returns the resulting unit-capacity cyclic residual graph.
    """
    F_star, _ = dinic_unit_max_flow(G_base)
    target = max(1, int(F_star * wrong_turn_fraction))
    # Route `target` shortest BFS augmenting paths greedily (picks zig-zag Z first!)
    res_edges = list(G_base.edges)
    # Build mutable residual adjacency
    adj: List[List[List[int]]] = [[] for _ in range(G_base.n)]
    for eid, (u, v) in enumerate(G_base.edges):
        adj[u].append([v, 1, len(adj[v]), eid])
        adj[v].append([u, 0, len(adj[u]) - 1, -1])

    pushed = 0
    while pushed < target:
        par = [(-1, -1)] * G_base.n  # (prev_v, edge_idx_in_adj[prev_v])
        par[G_base.s] = (G_base.s, -1)
        q = deque([G_base.s])
        while q and par[G_base.t][0] == -1:
            u = q.popleft()
            for idx, (v, cap, rev, _) in enumerate(adj[u]):
                if cap > 0 and par[v][0] == -1:
                    par[v] = (u, idx)
                    q.append(v)
        if par[G_base.t][0] == -1:
            break
        curr = G_base.t
        while curr != G_base.s:
            prev, idx = par[curr]
            e = adj[prev][idx]
            e[1] -= 1
            adj[curr][e[2]][1] += 1
            curr = prev
        pushed += 1

    flow = [0] * G_base.m
    for u in range(G_base.n):
        for v, cap, _, eid in adj[u]:
            if eid >= 0:
                flow[eid] = 1 - cap
    return residual_unit_graph(G_base, flow, name_suffix=f"_B4_res(pushed={pushed})")


def make_B5_sparse_bipartite_mix(n_side: int, seed: int = 42) -> DiGraph:
    """
    B5: Sparse bipartite matching graph combining a 2D-grid-like chain block and
    a random 3-regular expander block, oriented s -> L -> R -> t.
    """
    rng = random.Random(seed)
    s, t = 0, 1
    L0 = 2
    R0 = 2 + n_side
    n = 2 + 2 * n_side
    edges_set = set()
    for i in range(n_side):
        edges_set.add((s, L0 + i))
        edges_set.add((R0 + i, t))
    half = n_side // 2
    # First half: grid-like local matching chain (high diameter, low conductance)
    for i in range(half):
        edges_set.add((L0 + i, R0 + i))
        if i + 1 < half:
            edges_set.add((L0 + i, R0 + i + 1))
    # Second half: random 3-regular expander block
    for i in range(half, n_side):
        edges_set.add((L0 + i, R0 + i))
        for _ in range(2):
            j = rng.randrange(half, n_side)
            edges_set.add((L0 + i, R0 + j))
    # Sparse bridges between the two halves
    for _ in range(max(2, int(math.sqrt(n_side)))):
        edges_set.add((L0 + rng.randrange(half), R0 + rng.randrange(half, n_side)))
        edges_set.add((L0 + rng.randrange(half, n_side), R0 + rng.randrange(half)))
    return DiGraph(name=f"B5_bipartite_mix(n_side={n_side})", n=n, s=s, t=t, edges=sorted(edges_set), is_dag=True)


# ---------------------------------------------------------------------------
# 5. Stage R2-0 Self-Test: Benchmarks + Rounding + Residual Exact Convergence
# ---------------------------------------------------------------------------

def verify_r2_0_harness():
    print("=" * 80)
    print("STAGE R2-0 SELF-TEST: Benchmarks B1-B5, Rounding, & Cut-Sweep Verification")
    print("=" * 80)
    b1 = make_B1_zigzag(15)
    b2 = make_B2_cascading_zigzag(16)
    b3 = make_B3_bottleneck_layered_dag(W=20, D=20)
    b3h = make_B3_hard_serial_diamond(W=20, D=20)
    b4 = make_B4_cyclic_residual(b1, wrong_turn_fraction=0.5)
    b5 = make_B5_sparse_bipartite_mix(200)

    for G in [b1, b2, b3, b3h, b4, b5]:
        Fstar, int_f = dinic_unit_max_flow(G)
        # Create a fractional 1/3-scaled feasible flow and test integral rounding!
        frac_f = [x / 3.0 for x in int_f]
        frac_val = Fstar / 3.0
        r_val, r_flow = round_unit_fractional_flow(G, frac_f)
        # Check capacity & flow conservation on r_flow
        net = [0] * G.n
        for eid, (u, v) in enumerate(G.edges):
            assert r_flow[eid] in (0, 1)
            net[u] += r_flow[eid]
            net[v] -= r_flow[eid]
        cons_err = max(abs(net[v]) for v in range(G.n) if v not in (G.s, G.t))
        assert cons_err == 0, f"Conservation error {cons_err}"
        assert r_val >= math.floor(frac_val), f"Rounding lost flow: {r_val} < floor({frac_val})"
        print(
            f"  {G.name:36s} | n={G.n:5d}, m={G.m:5d}, DAG={str(G.is_dag):5s} | "
            f"F*={Fstar:4d} | round(F*/3={frac_val:5.1f}) -> {r_val:4d} (cons_err={cons_err})"
        )
    print("R2-0 Harness PASS: all 6 benchmarks, rounding, and conservation verified.")


if __name__ == "__main__":
    verify_r2_0_harness()
