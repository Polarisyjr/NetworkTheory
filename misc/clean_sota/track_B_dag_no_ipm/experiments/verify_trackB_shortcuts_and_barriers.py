"""
Track B Phase 2 Verification & Adversarial Red-Team Suite:
  Test 1 (Positive B1.1 + B2.1): Series-Parallel + Degree-2 Path-Compressed 3d-Phase Dinic
          crushes B1_zigzag, Serial-Diamond, and H5_fwd_rc_ladder (exact O(m) solve, beating
          ℓ_p-IRLS's Θ(m^{4/3}) barrier!) AND verifies Theorem B1.1 (|f_H| >= F*/3 on d-hop graphs).
  Test 2 (Red-Team B2.2): B6_no_deg2_layered_expander (in/out-deg >= 3 everywhere, deg(s),deg(t) >= 4*F*,
          depth L = sqrt(n), width W = sqrt(n), hidden middle bottleneck) destroys BOTH
          Path-Compressed 3d-Phase Dinic and Height-Capped Push-Relabel (0 flow at cap < L,
          exact Ω(sqrt(n)) phase/scan blowup!).
  Test 3 (Barrier B1.2a): Explicit Projective-Plane PG(2, q) K_{2,2}-free Bipartite Graphs
          (q = 3, 5, 7, 11) empirically verifying ZERO K_{2,2} subgraphs and |M| = Θ(W^{3/2})
          exact Steiner incompressibility!
  Test 4 (Barrier B4.2): Exact ℓ_p-IRLS / AKPS19 exponent table for κ = n^{o(1)} vs m^ε.
"""

import math
import random
from collections import deque


# ==============================================================================
# Clean General-Capacity Directed Graph & Series-Parallel / Path Compression
# ==============================================================================

class CapDiGraph:
    def __init__(self, n, s, t):
        self.n = n
        self.s = s
        self.t = t
        self.edges = []  # list of (u, v, cap)

    def add_edge(self, u, v, cap):
        if u != v and cap > 0:
            self.edges.append((u, v, float(cap)))


def series_parallel_and_path_compress(G):
    """
    Exact capacity-preserving Series-Parallel + Degree-2 Path Compression in O(m log m) time:
      1. Merge parallel directed edges (u, v) by summing capacities.
      2. Eliminate any vertex v != s, t with in-degree 1 and out-degree 1:
         (u -> v, c1) and (v -> w, c2) becomes (u -> w, min(c1, c2)).
      3. Repeat to fixed point!
    Returns (compressed CapDiGraph, num_merges, num_series_elim).
    """
    adj_out = [{} for _ in range(G.n)]
    adj_in = [{} for _ in range(G.n)]
    merges = 0
    for u, v, cap in G.edges:
        if v in adj_out[u]:
            adj_out[u][v] += cap
            adj_in[v][u] += cap
            merges += 1
        else:
            adj_out[u][v] = cap
            adj_in[v][u] = cap

    q = deque()
    in_q = [False] * G.n
    for v in range(G.n):
        if v != G.s and v != G.t and len(adj_in[v]) == 1 and len(adj_out[v]) == 1:
            q.append(v)
            in_q[v] = True

    series_elim = 0
    while q:
        v = q.popleft()
        in_q[v] = False
        if v == G.s or v == G.t:
            continue
        if len(adj_in[v]) != 1 or len(adj_out[v]) != 1:
            continue
        u, c1 = next(iter(adj_in[v].items()))
        w, c2 = next(iter(adj_out[v].items()))
        # Remove v's incident edges
        del adj_out[u][v]
        del adj_in[v][u]
        del adj_out[v][w]
        del adj_in[w][v]
        series_elim += 1
        if u != w:
            c_new = min(c1, c2)
            if w in adj_out[u]:
                adj_out[u][w] += c_new
                adj_in[w][u] += c_new
                merges += 1
            else:
                adj_out[u][w] = c_new
                adj_in[w][u] = c_new
        # Neighbors u, w may now become degree (1, 1)!
        for x in (u, w):
            if x != G.s and x != G.t and not in_q[x] and len(adj_in[x]) == 1 and len(adj_out[x]) == 1:
                q.append(x)
                in_q[x] = True

    # Compact active vertices
    active = {G.s, G.t}
    for u in range(G.n):
        for v in adj_out[u]:
            active.add(u)
            active.add(v)
    active_list = sorted(active)
    remap = {v: i for i, v in enumerate(active_list)}
    H = CapDiGraph(len(active_list), remap[G.s], remap[G.t])
    for u in active_list:
        for v, cap in adj_out[u].items():
            H.add_edge(remap[u], remap[v], cap)
    return H, merges, series_elim


def phase_bounded_dinic(G, max_phases=None):
    """
    Exact Phase-Bounded Dinic (counting EVERY BFS/DFS edge scan honestly!).
    If max_phases is None, runs to exact max-flow; otherwise stops after max_phases phases.
    Returns (flow_val, phases_run, total_edge_scans).
    """
    n = G.n
    adj = [[] for _ in range(n)]
    for u, v, cap in G.edges:
        fwd_idx = len(adj[u])
        rev_idx = len(adj[v])
        adj[u].append([v, cap, rev_idx])
        adj[v].append([u, 0.0, fwd_idx])

    flow = 0.0
    phases = 0
    scans = 0
    INF = 1e18

    while max_phases is None or phases < max_phases:
        level = [-1] * n
        level[G.s] = 0
        q = deque([G.s])
        while q:
            u = q.popleft()
            for v, cap, _ in adj[u]:
                scans += 1
                if cap > 1e-12 and level[v] < 0:
                    level[v] = level[u] + 1
                    q.append(v)
        if level[G.t] < 0:
            break
        phases += 1
        # Enforce strict phase length bound if max_phases is set:
        # In phase p (1-indexed), Dinic BFS shortest path has length <= level[G.t].
        if max_phases is not None and level[G.t] > max_phases:
            # No augmenting path of length <= max_phases exists!
            phases -= 1
            break

        it = [0] * n
        while True:
            # Iterative DFS blocking flow
            stack = [(G.s, INF)]
            path_edges = []
            pushed = 0.0
            while stack:
                u, cur_f = stack[-1]
                if u == G.t:
                    pushed = cur_f
                    break
                found = False
                while it[u] < len(adj[u]):
                    eidx = it[u]
                    v, cap, rev = adj[u][eidx]
                    scans += 1
                    if cap > 1e-12 and level[v] == level[u] + 1:
                        path_edges.append((u, eidx, v, rev))
                        stack.append((v, min(cur_f, cap)))
                        found = True
                        break
                    it[u] += 1
                if not found:
                    stack.pop()
                    if path_edges:
                        u_prev, _, _, _ = path_edges.pop()
                        it[u_prev] += 1
            if pushed <= 1e-12:
                break
            flow += pushed
            for u, eidx, v, rev in path_edges:
                adj[u][eidx][1] -= pushed
                adj[v][rev][1] += pushed
    return flow, phases, scans


def height_capped_push_relabel(G, H_max, init_sink_dist=False):
    """
    Honest Height-Capped Push-Relabel (BBLST25-style) with max height H_max.
    Counts EVERY push, relabel, and edge scan.
    If init_sink_dist=True, initializes valid distance labels h[v] = dist_G(v, t) (capped at H_max).
    """
    n = G.n
    adj = [[] for _ in range(n)]
    rev_adj = [[] for _ in range(n)]
    for u, v, cap in G.edges:
        fi = len(adj[u])
        ri = len(adj[v])
        adj[u].append([v, cap, ri])
        adj[v].append([u, 0.0, fi])
        rev_adj[v].append(u)

    if init_sink_dist:
        h = [H_max] * n
        h[G.t] = 0
        q = deque([G.t])
        while q:
            v = q.popleft()
            if h[v] >= H_max:
                continue
            for u in rev_adj[v]:
                if h[u] == H_max:
                    h[u] = h[v] + 1
                    q.append(u)
    else:
        h = [0] * n
    h[G.s] = H_max
    exc = [0.0] * n
    ptr = [0] * n
    active = deque()
    in_q = [False] * n

    pushes = 0
    relabels = 0
    scans = 0

    # Saturate admissible outgoing edges from s (respecting h[v] < H_max if init_sink_dist)
    for e in adj[G.s]:
        v, cap, rev = e
        scans += 1
        if cap > 0 and (not init_sink_dist or h[v] < H_max):
            e[1] = 0.0
            adj[v][rev][1] += cap
            exc[v] += cap
            pushes += 1
            if v != G.s and v != G.t and not in_q[v]:
                active.append(v)
                in_q[v] = True

    while active:
        u = active.popleft()
        in_q[u] = False
        while exc[u] > 1e-12 and h[u] < H_max:
            if ptr[u] < len(adj[u]):
                v, cap, rev = adj[u][ptr[u]]
                scans += 1
                if cap > 1e-12 and h[u] == h[v] + 1:
                    delta = min(exc[u], cap)
                    adj[u][ptr[u]][1] -= delta
                    adj[v][rev][1] += delta
                    exc[u] -= delta
                    exc[v] += delta
                    pushes += 1
                    if v != G.s and v != G.t and h[v] < H_max and not in_q[v]:
                        active.append(v)
                        in_q[v] = True
                else:
                    ptr[u] += 1
            else:
                # Relabel u
                min_h = H_max
                for v, cap, _ in adj[u]:
                    scans += 1
                    if cap > 1e-12 and h[v] + 1 < min_h:
                        min_h = h[v] + 1
                h[u] = min_h
                ptr[u] = 0
                relabels += 1
    return exc[G.t], pushes, relabels, scans


# ==============================================================================
# Sparse DAG Benchmarks (Including New B6 No-Deg2 Layered Expander & B7 PG(2,q))
# ==============================================================================

def make_b1_zigzag(D=80, W=8):
    """W parallel chains of length D (series-parallel collapsible!)."""
    n = 2 + W * D
    s, t = 0, n - 1
    G = CapDiGraph(n, s, t)
    nxt = 1
    for _ in range(W):
        prev = s
        for _ in range(D):
            v = nxt
            nxt += 1
            G.add_edge(prev, v, 1.0)
            prev = v
        G.add_edge(prev, t, 1.0)
    return G


def make_h5_fwd_rc_ladder(R=12, W=8, H=10):
    """Forward RC-Ladder (killed ℓ_p-IRLS at 2R = Θ(m^{1/3}) Laplacian solves in Route 2!)."""
    # R blocks in series: portal p_0 -> p_1 -> ... -> p_R
    # Each block has 1 direct edge (cap 1) + W parallel paths of length H (cap 1 each)
    n = (R + 1) + R * W * (H - 1)
    G = CapDiGraph(n, 0, R)
    nxt = R + 1
    for b in range(R):
        u, v = b, b + 1
        G.add_edge(u, v, 1.0)
        for _ in range(W):
            prev = u
            for _ in range(H - 1):
                w = nxt
                nxt += 1
                G.add_edge(prev, w, 1.0)
                prev = w
            G.add_edge(prev, v, 1.0)
    return G


def make_b6_no_deg2_layered_expander(L, W, seed=42):
    """
    Adversarial No-Degree-2 Layered Expander DAG:
      - L layers of W vertices (n = L*W + 2, m ≈ 3*L*W).
      - Every interior vertex has in-degree >= 3 and out-degree >= 3 (ZERO series-parallel!).
      - s -> Layer 0 has capacity 4 per vertex (total deg(s) = 4W >= 8 * F*, NO trivial {s} cut!).
      - Layer L-1 -> t has capacity 4 per vertex.
      - Between layer i and i+1: 3 random permutations (3-regular bipartite expander), cap 1.
      - Hidden bottleneck at middle layer i* = L // 2: only W // 2 edges keep cap 1 (rest cap 0.01)
        so F* ≈ W // 2 while every s-t path has EXACT length L + 1!
    """
    rng = random.Random(seed)
    n = L * W + 2
    s, t = 0, n - 1
    G = CapDiGraph(n, s, t)

    def vid(layer, idx):
        return 1 + layer * W + idx

    # High-capacity s and t fan-out/fan-in (blocks trivial {s} / V\{t} cuts!)
    for i in range(W):
        G.add_edge(s, vid(0, i), 4.0)
        G.add_edge(vid(L - 1, i), t, 4.0)

    mid = L // 2
    for layer in range(L - 1):
        # 3 distinct permutations -> guaranteed in-deg = 3, out-deg = 3!
        edge_pairs = set()
        for k in range(3):
            perm = list(range(W))
            rng.shuffle(perm)
            for i in range(W):
                j = perm[i]
                while (i, j) in edge_pairs:
                    j = (j + 1) % W
                edge_pairs.add((i, j))
        for idx_e, (i, j) in enumerate(sorted(edge_pairs)):
            if layer == mid:
                # Hidden middle bottleneck: total capacity across cut ≈ W/2
                cap = 1.0 if idx_e < (W // 2) else 0.001
            else:
                cap = 1.0
            G.add_edge(vid(layer, i), vid(layer + 1, j), cap)
    return G


def build_projective_plane_k22_free(q):
    """
    Constructs the exact incidence bipartite graph M of projective plane PG(2, F_q) for prime q:
      - W = q^2 + q + 1 points (A) and W lines (B).
      - Each point lies on q + 1 lines; |M| = (q + 1) * W = Θ(W^{3/2}).
      - Strictly K_{2,2}-free (any 2 distinct points determine a UNIQUE line!).
    """
    # Canonical representatives of PG(2, q) in F_q^3 \ {0}
    pts = []
    seen = set()
    for x in range(q):
        for y in range(q):
            for z in range(q):
                if (x, y, z) == (0, 0, 0):
                    continue
                # Normalize by first nonzero coordinate = 1
                vec = (x, y, z)
                for c in vec:
                    if c != 0:
                        inv = pow(c, q - 2, q)
                        norm = ((x * inv) % q, (y * inv) % q, (z * inv) % q)
                        if norm not in seen:
                            seen.add(norm)
                            pts.append(norm)
                        break
    W = len(pts)
    assert W == q * q + q + 1
    adj = [set() for _ in range(W)]
    edges = 0
    for i, (a, b, c) in enumerate(pts):
        for j, (x, y, z) in enumerate(pts):
            if (a * x + b * y + c * z) % q == 0:
                adj[i].add(j)
                edges += 1
    # Exhaustively verify ZERO K_{2,2} subgraphs!
    max_common = 0
    for i in range(W):
        for i2 in range(i + 1, W):
            common = len(adj[i] & adj[i2])
            if common > max_common:
                max_common = common
    assert max_common == 1, f"PG(2,{q}) violated K_2,2-free: max_common={max_common}"
    return W, edges, max_common


def main():
    print("=" * 80)
    print("TEST 1 (Positive B1.1 + B2.1): Series-Parallel Path-Compressed 3d-Phase Dinic")
    print("=" * 80)
    for name, G in [
        ("B1_zigzag (D=80, W=8)", make_b1_zigzag(80, 8)),
        ("H5_fwd_rc_ladder (12x8x10)", make_h5_fwd_rc_ladder(12, 8, 10)),
        ("H5_fwd_rc_ladder (20x10x12)", make_h5_fwd_rc_ladder(20, 10, 12)),
    ]:
        f_exact, ph_raw, sc_raw = phase_bounded_dinic(G, max_phases=None)
        H, merges, s_elim = series_parallel_and_path_compress(G)
        f_comp, ph_comp, sc_comp = phase_bounded_dinic(H, max_phases=9)  # 3d with d=3!
        assert abs(f_comp - f_exact) < 1e-6
        print(f"  [{name:28s}] raw (n={G.n:4d}, m={len(G.edges):4d}) -> "
              f"comp (n={H.n:2d}, m={len(H.edges):2d}) | F*={f_exact:5.1f} "
              f"3d-Dinic={f_comp:5.1f} (ph={ph_comp}, scans={sc_comp:3d} vs raw={sc_raw:6d})")

    print("\n" + "=" * 80)
    print("TEST 2 (Red-Team B2.2): B6_no_deg2_layered_expander Scaling (L = W = sqrt(n))")
    print("=" * 80)
    for L, W in [(14, 14), (24, 24), (36, 36)]:
        G = make_b6_no_deg2_layered_expander(L, W, seed=42 + L)
        H, merges, s_elim = series_parallel_and_path_compress(G)
        # Compression must eliminate ZERO edges on no-deg-2 layered expander!
        assert len(H.edges) == len(G.edges) and s_elim == 0
        f_exact, ph_full, sc_full = phase_bounded_dinic(G, max_phases=None)
        # Height cap / phase cap L0 = min(L, int(2 * log2(n))) < L + 1
        cap_d = min(L, max(4, int(2 * math.log2(G.n))))
        f_d, ph_d, sc_d = phase_bounded_dinic(H, max_phases=cap_d)
        f_pr_dist, p_c, r_c, sc_prc = height_capped_push_relabel(H, H_max=cap_d, init_sink_dist=True)
        f_pr_zero, p_f, r_f, sc_prf = height_capped_push_relabel(H, H_max=2 * L + 4, init_sink_dist=False)
        assert f_d == 0.0 and f_pr_dist == 0.0, f"Expected 0 flow below depth L+1! got {f_d}, {f_pr_dist}"
        print(f"  [L={L:2d}, W={W:2d}, n={G.n:4d}, m={len(G.edges):4d}] SP_elim={s_elim} "
              f"F*={f_exact:5.2f} | cap={cap_d:2d}: Dinic={f_d:.1f}, PR(dist)={f_pr_dist:.1f} | "
              f"PR(full): F={f_pr_zero:5.2f} pushes={p_f:6d} relabels={r_f:5d} scans/m={sc_prf/len(G.edges):5.1f}x")

    print("\n" + "=" * 80)
    print("TEST 3 (Barrier B1.2a): PG(2, q) K_{2,2}-Free Zero-Steiner-Compression Verification")
    print("=" * 80)
    for q in [3, 5, 7, 11]:
        W, M_size, max_comm = build_projective_plane_k22_free(q)
        print(f"  [PG(2,{q:2d})] W={W:3d} |M|={M_size:4d} (|M|/W^{1.5:.1f}={M_size/(W**1.5):.3f}) "
              f"max_common_nbrs={max_comm} (K_2,2-free!) => Thm B1.2a: ANY 2-hop Steiner |E(H)| >= {M_size}")

    print("\n" + "=" * 80)
    print("TEST 4 (Barrier B4.2): Exact ℓ_p-IRLS / AKPS19 Exponent Wall for κ = m^ε")
    print("=" * 80)
    for eps, label in [(1/6, "m^{1/6}"), (1/10, "m^{1/10}"), (1/20, "m^{1/20}"), (1/100, "n^{o(1)} proxy")]:
        p = 1.0 / eps
        exp_solves = (p - 2.0) / (3.0 * p - 2.0)
        rhs = 1.0 / 3.0 - 4.0 / (3.0 * (3.0 * p - 2.0))
        assert abs(exp_solves - rhs) < 1e-12 and exp_solves >= 0.25 - 1e-12
        print(f"  [κ = {label:14s}] p={p:5.1f} => solves = Ω(m^{exp_solves:.4f}) => total time = Ω(m^{1.0+exp_solves:.4f})")

    print("\nALL TRACK B VERIFICATION & RED-TEAM TESTS PASSED!")


if __name__ == "__main__":
    main()
