#!/usr/bin/env python3
"""
Experiment 1 (Round 3 - Target Beta):
Mechanism 1 & Mechanism 2 Barriers:
  (1A) Connected-Cluster Contraction on High-Girth & Random d-Regular Expanders
       Verifies Theorem M1.1:
         - Low-diameter / BFS clusters of size B << sqrt(n) are trees or near-trees
           with <= O(d * B^2 / n) non-tree edges.
         - Centroid-cut congestion inside clusters scales as Omega(B), destroying
           contraction-based routing.
         - Even for d = Theta(log n), clusters of size B <= sqrt(n) stay sparse
           with avg internal degree ~ 2 and centroid congestion Omega(B).
  (1B) Loop-Erasure Futility on Lifted Walks (Mechanism 2):
         - Walks of length L << sqrt(n) on d-regular expanders almost never
           self-intersect (Birthday Paradox), so loop-erasure yields ~0% length reduction.
"""

import math
import random
from collections import deque
import numpy as np


def make_random_d_regular(n, d, seed=0):
    """Build a simple random d-regular graph via configuration model (with retry)."""
    rng = random.Random(seed)
    assert (n * d) % 2 == 0
    for attempt in range(50):
        stubs = []
        for v in range(n):
            stubs.extend([v] * d)
        rng.shuffle(stubs)
        adj = [set() for _ in range(n)]
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or v in adj[u]:
                ok = False
                break
            adj[u].add(v)
            adj[v].add(u)
        if ok:
            return [list(s) for s in adj]
    # Fallback: allow discarding rare parallel/self edges and rewire
    adj = [set() for _ in range(n)]
    stubs = [v for v in range(n) for _ in range(d)]
    rng.shuffle(stubs)
    for i in range(0, len(stubs), 2):
        u, v = stubs[i], stubs[i + 1]
        if u != v and v not in adj[u]:
            adj[u].add(v)
            adj[v].add(u)
    return [list(s) for s in adj]


def estimate_spectral_gap(adj, iters=60, seed=0):
    """Power-iteration estimate of second largest eigenvalue magnitude of lazy walk P."""
    n = len(adj)
    deg = np.array([len(adj[u]) for u in range(n)], dtype=float)
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    # Orthogonalize against sqrt(deg)
    phi0 = np.sqrt(deg)
    phi0 /= np.linalg.norm(phi0)
    x -= np.dot(x, phi0) * phi0
    x /= np.linalg.norm(x)
    lam = 0.0
    for _ in range(iters):
        # Normalized lazy operator S = 0.5 I + 0.5 D^{-1/2} A D^{-1/2}
        y = 0.5 * x.copy()
        scaled = x / np.sqrt(np.maximum(deg, 1.0))
        for u in range(n):
            s = 0.0
            for v in adj[u]:
                s += scaled[v]
            y[u] += 0.5 * s / math.sqrt(max(deg[u], 1.0))
        y -= np.dot(y, phi0) * phi0
        lam = np.linalg.norm(y)
        if lam < 1e-12:
            break
        x = y / lam
    return lam


def bfs_clusters(adj, B, seed=0):
    """
    Greedy BFS clustering partitioning V into connected clusters of target size B.
    Returns list of (cluster_vertices_set, bfs_tree_edges_list, diameter_upper_bound).
    """
    n = len(adj)
    rng = random.Random(seed)
    order = list(range(n))
    rng.shuffle(order)
    assigned = [False] * n
    clusters = []

    for root in order:
        if assigned[root]:
            continue
        cluster = [root]
        assigned[root] = True
        parent = {root: -1}
        depth = {root: 0}
        tree_edges = []
        q = deque([root])
        while q and len(cluster) < B:
            u = q.popleft()
            nbrs = adj[u][:]
            rng.shuffle(nbrs)
            for v in nbrs:
                if not assigned[v] and len(cluster) < B:
                    assigned[v] = True
                    cluster.append(v)
                    parent[v] = u
                    depth[v] = depth[u] + 1
                    tree_edges.append((u, v))
                    q.append(v)
        if len(cluster) >= B // 2:
            clusters.append((set(cluster), tree_edges, 2 * max(depth.values())))
    return clusters


def analyze_cluster_centroid(adj, cluster_set, tree_edges):
    """
    Given induced cluster H[C] and its BFS spanning tree T, find the centroid edge e*
    of T splitting T into (A, B) with max min(|A|, |B|).
    Compute:
      - num_internal_edges: |E(H[C])|
      - num_nontree_edges: |E(H[C])| - (|C| - 1)
      - cut_internal_edges: |E(H[C]) crossing (A, B)|
      - ext_deg_A, ext_deg_B: external edges of H leaving A and B
      - centroid_cong_lb: min(ext_deg_A, ext_deg_B) / (2 * cut_internal_edges)
        (For balanced random traffic routed through supernode C with congestion 1 in H_1,
         expected fraction >= min(ext_A, ext_B) / (ext_A + ext_B) of pairs cross (A, B).)
    """
    verts = list(cluster_set)
    k = len(verts)
    if k <= 1:
        return None
    # Count internal edges
    int_edges = 0
    for u in verts:
        for v in adj[u]:
            if v in cluster_set:
                int_edges += 1
    int_edges //= 2
    nontree = int_edges - (k - 1)

    # Build tree adjacency
    tadj = {u: [] for u in verts}
    for u, v in tree_edges:
        tadj[u].append(v)
        tadj[v].append(u)

    # Compute subtree sizes via iterative DFS from root = verts[0]
    root = verts[0]
    parent = {root: -1}
    order = []
    stack = [root]
    while stack:
        u = stack.pop()
        order.append(u)
        for v in tadj[u]:
            if v != parent[u]:
                parent[v] = u
                stack.append(v)
    sub_size = {u: 1 for u in verts}
    for u in reversed(order):
        p = parent[u]
        if p != -1:
            sub_size[p] += sub_size[u]

    # Pick centroid edge maximizing min(sub_size[u], k - sub_size[u])
    best_u = None
    best_min = -1
    for u in verts:
        if parent[u] != -1:
            m = min(sub_size[u], k - sub_size[u])
            if m > best_min:
                best_min = m
                best_u = u

    # Collect side A = subtree of best_u
    A = set()
    st = [best_u]
    while st:
        x = st.pop()
        A.add(x)
        for y in tadj[x]:
            if y != parent[x]:
                st.append(y)
    Bset = cluster_set - A

    cut_int = 0
    ext_A = 0
    ext_B = 0
    for u in A:
        for v in adj[u]:
            if v in Bset:
                cut_int += 1
            elif v not in cluster_set:
                ext_A += 1
    for u in Bset:
        for v in adj[u]:
            if v not in cluster_set:
                ext_B += 1

    # Under uniform random pairing of the (ext_A + ext_B) external boundary darts of C:
    # Expected number of demands crossing cut (A, B) is ext_A * ext_B / (ext_A + ext_B).
    # (Each crossing demand contributes 1 to cut congestion; undirected edges divide by cut_int.)
    cross_demands = (ext_A * ext_B) / max(ext_A + ext_B, 1)
    cong_lb = cross_demands / max(cut_int, 1)
    return {
        "size": k,
        "int_edges": int_edges,
        "nontree": nontree,
        "avg_int_deg": 2.0 * int_edges / k,
        "cut_int": cut_int,
        "ext_A": ext_A,
        "ext_B": ext_B,
        "cong_lb": cong_lb,
    }


def run_contraction_experiment():
    print("=" * 96)
    print("EXPERIMENT 1A: High-Girth / Random d-Regular Expander Contraction Barrier (Theorem M1.1)")
    print("=" * 96)

    for label, n, d in [
        ("Constant-deg Expander (n=1024, d=4)", 1024, 4),
        ("Constant-deg Expander (n=2048, d=4)", 2048, 4),
        ("Log-deg Expander (n=1024, d=12 ~ log2 n)", 1024, 12),
        ("Log-deg Expander (n=2048, d=14 ~ log2 n)", 2048, 14),
    ]:
        adj = make_random_d_regular(n, d, seed=42 + n + d)
        lam2 = estimate_spectral_gap(adj, iters=50, seed=7)
        print(f"\n--- {label} | lazy lambda_2 = {lam2:.4f} ---")
        print(
            f"{'B':>5} | {'#Clust':>6} | {'TreeFrac':>8} | {'AvgNonTr':>8} | {'Theory dB^2/2n':>14} | "
            f"{'AvgIntDeg':>9} | {'AvgCutInt':>9} | {'CentroidCong':>12} | {'Cong/B':>7}"
        )
        print("-" * 96)
        congs = []
        Bs = []
        for B in [4, 8, 16, 32, 64, 128]:
            if B > n // 4:
                continue
            clusters = bfs_clusters(adj, B, seed=100 + B)
            stats = [analyze_cluster_centroid(adj, c, te) for c, te, _ in clusters]
            stats = [s for s in stats if s is not None and s["size"] == B]
            if not stats:
                continue
            tree_frac = sum(1 for s in stats if s["nontree"] == 0) / len(stats)
            avg_nt = np.mean([s["nontree"] for s in stats])
            avg_id = np.mean([s["avg_int_deg"] for s in stats])
            avg_ci = np.mean([s["cut_int"] for s in stats])
            avg_cg = np.mean([s["cong_lb"] for s in stats])
            theory_nt = d * B * B / (2.0 * n)
            print(
                f"{B:5d} | {len(stats):6d} | {tree_frac:8.3f} | {avg_nt:8.2f} | {theory_nt:14.2f} | "
                f"{avg_id:9.3f} | {avg_ci:9.2f} | {avg_cg:12.2f} | {avg_cg / B:7.3f}"
            )
            if B <= int(math.sqrt(n)):
                Bs.append(B)
                congs.append(avg_cg)
        # Fit power-law scaling of centroid congestion vs B for B <= sqrt(n)
        if len(Bs) >= 3:
            slope = np.polyfit(np.log(Bs), np.log(congs), 1)[0]
            print(f"  => Empirical scaling for B <= sqrt(n): CentroidCong ~ B^{slope:.3f} (Theory: Omega(B^1.00))")
            assert slope > 0.70, f"Expected near-linear congestion growth in B, got {slope}"


def loop_erase(walk):
    """Exact linear-time loop erasure of a vertex walk."""
    stack = []
    pos = {}
    for v in walk:
        if v in pos:
            idx = pos[v]
            while len(stack) > idx + 1:
                removed = stack.pop()
                del pos[removed]
        else:
            pos[v] = len(stack)
            stack.append(v)
    return stack


def run_loop_erasure_experiment():
    print("\n" + "=" * 96)
    print("EXPERIMENT 1B: Loop-Erasure Futility on Lifted Walks (Mechanism 2 Birthday Barrier)")
    print("=" * 96)
    n, d = 2048, 8
    adj = make_random_d_regular(n, d, seed=999)
    rng = random.Random(1234)
    print(f"Graph: Random {d}-regular expander, n = {n} (sqrt(n) = {math.sqrt(n):.1f})")
    print(f"{'WalkLen L':>10} | {'NonBacktrack':>12} | {'LoopErasedLen':>14} | {'RetainedFrac':>12} | {'Theory (L<<sqrt n)':>18}")
    print("-" * 80)
    for L in [10, 20, 40, 80, 160, 320]:
        erased_lens = []
        nb_lens = []
        for _ in range(300):
            # Non-backtracking walk of length L (simulates lifted walk between virtual edges)
            u = rng.randrange(n)
            walk = [u]
            prev = -1
            for _ in range(L):
                nbrs = [w for w in adj[u] if w != prev]
                nxt = rng.choice(nbrs)
                prev = u
                u = nxt
                walk.append(u)
            erased = loop_erase(walk)
            nb_lens.append(len(walk) - 1)
            erased_lens.append(len(erased) - 1)
        avg_e = np.mean(erased_lens)
        ret = avg_e / L
        note = "O(1) loops" if L < math.sqrt(n) else "L >= sqrt(n)"
        print(f"{L:10d} | {L:12d} | {avg_e:14.2f} | {ret:12.3f} | {note:>18}")
        if L <= 20:
            assert ret > 0.85, f"Expected >85% length retained for L={L} << sqrt(n), got {ret}"


if __name__ == "__main__":
    run_contraction_experiment()
    run_loop_erasure_experiment()
    print("\n[ALL ASSERTIONS PASSED - EXPERIMENT 1 COMPLETE]")
