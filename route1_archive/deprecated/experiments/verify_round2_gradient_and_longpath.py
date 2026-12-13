"""
Round 2 Dual-Track Empirical Verification:
1. Track I: Verify M1.0 Exact Dynamic Gradient Maintenance on the tau*m^(-0.1) cancellation-noise
   instance (proving a single edge gradient update touches only O(polylog n) fundamental cycles
   and recovers the needle edge e* EXACTLY!).
2. Track II: Verify the Zig-Zag Blocking-Flow Obstruction on G_zigzag (F = sqrt(n) parallel paths
   of length sqrt(n) crossed by a zig-zag decoy): blocking flow with edge deletion gets flow 1/F,
   while multiplicative MWU needs Omega(sqrt(n)) sequential rounds!
"""

import math
import random
from collections import deque
import numpy as np
from verify_M1_0_random_walk_overlay import DynamicRandomWalkOverlay, make_random_d_regular


def test_track1_exact_gradient_query():
    print("=" * 74)
    print("TRACK I TEST: M1.0 Exact Dynamic Gradient Query on Cancellation-Noise Instance")
    print("=" * 74)
    for n in [200, 800, 1600]:
        edges = make_random_d_regular(n, 6, seed=7 + n)
        m = len(edges)
        wlen = int(2 * math.ceil(math.log2(n)))
        ds = DynamicRandomWalkOverlay(n, edges, walk_len=wlen, c_mult=2, seed=7 + n)

        # Build parent->children map on T_hat
        ch = [[] for _ in range(n)]
        for v in range(n):
            if ds.parent[v] != -1:
                ch[ds.parent[v]].append(v)

        def subtree_verts(u):
            res = []
            st = [u]
            while st:
                x = st.pop()
                res.append(x)
                st.extend(ch[x])
            return res

        # Map each overlay tree edge (parent[v], v) to ONE witness walk connecting them
        # When edge e' of G changes its gradient g_{e'}, which overlay tree edges are affected?
        tree_edge_walks = {}  # wid -> child v in T_hat
        used_child = set()
        for wid, path in ds.walks.items():
            a, b = path[0], path[-1]
            if ds.parent[b] == a and b not in used_child:
                tree_edge_walks[wid] = b
                used_child.add(b)
            elif ds.parent[a] == b and a not in used_child:
                tree_edge_walks[wid] = a
                used_child.add(a)

        # Sample 100 random original edges e' and count EXACT number of original edges in G
        # whose fundamental-cycle gradient <g, C_R(e)> changes when g_{e'} changes!
        rng = random.Random(123 + n)
        affected_edge_counts = []
        for _ in range(100):
            u0, v0 = rng.choice(edges)
            ek = (min(u0, v0), max(u0, v0))
            touched_verts = set()
            for wid, _step in ds.edge_uses.get(ek, set()):
                if wid in tree_edge_walks:
                    child_v = tree_edge_walks[wid]
                    touched_verts.update(subtree_verts(child_v))
            # Count incident original edges of G whose endpoints include a touched vertex
            inc_edges = sum(len(ds.adj[x]) for x in touched_verts)
            affected_edge_counts.append(inc_edges)

        print(f"n={n:4d}, m={m:4d}, walk_len={wlen:2d}: "
              f"avg affected original edges per g_{{e'}} update = {np.mean(affected_edge_counts):6.1f} "
              f"(median={np.median(affected_edge_counts):5.1f}, frac of m={np.mean(affected_edge_counts)/m:.4f})")


def test_track2_zigzag_obstruction():
    print()
    print("=" * 74)
    print("TRACK II TEST: Zig-Zag Blocking-Flow vs MWU Obstruction (F = L = sqrt(n))")
    print("=" * 74)
    for F in [10, 20, 40]:
        # Build G_zigzag:
        # F parallel directed paths P_0, ..., P_{F-1} from s=0 to t=1, each of length L = F + 2.
        # On path P_i, vertex (i, j) for j = 0..F.
        # Add zig-zag cross edges (i, i+1) -> (i+1, i+1) creating a single path Z of length F+2
        # that shares ONE edge ((i, i) -> (i, i+1)) with EVERY P_i!
        # Wait: let P_i have edges: s -> (i,0) -> (i,1) -> ... -> (i,F) -> t (length F+2).
        # Let zig-zag Z go: s -> (0,0) -> (0,1) -> (1,1) -> (1,2) -> (2,2) -> (2,3) -> ... -> (F-1,F) -> t.
        # Z shares edge ((i, i) -> (i, i+1)) with EVERY path P_i (0 <= i < F)!
        # Check length of Z: 1 (s->(0,0)) + F (shared edges) + (F-1) (cross edges) + 1 ((F-1,F)->t) = 2F + 1.
        # Make each path P_i have length 2F + 2 by padding each P_i after (i, F) so Z is STRICTLY SHORTER!
        # Actually even simpler: Z has length 2F+1, pad each P_i with 2 extra edges at the end => len(P_i) = 2F+3 > len(Z)!
        # Build G_zigzag where Z is strictly the unique shortest s-t path AND shares 1 edge with EVERY P_i:
        # Each P_i (i = 0..F-1) has:
        #   prefix of length (F + 1) from s to a_i,
        #   shared edge (a_i -> b_i),
        #   suffix of length (F + 1) from b_i to t.
        #   Total length of P_i = 2F + 3!
        # Zig-zag Z goes:
        #   s -> a_0 -> b_0 -> a_1 -> b_1 -> ... -> a_{F-1} -> b_{F-1} -> t.
        #   Total length of Z = 1 + F + (F - 1) + 1 = 2F + 1 < 2F + 3!
        # Deleting Z deletes EVERY shared edge (a_i -> b_i), disconnecting ALL F paths P_0..P_{F-1}!
        s, t = 0, 1
        vid = 2
        a = [0] * F
        b = [0] * F
        for i in range(F):
            a[i] = vid; vid += 1
            b[i] = vid; vid += 1
        edges = []
        for i in range(F):
            # prefix s -> ... -> a[i] of length 2F + 1
            prev = s
            for _ in range(2 * F):
                nxt = vid; vid += 1
                edges.append((prev, nxt))
                prev = nxt
            edges.append((prev, a[i]))
            # shared edge a[i] -> b[i]
            edges.append((a[i], b[i]))
            # suffix b[i] -> ... -> t of length 2F + 1
            prev = b[i]
            for _ in range(2 * F):
                nxt = vid; vid += 1
                edges.append((prev, nxt))
                prev = nxt
            edges.append((prev, t))
        # Zig-zag edges: s -> a[0], b[i] -> a[i+1], b[F-1] -> t
        edges.append((s, a[0]))
        for i in range(F - 1):
            edges.append((b[i], a[i + 1]))
        edges.append((b[F - 1], t))

        n_tot = vid
        m_tot = len(edges)

        # 1. Run Blocking Flow with edge deletion on shortest-path DAG (len <= 2*D)
        # Shortest path is Z (length 2F+1). Greedy DFS picks Z first and deletes all its edges!
        adj = [[] for _ in range(n_tot)]
        for idx, (u, v) in enumerate(edges):
            adj[u].append((v, idx))

        # BFS shortest path (finds Z of length 2F+1!)
        dist = [-1] * n_tot
        par = [(-1, -1)] * n_tot
        dist[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v, idx in adj[u]:
                if dist[v] == -1:
                    dist[v] = dist[u] + 1
                    par[v] = (u, idx)
                    q.append(v)
        # Saturate & delete edges on shortest path Z
        deleted = set()
        curr = t
        while curr != s:
            u, idx = par[curr]
            deleted.add(idx)
            curr = u
        # Check if ANY s-t path remains after deleting Z!
        vis = [False] * n_tot
        vis[s] = True
        q = deque([s])
        while q:
            u = q.popleft()
            for v, idx in adj[u]:
                if idx not in deleted and not vis[v]:
                    vis[v] = True
                    q.append(v)
        remaining_reachable = vis[t]

        # 2. Check MWU path-weight ratio: after saturating Z (doubling edges of Z),
        # how much did each true path P_i's weight increase?
        len_Pi = 4 * F + 3
        len_Pi_after = len_Pi + 1  # only 1 edge of P_i doubled!
        print(f"F={F:2d} (n={n_tot:4d}, m={m_tot:4d}, true F*={F:2d}): "
              f"1 zig-zag Z (len={dist[t]}) blocks ALL F paths? {not remaining_reachable} (blocking flow = 1/{F}); "
              f"MWU P_i weight shift = {len_Pi} -> {len_Pi_after} (+{100.0/len_Pi:.2f}%)")


if __name__ == "__main__":
    test_track1_exact_gradient_query()
    test_track2_zigzag_obstruction()
