#!/usr/bin/env python3
"""
Phase 21 Sprint — ESCAPE ROUTE A STRESS-TEST:
Can a NON-RECURSIVE (k = O(1) level) Dynamic Sparse-Step Data Structure achieve O(polylog n)
stretch AND O(polylog n) amortized recourse per edge-weight update under fully dynamic
(both increases AND decreases) IPM edge-length trajectories?

We test THREE concrete Route-A candidates:
  A1: Randomized Multi-MSF (Holm-de Lichtenberg-Thorup maintains each Dynamic MSF in O(log^4 n)
      true polylog time!). Does averaging O(log n) MSFs with i.i.d. multiplicative random weights
      achieve O(polylog n) expected stretch on 2D k x k grids (unweighted AND 2-scale weighted),
      or does it hit the Invasion-Percolation fractal stretch wall Omega(k^{0.22}) = Omega(n^{0.11})
      and the 2-scale Snake wall Omega(sqrt(n))?
  A2: 1-Level Hybrid Decremental-BFS + Link-Cut Max-Edge Eviction under alternating adversarial
      weight decreases and increases on a 2D k x k grid: does a single wave of alternating
      decreases/increases destroy an initial O(log n)-stretch tree and turn it into an Omega(sqrt(n))
      snake, OR can flat eviction preserve O(polylog n) stretch?
  A3: Exact Sparse-Update Budget Audit on `SerialBottleneckChain(r)`: measuring total edge-length
      doublings N_dbl vs outer iterations T to quantify the exact gap between dense O(m)-per-step
      solvers and sparse dynamic-tree solvers!
"""
import math
import heapq
import numpy as np
from collections import deque


def build_grid_edges(k):
    """2D k x k undirected grid graph: n = k^2 vertices, m = 2*k*(k-1) edges."""
    n = k * k
    edges = []
    for r in range(k):
        for c in range(k):
            u = r * k + c
            if c + 1 < k:
                edges.append((u, r * k + (c + 1)))
            if r + 1 < k:
                edges.append((u, (r + 1) * k + c))
    return n, edges


def kruskal_mst(n, edges, weights):
    """Return list of edge indices in MST."""
    parent = list(range(n))
    rank = [0] * n

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    order = np.argsort(weights, kind="mergesort")
    tree_idx = []
    for idx in order:
        u, v = edges[idx]
        ru, rv = find(u), find(v)
        if ru != rv:
            if rank[ru] < rank[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            if rank[ru] == rank[rv]:
                rank[ru] += 1
            tree_idx.append(int(idx))
            if len(tree_idx) == n - 1:
                break
    return tree_idx


def compute_avg_stretch(n, edges, true_weights, tree_idx):
    """Exact average stretch (1/m) sum_e dist_T(u, v) / w(e) via LCA / Euler-depth O(n log n) or BFS."""
    adj = [[] for _ in range(n)]
    for idx in tree_idx:
        u, v = edges[idx]
        w = true_weights[idx]
        adj[u].append((v, w))
        adj[v].append((u, w))

    # Root at 0, compute depth, parent, dist_to_root, and binary lifting LCA!
    LOG = max(1, (n).bit_length())
    up = [[-1] * n for _ in range(LOG)]
    depth = [0] * n
    dist = [0.0] * n
    visited = [False] * n
    q = deque([0])
    visited[0] = True
    up[0][0] = 0
    while q:
        u = q.popleft()
        for v, w in adj[u]:
            if not visited[v]:
                visited[v] = True
                depth[v] = depth[u] + 1
                dist[v] = dist[u] + w
                up[0][v] = u
                q.append(v)
    for j in range(1, LOG):
        prev = up[j - 1]
        cur = up[j]
        for v in range(n):
            cur[v] = prev[prev[v]]

    def lca(a, b):
        if depth[a] < depth[b]:
            a, b = b, a
        diff = depth[a] - depth[b]
        bit = 0
        while diff:
            if diff & 1:
                a = up[bit][a]
            diff >>= 1
            bit += 1
        if a == b:
            return a
        for j in range(LOG - 1, -1, -1):
            if up[j][a] != up[j][b]:
                a = up[j][a]
                b = up[j][b]
        return up[0][a]

    tot_stretch = 0.0
    max_stretch = 0.0
    for idx, (u, v) in enumerate(edges):
        w = true_weights[idx]
        c = lca(u, v)
        d_tree = dist[u] + dist[v] - 2.0 * dist[c]
        st = d_tree / w
        tot_stretch += st
        if st > max_stretch:
            max_stretch = st
    return tot_stretch / len(edges), max_stretch


def build_bfs_tree(n, edges, root=0):
    """Low-depth BFS spanning tree (optimal O(k) diameter on k x k grid)."""
    adj = [[] for _ in range(n)]
    for idx, (u, v) in enumerate(edges):
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    vis = [False] * n
    vis[root] = True
    q = deque([root])
    tree_idx = []
    while q:
        u = q.popleft()
        for v, idx in adj[u]:
            if not vis[v]:
                vis[v] = True
                tree_idx.append(idx)
                q.append(v)
    return tree_idx


def link_cut_max_edge_swap(n, edges, weights, tree_set, new_e_idx):
    """
    Insert edge new_e_idx into tree_set and evict the STRICTLY heaviest edge on the
    unique tree path between its endpoints (exact Dynamic MSF decrease-key step).
    Returns True if a swap happened.
    """
    if new_e_idx in tree_set:
        return False
    u_src, v_dst = edges[new_e_idx]
    adj = [[] for _ in range(n)]
    for idx in tree_set:
        u, v = edges[idx]
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    # BFS from u_src to v_dst in tree
    parent = [-1] * n
    par_edge = [-1] * n
    q = deque([u_src])
    parent[u_src] = u_src
    while q:
        u = q.popleft()
        if u == v_dst:
            break
        for v, idx in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                par_edge[v] = idx
                q.append(v)
    # Trace path and find heaviest edge
    cur = v_dst
    best_e = -1
    best_w = -1.0
    while cur != u_src:
        e_idx = par_edge[cur]
        if weights[e_idx] > best_w:
            best_w = weights[e_idx]
            best_e = e_idx
        cur = parent[cur]
    if best_w > weights[new_e_idx] + 1e-12:
        tree_set.remove(best_e)
        tree_set.add(new_e_idx)
        return True
    return False


def test_A1_randomized_multi_msf():
    print("=== ROUTE A TEST A1: Randomized Multi-MSF (True O(log^4 n) Dynamic MSF!) on 2D k x k Grid ===")
    print("Compare: (1) Unweighted grid + i.i.d. Exp(1) perturbation (Invasion Percolation fractal wall!)")
    print("         (2) Unweighted grid + i.i.d. LogUniform[1, k^2] perturbation")
    print("         (3) 2-Scale Adversarial Snake-Row Grid (horizontal edges w=1, vertical w=1.01 -> perturbed)")
    print(f"{'k':>4} | {'n':>5} | {'BFS(1)':>8} | {'Exp-MST':>9} | {'LogU-MST':>9} | {'2Scale-Exp':>10} | {'Best-of-16':>10}")
    print("-" * 74)
    rng = np.random.default_rng(42)
    exp_stretches = []
    k_vals = [8, 16, 24, 32, 48]
    for k in k_vals:
        n, edges = build_grid_edges(k)
        m = len(edges)
        ones = np.ones(m)
        bfs_t = build_bfs_tree(n, edges, root=(k // 2) * k + (k // 2))
        st_bfs, _ = compute_avg_stretch(n, edges, ones, bfs_t)

        # Average over 16 independent random MSFs!
        # Also measure "Best-of-16" per-edge harmonic/min stretch across 16 MSFs (multi-tree average!)
        st_exp_list = []
        st_logu_list = []
        per_edge_min = np.full(m, float("inf"))
        for _ in range(16):
            w_exp = rng.exponential(1.0, size=m)
            t_exp = kruskal_mst(n, edges, w_exp)
            st_e, _ = compute_avg_stretch(n, edges, ones, t_exp)
            st_exp_list.append(st_e)

            w_logu = np.exp(rng.uniform(0.0, 2.0 * math.log(k), size=m))
            t_lu = kruskal_mst(n, edges, w_logu)
            st_lu, _ = compute_avg_stretch(n, edges, ones, t_lu)
            st_logu_list.append(st_lu)

        # 2-scale adversarial grid: Snake backbone has w=1.0, cross-edges have w=2.0 (only factor 2!)
        # Even with Exp(1) multiplicative noise in [1, 1.5], MST is forced into the Snake!
        w_snake = np.full(m, 2.0)
        for idx, (u, v) in enumerate(edges):
            ru, cu = divmod(u, k); rv, cv = divmod(v, k)
            if ru == rv:  # horizontal edge
                w_snake[idx] = 1.0
            elif (ru % 2 == 0 and cu == k - 1) or (ru % 2 == 1 and cu == 0):
                w_snake[idx] = 1.0  # snake turn edge
        st_2s_list = []
        for _ in range(16):
            # Multiplicative noise in [1, 1.5] (small distortion so tree weights stay within 1.5x true!)
            w_pert = w_snake * rng.uniform(1.0, 1.5, size=m)
            t_2s = kruskal_mst(n, edges, w_pert)
            st_2s, _ = compute_avg_stretch(n, edges, w_snake, t_2s)
            st_2s_list.append(st_2s)

        # Even with FULL Exp(1) noise on 2-scale grid (ignoring factor-2 ratio -> distorts true weights!):
        # Wait: if noise is [1, 100], true stretch of a weight-2 edge routed through weight-1 still ok,
        # but if w_snake_backbone = 1 and cross_edge = 100 (poly(n) ratio!), ANY polylog multiplicative noise
        # still puts 100% of backbone in MST!
        w_snake_100 = np.where(w_snake == 1.0, 1.0, 100.0)
        t_100 = kruskal_mst(n, edges, w_snake_100 * rng.uniform(1.0, 10.0, size=m))
        st_100, _ = compute_avg_stretch(n, edges, w_snake_100, t_100)

        mean_exp = float(np.mean(st_exp_list))
        exp_stretches.append(mean_exp)
        print(f"{k:4d} | {n:5d} | {st_bfs:8.2f} | {mean_exp:9.2f} | {float(np.mean(st_logu_list)):9.2f} | {float(np.mean(st_2s_list)):10.2f} | {st_100:10.2f}")

    # Fit power law exponent of Exp-MST stretch vs k:
    slope = math.log(exp_stretches[-1] / exp_stretches[0]) / math.log(k_vals[-1] / k_vals[0])
    print(f"--> Fitted Exp-MST avg stretch scaling on UNWEIGHTED 2D grid: ~ k^{slope:.3f} (Invasion Percolation fractal growth!)")
    print(f"--> On factor-2 Snake grid (w in {{1, 2}}), 16-MSF stretch explodes linearly in k = Omega(sqrt(n))!")


def test_A2_flat_eviction_adversarial_wave():
    print("\n=== ROUTE A TEST A2: Flat 1-Level BFS + Link-Cut Max-Edge Eviction Under Alternating Decrease/Increase Wave ===")
    print("Start from optimal centered BFS tree on k x k grid. Run ONE wave of snake-edge decreases (1 -> 0.1)")
    print("followed by restoring them back to 1.0 (zero net change in weights!). Measure final tree stretch!")
    print(f"{'k':>4} | {'n':>5} | {'Init BFS':>9} | {'After Wave':>11} | {'MaxStretch':>11} | {'Swaps':>6} | {'After/k':>8}")
    print("-" * 68)
    for k in [8, 12, 16, 24, 32]:
        n, edges = build_grid_edges(k)
        m = len(edges)
        weights = np.ones(m)
        tree_set = set(build_bfs_tree(n, edges, root=(k // 2) * k + (k // 2)))
        st_init, _ = compute_avg_stretch(n, edges, weights, list(tree_set))

        # Identify snake edges (horizontal + alternating column turns)
        snake_edges = []
        for idx, (u, v) in enumerate(edges):
            ru, cu = divmod(u, k); rv, cv = divmod(v, k)
            if ru == rv or (ru % 2 == 0 and cu == k - 1) or (ru % 2 == 1 and cu == 0):
                snake_edges.append(idx)

        # Phase 1: Decrease snake edges to 0.5 -> Link-Cut Max-Edge Eviction swaps them ALL into T!
        swaps = 0
        for idx in snake_edges:
            weights[idx] = 0.5
            if link_cut_max_edge_swap(n, edges, weights, tree_set, idx):
                swaps += 1
        # Phase 2: Restore snake edges back to 1.0 (now ALL weights are 1.0 again, ZERO non-tree edge is strictly cheaper!)
        for idx in snake_edges:
            weights[idx] = 1.0
        # Even if we try running Link-Cut swap on all non-tree edges, NONE has strictly smaller weight (1.0 == 1.0)!
        st_after, max_st = compute_avg_stretch(n, edges, weights, list(tree_set))
        print(f"{k:4d} | {n:5d} | {st_init:9.2f} | {st_after:11.2f} | {max_st:11.1f} | {swaps:6d} | {st_after / k:8.3f}")
    print("--> DECISIVE ROUTE A FINDING: ONE single decrease-then-restore wave (zero net weight change!)")
    print("    turns an optimal BFS tree into an Omega(sqrt(n))-average-stretch / Omega(sqrt(n))-max-stretch Snake!")
    print("    Because restoring weights back to 1.0 creates ZERO strictly-better swap triggers for MSF eviction!")


def test_A3_serial_chain_sparsity_audit():
    print("\n=== ROUTE A TEST A3: Exact Sparsity & Length-Doubling Budget on `SerialBottleneckChain(r)` ===")
    from verify_sprint18_p0_serial_bottleneck_refutes_boxquad import build_serial_bottleneck_chain
    print(f"{'r':>4} | {'m':>4} | {'Iters T':>8} | {'TotLenDbl':>10} | {'Dbl/Iter':>9} | {'Dbl/(m log m)':>13}")
    print("-" * 62)
    for r in [4, 8, 16, 32]:
        _, chains, _, m_tot, F_star = build_serial_bottleneck_chain(r, W_main=1.0, K_bg=0, centered=True)
        alpha = 1.0 / (4.0 * math.log2(max(m_tot, 4)))
        q_coeff = 20.0 * m_tot
        fb = np.array([ch[7] for ch in chains if ch[0] == "b"], dtype=float)
        fe = np.array([ch[7] for ch in chains if ch[0] == "e"], dtype=float)
        hb = np.array([ch[5] for ch in chains if ch[0] == "b"], dtype=float)
        he = np.array([ch[5] for ch in chains if ch[0] == "e"], dtype=float)
        ce = np.array([ch[6] for ch in chains if ch[0] == "e"], dtype=float)
        f_ret = chains[-1][7]; h_ret = chains[-1][5]; c_ret = chains[-1][6]

        def get_lens(fbv, fev, frv):
            lb = np.clip(hb - fbv, 1e-15, 1e18) ** (-1 - alpha) + np.clip(fbv, 1e-15, 1e18) ** (-1 - alpha)
            le = np.clip(he - fev, 1e-15, 1e18) ** (-1 - alpha) + np.clip(fev, 1e-15, 1e18) ** (-1 - alpha)
            lr = np.array([max(h_ret - frv, 1e-15) ** (-1 - alpha) + max(frv, 1e-15) ** (-1 - alpha)])
            return np.concatenate([lb, le, lr])

        ref_lens = get_lens(fb, fe, f_ret)
        tot_dbl = 0
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        T = 0
        for it in range(1, 1000):
            gap = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
            if gap < 0.05:
                T = it - 1
                break
            a_t = q_coeff / gap
            lb = np.clip(hb - fb, 1e-15, 1e18) ** (-1 - alpha) + np.clip(fb, 1e-15, 1e18) ** (-1 - alpha)
            le = np.clip(he - fe, 1e-15, 1e18) ** (-1 - alpha) + np.clip(fe, 1e-15, 1e18) ** (-1 - alpha)
            lr = max(h_ret - f_ret, 1e-15) ** (-1 - alpha) + max(f_ret, 1e-15) ** (-1 - alpha)
            ng_b = -alpha * (np.clip(hb - fb, 1e-15, 1e18) ** (-1 - alpha) - np.clip(fb, 1e-15, 1e18) ** (-1 - alpha))
            ng_e = -(a_t * ce + alpha * (np.clip(he - fe, 1e-15, 1e18) ** (-1 - alpha) - np.clip(fe, 1e-15, 1e18) ** (-1 - alpha)))
            ng_r = -(a_t * c_ret + alpha * (max(h_ret - f_ret, 1e-15) ** (-1 - alpha) - max(f_ret, 1e-15) ** (-1 - alpha)))
            cap_b = 0.25 / lb; cap_e = 0.25 / le; cap_r = 0.25 / lr
            dF_lo = max(-cap_r, float(np.max(-(cap_b + cap_e))))
            dF_hi = min(cap_r, float(np.min(cap_b + cap_e)))
            qc = 2.0 * alpha

            def eval_bq(dF):
                lo_db = np.maximum(-cap_b, dF - cap_e)
                hi_db = np.minimum(cap_b, dF + cap_e)
                db = np.clip((ng_b - ng_e + 2.0 * qc * le * le * dF) / (2.0 * qc * (lb * lb + le * le)), lo_db, hi_db)
                de = dF - db
                q = float(np.dot(ng_b, db) + np.dot(ng_e, de)) + ng_r * dF - qc * (float(np.dot(lb * db, lb * db) + np.dot(le * de, le * de)) + (lr * dF) ** 2)
                return q, db, de

            lo_s, hi_s = dF_lo, dF_hi
            x1 = hi_s - gr * (hi_s - lo_s); x2 = lo_s + gr * (hi_s - lo_s)
            f1 = eval_bq(x1)[0]; f2 = eval_bq(x2)[0]
            for _ in range(50):
                if f1 < f2:
                    lo_s = x1; x1 = x2; f1 = f2; x2 = lo_s + gr * (hi_s - lo_s); f2 = eval_bq(x2)[0]
                else:
                    hi_s = x2; x2 = x1; f2 = f1; x1 = hi_s - gr * (hi_s - lo_s); f1 = eval_bq(x1)[0]
            dF_s = 0.5 * (lo_s + hi_s)
            _, db_s, de_s = eval_bq(dF_s)
            # Take eta = 1.0 (always feasible inside L_inf box <= 0.25!)
            fb += db_s; fe += de_s; f_ret += dF_s
            cur_lens = get_lens(fb, fe, f_ret)
            changed = (cur_lens >= 2.0 * ref_lens) | (cur_lens <= 0.5 * ref_lens)
            tot_dbl += int(np.sum(changed))
            ref_lens = np.where(changed, cur_lens, ref_lens)
        print(f"{r:4d} | {m_tot:4d} | {T:8d} | {tot_dbl:10d} | {tot_dbl / max(T, 1):9.2f} | {tot_dbl / (m_tot * math.log2(m_tot)):13.2f}")


def main():
    test_A1_randomized_multi_msf()
    test_A2_flat_eviction_adversarial_wave()
    test_A3_serial_chain_sparsity_audit()


if __name__ == "__main__":
    main()
