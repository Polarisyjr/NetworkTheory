"""
Round 3 - Experiment 1: Verification of Exact Cut-Monotonicity, Hole Check 1 (Hot-Potato
Backward Cross-Cluster Flips), and Path-Selection Strategies (Plain BFS vs Max-Bottleneck-Index
vs Greedy-Last-Edge) on Adversarial Non-Expander Directed Graphs.
"""

import heapq
import math
from collections import deque
import numpy as np


def solve_lex_seq_instrumented(n, ordered_edges, cluster_id, strategy="bfs", check_cuts=None):
    """
    Runs exact Lexicographic Unit-Capacity Circulation on arbitrary directed graph.
    ordered_edges: list of (u, v, pref in {0, 1}) in descending |c_k| order.
    cluster_id: list of length n mapping vertex -> cluster index (topological order 0..q-1).
    strategy:
      - 'bfs': plain BFS
      - 'max_min_idx': maximize min index of newly-unsatisfied edges on P_k (lexicographically avoids
                       creating hot potatoes on low-index edges!)
      - 'max_min_cross_idx': maximize min index of newly-unsatisfied CROSS-CLUSTER forward edges on P_k
    check_cuts: optional list of vertex sets A (as frozensets/sets) to verify Exact Cut-Monotonicity
                at EVERY SINGLE STEP!
    """
    m = len(ordered_edges)
    adj = [{} for _ in range(n)]
    cur_f = [0] * m
    prefs = [e[2] for e in ordered_edges]
    orig_uv = [(e[0], e[1]) for e in ordered_edges]
    for eid, (u, v, _) in enumerate(ordered_edges):
        adj[u][eid] = v

    # Track initial cut sizes for monotonicity check
    def cut_counts(A):
        dp = 0
        dm = 0
        for u in range(n):
            u_in = u in A
            for _, v in adj[u].items():
                v_in = v in A
                if u_in and not v_in:
                    dp += 1
                elif (not u_in) and v_in:
                    dm += 1
        return dp, dm

    prev_cuts = None
    init_cuts = None
    if check_cuts is not None:
        prev_cuts = [cut_counts(A) for A in check_cuts]
        init_cuts = list(prev_cuts)

    fixed_bits = [0] * m
    stats = {
        "intra_succ": 0,
        "intra_fail": 0,
        "intra_noop": 0,
        "cross_fwd_succ": 0,   # active arc a_k goes C_i -> C_j with i < j
        "cross_fwd_fail": 0,
        "cross_fwd_noop": 0,
        "cross_bwd_succ": 0,   # active arc a_k goes C_i -> C_j with i > j (includes hot potatoes!)
        "cross_bwd_fail": 0,
        "cross_bwd_noop": 0,
        "hot_potato_succ": 0,  # originally forward (i < j), but reversed to backward at step k, and SUCCEEDS!
        "max_cut_violation": 0,
    }

    INF = 10**9

    for eid, (u, v, pref) in enumerate(ordered_edges):
        # Active arc a_k = (x, y)
        if cur_f[eid] == 0:
            del adj[u][eid]
            x, y = u, v
        else:
            del adj[v][eid]
            x, y = v, u

        cx, cy = cluster_id[x], cluster_id[y]
        orig_fwd = cluster_id[u] < cluster_id[v]
        is_intra = (cx == cy)
        is_act_fwd = (cx < cy)
        is_act_bwd = (cx > cy)

        if cur_f[eid] == pref:
            fixed_bits[eid] = pref
            if is_intra:
                stats["intra_noop"] += 1
            elif is_act_fwd:
                stats["cross_fwd_noop"] += 1
            else:
                stats["cross_bwd_noop"] += 1
        else:
            # Query path from src = y to dst = x
            src, dst = y, x
            found = False
            parent_v = [-1] * n
            parent_e = [-1] * n

            if strategy == "bfs":
                visited = [False] * n
                visited[src] = True
                q = deque([src])
                while q and not found:
                    cur = q.popleft()
                    for neid, nxt in adj[cur].items():
                        if not visited[nxt]:
                            visited[nxt] = True
                            parent_v[nxt] = cur
                            parent_e[nxt] = neid
                            if nxt == dst:
                                found = True
                                break
                            q.append(nxt)
            elif strategy in ("max_min_idx", "max_min_cross_idx"):
                # Maximize bottleneck weight along path src -> dst (tie-break by shorter hop length!)
                # Weight of edge neid = INF if flipping neid makes it SATISFIED (cur_f^1 == pref),
                # else neid (if creating unsatisfied edge; for max_min_cross_idx, INF if not cross-fwd).
                best_bot = [-1] * n
                best_hop = [INF] * n
                best_bot[src] = INF
                best_hop[src] = 0
                # Max-heap on (bot, -hop, node)
                pq = [(-INF, 0, src)]
                while pq:
                    neg_b, hops, cur = heapq.heappop(pq)
                    b = -neg_b
                    if b < best_bot[cur] or (b == best_bot[cur] and hops > best_hop[cur]):
                        continue
                    if cur == dst:
                        found = True
                        break
                    for neid, nxt in adj[cur].items():
                        new_f = cur_f[neid] ^ 1
                        if new_f == prefs[neid]:
                            w = INF  # Free! Makes edge satisfied!
                        else:
                            if strategy == "max_min_cross_idx":
                                ou, ov = orig_uv[neid]
                                if cluster_id[ou] < cluster_id[ov] and cur_f[neid] == 0:
                                    w = neid
                                else:
                                    w = INF
                            else:
                                w = neid
                        nb = b if b < w else w
                        nh = hops + 1
                        if nb > best_bot[nxt] or (nb == best_bot[nxt] and nh < best_hop[nxt]):
                            best_bot[nxt] = nb
                            best_hop[nxt] = nh
                            parent_v[nxt] = cur
                            parent_e[nxt] = neid
                            heapq.heappush(pq, (-nb, nh, nxt))

            if found:
                curr = dst
                while curr != src:
                    px = parent_v[curr]
                    pe = parent_e[curr]
                    del adj[px][pe]
                    adj[curr][pe] = px
                    cur_f[pe] ^= 1
                    curr = px
                cur_f[eid] = pref
                fixed_bits[eid] = pref
                if is_intra:
                    stats["intra_succ"] += 1
                elif is_act_fwd:
                    stats["cross_fwd_succ"] += 1
                else:
                    stats["cross_bwd_succ"] += 1
                    if orig_fwd:
                        stats["hot_potato_succ"] += 1
            else:
                fixed_bits[eid] = cur_f[eid]
                if is_intra:
                    stats["intra_fail"] += 1
                elif is_act_fwd:
                    stats["cross_fwd_fail"] += 1
                else:
                    stats["cross_bwd_fail"] += 1

        # Verify Exact Cut-Monotonicity on ALL monitored cuts!
        if check_cuts is not None:
            for ci, A in enumerate(check_cuts):
                dp, dm = cut_counts(A)
                pdp, pdm = prev_cuts[ci]
                if dp > pdp or dm > pdm:
                    stats["max_cut_violation"] += 1
                    raise AssertionError(
                        f"CUT MONOTONICITY VIOLATED at step {eid}, cut {ci}: ({pdp},{pdm}) -> ({dp},{dm})"
                    )
                prev_cuts[ci] = (dp, dm)

    if init_cuts is not None:
        stats["init_bwd_sum"] = sum(c[1] for c in init_cuts)
    return fixed_bits, stats


def build_hot_potato_bipartite(s):
    """
    Hostile Hot-Potato Adversary on n = 2*s vertices:
      L = 0..s-1 (clique), R = s..2s-1 (clique),
      1 single backward edge (s, 0) with pref=1 FIRST,
      followed by ALL s^2 forward edges L -> R with pref=0,
      followed by internal clique edges in L and R (pref=0).
    """
    n = 2 * s
    edges = []
    # 1 backward edge FIRST!
    edges.append((s, 0, 1))
    # All s^2 forward edges L -> R with pref=0
    for i in range(s):
        for j in range(s, 2 * s):
            edges.append((i, j, 0))
    # Internal cliques on L and R
    for i in range(s):
        for j in range(s):
            if i != j:
                edges.append((i, j, 0))
    for i in range(s, 2 * s):
        for j in range(s, 2 * s):
            if i != j:
                edges.append((i, j, 0))
    cluster_id = [0] * s + [1] * s
    return n, edges, cluster_id


def build_complete_dag_plus_b_back(n, b, seed=0, adv_order=False):
    """
    Complete DAG (i -> j for all i < j) plus b random backward edges (j -> i, j > i).
    Every vertex is its own singleton cluster (0..n-1)!
    If adv_order=True, puts backward edges FIRST with pref=1, and forward edges with pref=0!
    """
    rng = np.random.RandomState(seed)
    fwd = [(i, j) for i in range(n) for j in range(i + 1, n)]
    bwd_all = [(j, i) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(bwd_all)
    bwd = bwd_all[:b]

    if adv_order:
        # Backward edges FIRST with pref=1, then forward edges in random order with pref=0
        rng.shuffle(fwd)
        edges = [(u, v, 1) for (u, v) in bwd] + [(u, v, 0) for (u, v) in fwd]
    else:
        all_e = [(u, v, int(rng.randint(0, 2))) for (u, v) in (fwd + bwd)]
        rng.shuffle(all_e)
        edges = all_e
    cluster_id = list(range(n))
    return n, edges, cluster_id


def build_chain_of_expanders(num_clusters, csize, b_back, seed=0, adv_order=False):
    """
    Chain of num_clusters dense cliques C_0, ..., C_{q-1} of size csize each,
    ALL forward cross-cluster edges C_i -> C_j (i < j), and b_back random backward edges.
    """
    rng = np.random.RandomState(seed)
    n = num_clusters * csize
    cluster_id = [v // csize for v in range(n)]
    intra = []
    fwd = []
    bwd_pool = []
    for u in range(n):
        for v in range(n):
            if u == v:
                continue
            if cluster_id[u] == cluster_id[v]:
                intra.append((u, v))
            elif cluster_id[u] < cluster_id[v]:
                fwd.append((u, v))
            else:
                bwd_pool.append((u, v))
    rng.shuffle(bwd_pool)
    bwd = bwd_pool[:b_back]

    if adv_order:
        rng.shuffle(fwd)
        rng.shuffle(intra)
        edges = [(u, v, 1) for (u, v) in bwd] + [(u, v, 0) for (u, v) in fwd] + [(u, v, 0) for (u, v) in intra]
    else:
        all_e = [(u, v, int(rng.randint(0, 2))) for (u, v) in (intra + fwd + bwd)]
        rng.shuffle(all_e)
        edges = all_e
    return n, edges, cluster_id


def binary_tree_cuts(cluster_id):
    """Build balanced binary tree prefix cuts over clusters 0..q-1."""
    q = max(cluster_id) + 1
    cuts = []

    def rec(lo, hi):
        if lo >= hi:
            return
        mid = (lo + hi) // 2
        A = {v for v, c in enumerate(cluster_id) if lo <= c <= mid}
        # Actually use global prefix cut {v : c <= mid}!
        # Wait: global prefix cut has EVERY crossing (lo..mid) -> (mid+1..hi) as a forward crossing!
        # Let's check BOTH global prefix cuts {c <= mid} and subtree cuts!
        A_prefix = {v for v, c in enumerate(cluster_id) if c <= mid}
        cuts.append(A_prefix)
        rec(lo, mid)
        rec(mid + 1, hi)

    rec(0, q - 1)
    return cuts


def main():
    print("=" * 112)
    print("EXP 1A: HOSTILE HOT-POTATO ADVERSARY (Bipartite L->R Cliques + ONLY b=1 Backward Edge!)")
    print("=" * 112)
    print(f"{'s':>3} {'n':>4} {'m':>5} | {'Strategy':<18} | {'FwdSucc':>7} {'BwdSucc':>7} {'HotPot':>7} | {'InitBwd':>7} {'Exact?':>6}")
    print("-" * 112)
    for s in [6, 10, 14]:
        n, edges, cid = build_hot_potato_bipartite(s)
        cuts = binary_tree_cuts(cid)
        ref_bits = None
        for strat in ["bfs", "max_min_idx", "max_min_cross_idx"]:
            bits, st = solve_lex_seq_instrumented(n, edges, cid, strategy=strat, check_cuts=cuts)
            if ref_bits is None:
                ref_bits = bits
            else:
                assert bits == ref_bits, f"EXACTNESS MISMATCH on hot_potato s={s}, strat={strat}!"
            print(
                f"{s:>3} {n:>4} {len(edges):>5} | {strat:<18} | {st['cross_fwd_succ']:>7} {st['cross_bwd_succ']:>7} "
                f"{st['hot_potato_succ']:>7} | {st['init_bwd_sum']:>7} {'EXACT':>6}"
            )

    print("\n" + "=" * 112)
    print("EXP 1B: COMPLETE DAG (n singleton clusters) + b BACKWARD EDGES (Random & Adversarial Orderings)")
    print("=" * 112)
    print(f"{'Instance':<32} | {'Strategy':<18} | {'FwdSucc':>7} {'BwdSucc':>7} {'HotPot':>7} | {'TreeBwd':>7} {'Exact?':>6}")
    print("-" * 112)
    for n, b, adv in [(16, 1, True), (24, 1, True), (24, 8, True), (24, 8, False), (32, 16, True), (32, 16, False)]:
        n_, edges, cid = build_complete_dag_plus_b_back(n, b, seed=42 + n + b, adv_order=adv)
        cuts = binary_tree_cuts(cid)
        ref_bits = None
        tag = f"DAG(n={n},b={b},{'ADV' if adv else 'RND'})"
        for strat in ["bfs", "max_min_idx", "max_min_cross_idx"]:
            bits, st = solve_lex_seq_instrumented(n_, edges, cid, strategy=strat, check_cuts=cuts)
            if ref_bits is None:
                ref_bits = bits
            else:
                assert bits == ref_bits, f"EXACTNESS MISMATCH on {tag}, strat={strat}!"
            # Verify ironclad forward bound!
            assert st["cross_fwd_succ"] <= st["init_bwd_sum"], (
                f"Forward bound violated: {st['cross_fwd_succ']} > {st['init_bwd_sum']}"
            )
            print(
                f"{tag:<32} | {strat:<18} | {st['cross_fwd_succ']:>7} {st['cross_bwd_succ']:>7} "
                f"{st['hot_potato_succ']:>7} | {st['init_bwd_sum']:>7} {'EXACT':>6}"
            )

    print("\n" + "=" * 112)
    print("EXP 1C: CHAIN OF CLIQUES (q=4 clusters x csize=8, n=32) + b BACKWARD EDGES")
    print("=" * 112)
    print(f"{'Instance':<32} | {'Strategy':<18} | {'FwdSucc':>7} {'BwdSucc':>7} {'HotPot':>7} | {'TreeBwd':>7} {'Exact?':>6}")
    print("-" * 112)
    for b, adv in [(1, True), (10, True), (10, False), (40, True), (40, False)]:
        n_, edges, cid = build_chain_of_expanders(4, 8, b, seed=100 + b, adv_order=adv)
        cuts = binary_tree_cuts(cid)
        ref_bits = None
        tag = f"Chain(4x8,b={b},{'ADV' if adv else 'RND'})"
        for strat in ["bfs", "max_min_idx", "max_min_cross_idx"]:
            bits, st = solve_lex_seq_instrumented(n_, edges, cid, strategy=strat, check_cuts=cuts)
            if ref_bits is None:
                ref_bits = bits
            else:
                assert bits == ref_bits, f"EXACTNESS MISMATCH on {tag}, strat={strat}!"
            assert st["cross_fwd_succ"] <= st["init_bwd_sum"]
            print(
                f"{tag:<32} | {strat:<18} | {st['cross_fwd_succ']:>7} {st['cross_bwd_succ']:>7} "
                f"{st['hot_potato_succ']:>7} | {st['init_bwd_sum']:>7} {'EXACT':>6}"
            )

    print("=" * 112)
    print("ALL CUT-MONOTONICITY CHECKS (0 VIOLATIONS) AND 100% EXACTNESS CHECKS PASSED!")


if __name__ == "__main__":
    main()
