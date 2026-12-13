"""
Round 3 - Experiment 2: Stress-Testing Exact Lex-Last Path Selection (w(e) = 2^{m - idx(e)} for
unsatisfied edges, 0 for free/satisfied edges) vs Hostile Adversaries to determine whether
Hot-Potato Backward Flips are bounded by O(b log n) or can still blow up to Omega(n^2)!
"""

import heapq
import numpy as np
from exp1_monotonicity_and_hotpotato import (
    solve_lex_seq_instrumented,
    build_hot_potato_bipartite,
    build_complete_dag_plus_b_back,
    build_chain_of_expanders,
    binary_tree_cuts,
)


def solve_lex_with_exact_lexlast(n, ordered_edges, cluster_id, cross_only=False):
    """
    Runs exact Lexicographic Unit-Capacity Circulation, choosing P_k via EXACT Dijkstra
    with exact Python big-integer weights:
      - If flipping edge e makes it SATISFIED (cur_f[e]^1 == pref[e]): weight = 0
      - Else (flipping e makes it UNSATISFIED):
          if cross_only and not (orig forward cross-cluster and cur_f[e]==0): weight = 0
          else: weight = 1 << (m - 1 - eid)
    Note: All weights are >= 0, so Dijkstra finds the EXACT minimum-weight path P_k!
    """
    m = len(ordered_edges)
    adj = [{} for _ in range(n)]
    cur_f = [0] * m
    prefs = [e[2] for e in ordered_edges]
    orig_uv = [(e[0], e[1]) for e in ordered_edges]
    for eid, (u, v, _) in enumerate(ordered_edges):
        adj[u][eid] = v

    fixed_bits = [0] * m
    stats = {
        "intra_succ": 0,
        "cross_fwd_succ": 0,
        "cross_bwd_succ": 0,
        "hot_potato_succ": 0,
        "total_succ": 0,
    }

    for eid, (u, v, pref) in enumerate(ordered_edges):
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

        if cur_f[eid] == pref:
            fixed_bits[eid] = pref
            continue

        src, dst = y, x
        # Exact non-negative Dijkstra with big-int weights + hop tie-break
        dist = [None] * n
        hops = [10**9] * n
        parent_v = [-1] * n
        parent_e = [-1] * n
        dist[src] = 0
        hops[src] = 0
        pq = [(0, 0, src)]
        found = False
        while pq:
            d, h, cur = heapq.heappop(pq)
            if dist[cur] != d or hops[cur] != h:
                continue
            if cur == dst:
                found = True
                break
            for neid, nxt in adj[cur].items():
                if (cur_f[neid] ^ 1) == prefs[neid]:
                    w = 0
                else:
                    if cross_only:
                        ou, ov = orig_uv[neid]
                        if cluster_id[ou] < cluster_id[ov] and cur_f[neid] == 0:
                            w = 1 << (m - 1 - neid)
                        else:
                            w = 0
                    else:
                        w = 1 << (m - 1 - neid)
                nd = d + w
                nh = h + 1
                if dist[nxt] is None or nd < dist[nxt] or (nd == dist[nxt] and nh < hops[nxt]):
                    dist[nxt] = nd
                    hops[nxt] = nh
                    parent_v[nxt] = cur
                    parent_e[nxt] = neid
                    heapq.heappush(pq, (nd, nh, nxt))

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
            stats["total_succ"] += 1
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

    return fixed_bits, stats


def build_adversarial_interleaved_dag(n, b, seed=0):
    """
    Tries to break exact lex-last by interleaving backward edges (pref=1),
    forward edges (pref=1), and forward edges (pref=0) in hostile patterns!
    """
    rng = np.random.RandomState(seed)
    fwd = [(i, j) for i in range(n) for j in range(i + 1, n)]
    bwd_all = [(j, i) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(bwd_all)
    bwd = bwd_all[:b]
    rng.shuffle(fwd)
    # Put half of bwd first (pref=1), then mix of fwd (some pref=1, mostly pref=0), then rest of bwd
    edges = []
    for u, v in bwd[: b // 2]:
        edges.append((u, v, 1))
    for idx, (u, v) in enumerate(fwd):
        pref = 1 if (idx % 5 == 0) else 0
        edges.append((u, v, pref))
    for u, v in bwd[b // 2 :]:
        edges.append((u, v, 1))
    # Also try shuffling with biased early bwd
    return n, edges, list(range(n))


def build_nested_chain_adversary(k):
    """
    Tries to trigger cascading hot potatoes across k layers L_0 -> L_1 -> ... -> L_{k-1}:
    Each layer has size 2 (or 3), ALL forward edges between consecutive/all layers with pref=0,
    and multiple backward edges with pref=1 plus targeted pref=1 forward edges!
    """
    n = 3 * k
    cluster_id = [v // 3 for v in range(n)]
    edges = []
    # Backward edges from last layer to first layer (pref=1)
    for i in range(3):
        edges.append((n - 1 - i, i, 1))
    # Forward edges with pref=1 interspersed to trigger rerouting?
    # Forward edges L_a -> L_b (a < b)
    fwd = []
    for a in range(k):
        for b in range(a + 1, k):
            for u in range(3 * a, 3 * a + 3):
                for v in range(3 * b, 3 * b + 3):
                    fwd.append((u, v))
    # Order forward edges from early layers first, alternating pref
    for idx, (u, v) in enumerate(fwd):
        edges.append((u, v, 1 if idx % 7 == 0 else 0))
    # Internal layer cliques last
    for a in range(k):
        for u in range(3 * a, 3 * a + 3):
            for v in range(3 * a, 3 * a + 3):
                if u != v:
                    edges.append((u, v, 0))
    return n, edges, cluster_id


def main():
    print("=" * 115)
    print("EXP 2: EXACT LEX-LAST PATH SELECTION (w=2^{m-idx} for unsat, 0 for free) — CAN HOT POTATOES STILL HAPPEN?!")
    print("=" * 115)
    print(f"{'Instance':<32} | {'Mode':<14} | {'FwdSucc':>7} {'BwdSucc':>7} {'HotPot':>7} {'TotSucc':>7} | {'TreeBwd':>7} {'Exact?':>6}")
    print("-" * 115)

    cases = [
        ("HotPot(s=10,b=1)", *build_hot_potato_bipartite(10)),
        ("DAG(n=24,b=8,ADV)", *build_complete_dag_plus_b_back(24, 8, seed=74, adv_order=True)),
        ("DAG(n=24,b=8,RND)", *build_complete_dag_plus_b_back(24, 8, seed=74, adv_order=False)),
        ("DAG(n=32,b=16,ADV)", *build_complete_dag_plus_b_back(32, 16, seed=90, adv_order=True)),
        ("DAG(n=32,b=16,RND)", *build_complete_dag_plus_b_back(32, 16, seed=90, adv_order=False)),
        ("Chain(4x8,b=40,ADV)", *build_chain_of_expanders(4, 8, 40, seed=140, adv_order=True)),
        ("Chain(4x8,b=40,RND)", *build_chain_of_expanders(4, 8, 40, seed=140, adv_order=False)),
        ("Interleaved(n=24,b=10)", *build_adversarial_interleaved_dag(24, 10, seed=7)),
        ("Interleaved(n=30,b=15)", *build_adversarial_interleaved_dag(30, 15, seed=8)),
        ("NestedChain(k=8,n=24)", *build_nested_chain_adversary(8)),
    ]

    for name, n, edges, cid in cases:
        cuts = binary_tree_cuts(cid)
        ref_bits, st_bfs = solve_lex_seq_instrumented(n, edges, cid, strategy="bfs", check_cuts=cuts)
        tree_bwd = st_bfs["init_bwd_sum"]
        for mode, cross_only in [("lexlast_all", False), ("lexlast_cross", True)]:
            bits, st = solve_lex_with_exact_lexlast(n, edges, cid, cross_only=cross_only)
            assert bits == ref_bits, f"MISMATCH on {name} ({mode})!"
            print(
                f"{name:<32} | {mode:<14} | {st['cross_fwd_succ']:>7} {st['cross_bwd_succ']:>7} "
                f"{st['hot_potato_succ']:>7} {st['total_succ']:>7} | {tree_bwd:>7} {'EXACT':>6}"
            )

    print("=" * 115)


if __name__ == "__main__":
    main()
