#!/usr/bin/env python3
"""
Sprint 44 — TESTING `SPGraft` & `SPGraft+Pull` AGAINST `WindowedDelete` & `PermanentDelete`
(Keeping W = 10% of edges banned at once -> graph STAYS a strong expander at ALL times,
preventing the restored edge from immediately snapping u_1 back to depth 1!)
"""

from collections import deque
import numpy as np
from verify_sprint40_final_boss_beta1_expander_1swap import random_d_regular_expander
from verify_sprint43_sp_root_grafting_vs_adversary import (
    bfs_rooted_tree,
    compute_depths_and_children,
    graft_path_monotone,
)


def shortest_path_avoiding_set(n, adj, src, dst, banned_set):
    par = [-1] * n
    par[src] = src
    q = deque([src])
    while q:
        u = q.popleft()
        if u == dst:
            break
        for v in adj[u]:
            e = (min(u, v), max(u, v))
            if e in banned_set:
                continue
            if par[v] == -1:
                par[v] = u
                q.append(v)
    if par[dst] == -1:
        return None
    path = []
    cur = dst
    while cur != src:
        path.append(cur)
        cur = par[cur]
    path.append(src)
    path.reverse()
    return path


def run_windowed_spgraft(n, window_frac=0.10, deep_pull=False, steps=250, seed=42):
    adj, edge_list = random_d_regular_expander(n, d=4, seed=seed)
    root = 0
    parent = bfs_rooted_tree(n, adj, root)
    depth, _, _ = compute_depths_and_children(n, parent, root)
    init_d0 = max(depth)
    H_cap = 3 * init_d0
    win_size = max(4, int(window_frac * len(edge_list)))

    banned_q = deque()
    banned_set = set()
    peak_d = init_d0
    total_swaps = 0
    total_pulls = 0
    actual_steps = 0

    for step in range(steps):
        depth, children, _ = compute_depths_and_children(n, parent, root)
        order = []
        q = deque([root])
        while q:
            u = q.popleft()
            order.append(u)
            for c in children[u]:
                q.append(c)
        sub_sz = [1] * n
        sub_maxd = list(depth)
        for u in reversed(order):
            if u != root:
                p = parent[u]
                sub_sz[p] += sub_sz[u]
                if sub_maxd[u] > sub_maxd[p]:
                    sub_maxd[p] = sub_maxd[u]

        # Pick the child of root whose subtree contains the DEEPEST vertex (and whose deletion doesn't disconnect root!)
        cands = sorted(children[root], key=lambda c: (sub_maxd[c], sub_sz[c]), reverse=True)
        chosen = None
        chosen_path = None
        for u in cands:
            del_e = (min(root, u), max(root, u))
            test_banned = banned_set | {del_e}
            # Ensure root still has degree >= 1 and graph stays connected!
            p = shortest_path_avoiding_set(n, adj, root, u, test_banned)
            if p is not None:
                chosen = u
                chosen_path = p
                break
        if chosen is None:
            # Try ANY tree edge (depth <= 2) whose deletion preserves connectivity
            all_cands = sorted([v for v in range(n) if v != root], key=lambda v: (sub_maxd[v], -depth[v]), reverse=True)
            for u in all_cands:
                del_e = (min(parent[u], u), max(parent[u], u))
                p = shortest_path_avoiding_set(n, adj, root, u, banned_set | {del_e})
                if p is not None:
                    chosen = u
                    chosen_path = p
                    break
        if chosen is None:
            break

        actual_steps += 1
        del_e = (min(parent[chosen], chosen), max(parent[chosen], chosen))
        parent[chosen] = -1
        banned_set.add(del_e)
        banned_q.append(del_e)
        if len(banned_q) > win_size:
            old_e = banned_q.popleft()
            banned_set.discard(old_e)

        sw, depth = graft_path_monotone(n, parent, root, chosen_path)
        total_swaps += sw

        if deep_pull:
            while max(depth) > H_cap:
                deepest = int(np.argmax(depth))
                target = deepest
                # Walk up to depth == 2 * init_d0 (pulls entire overflowing branch!)
                while depth[target] > 2 * init_d0:
                    target = parent[target]
                q_path = shortest_path_avoiding_set(n, adj, root, target, banned_set)
                if q_path is None or len(q_path) - 1 >= depth[target]:
                    break
                sw2, depth = graft_path_monotone(n, parent, root, q_path)
                total_swaps += sw2
                total_pulls += 1
                if total_pulls > 50 * steps:
                    break

        peak_d = max(peak_d, max(depth))

    return init_d0, peak_d, max(depth), total_swaps / max(actual_steps, 1), total_pulls / max(actual_steps, 1)


def main():
    print("=== SPRINT 44: `SPGraft` vs WINDOWED ROOT-ESCALATION ADVERSARY (10% edges banned at once) ===")
    print("-" * 115)
    for n in [64, 128, 256, 512]:
        for pull in [False, True]:
            d0, dmax, dfin, avg_sw, avg_p = run_windowed_spgraft(n, window_frac=0.10, deep_pull=pull, steps=200)
            mode = "SPGraft+Pull" if pull else "PlainSPGraft"
            print(
                f"n={n:3d} (d0={d0:2d}, cap={3*d0:2d}) | {mode:>12} | "
                f"MaxDepth: {d0:2d} -> peak {dmax:3d}, fin {dfin:3d} | "
                f"AvgSwaps/step={avg_sw:6.2f} (Pulls/step={avg_p:5.2f})"
            )
        print("-" * 115)


if __name__ == "__main__":
    main()
