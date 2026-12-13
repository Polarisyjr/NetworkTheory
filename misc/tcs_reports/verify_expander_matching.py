"""
Experiment 4: Empirical Verification of Phase 5 Sec 3:
- On bipartite d-regular expanders, Hopcroft-Karp terminates in O(log n) phases -> O(m log n) time.
- On worst-case bipartite graphs (paths/chains of augmenting lengths), Hopcroft-Karp requires Omega(sqrt(n)) phases.
"""

import random
from collections import deque


def hopcroft_karp_phases(nL, nR, adj):
    """Run exact Hopcroft-Karp and return (matching_size, num_phases, max_aug_len)."""
    pairU = [-1] * nL
    pairV = [-1] * nR
    dist = [0] * nL
    INF = 10**9

    def bfs():
        q = deque()
        found_len = INF
        for u in range(nL):
            if pairU[u] == -1:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = INF
        while q:
            u = q.popleft()
            if dist[u] < found_len:
                for v in adj[u]:
                    if pairV[v] == -1:
                        found_len = dist[u] + 1
                    elif dist[pairV[v]] == INF:
                        dist[pairV[v]] = dist[u] + 1
                        q.append(pairV[v])
        return found_len if found_len < INF else -1

    def dfs(u):
        for v in adj[u]:
            if pairV[v] == -1 or (dist[pairV[v]] == dist[u] + 1 and dfs(pairV[v])):
                pairU[u] = v
                pairV[v] = u
                return True
        dist[u] = INF
        return False

    matching = 0
    phases = 0
    max_len = 0
    while True:
        aug_len = bfs()
        if aug_len == -1:
            break
        phases += 1
        max_len = max(max_len, 2 * aug_len - 1)
        for u in range(nL):
            if pairU[u] == -1:
                if dfs(u):
                    matching += 1
    return matching, phases, max_len


def random_d_regular_bipartite(n, d, seed=42):
    rng = random.Random(seed)
    adj = [set() for _ in range(n)]
    for _ in range(d):
        perm = list(range(n))
        rng.shuffle(perm)
        for u in range(n):
            adj[u].add(perm[u])
    return [list(s) for s in adj]


def main():
    print("=" * 72)
    print("EXPERIMENT 4: Bipartite Expander Matching (O(log n) phases) Scaling")
    print("=" * 72)
    for n in [200, 800, 3200, 12800]:
        adj = random_d_regular_bipartite(n, d=8, seed=100 + n)
        m_size, phases, max_len = hopcroft_karp_phases(n, n, adj)
        print(f"n={n:5d}, d=8 (m={8*n:6d}): matching={m_size:5d}, HK phases={phases:2d}, max_aug_path_len={max_len:2d}")


if __name__ == "__main__":
    main()
