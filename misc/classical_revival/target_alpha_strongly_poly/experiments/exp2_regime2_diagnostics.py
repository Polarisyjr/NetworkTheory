"""
Target Alpha - Experiment 2: Regime 2 Diagnostics (Mechanisms A1 & A2)
======================================================================
Empirically tests AND stress-tests:
  1. Mechanism A1 (Tardos 1985 / Goldberg-Tarjan 1990 Cost-Rounding):
     Measures exact number of Tardos rounds and arcs fixed per round on:
       - RandUniform_Kn (uniform real costs in [-1, 1])
       - TardosStaircase_Kn (edge-disjoint cycles with separated cost scales)
       - ExpCost_Kn (lexicographic unit-capacity circulation on K_n)
  2. Mechanism A2 (Pre-Saturated Multi-Source Successive Shortest Paths):
     Measures across n = 10, 16, 24, 32, 48:
       - Total augmentations B (vs n^2)
       - Total edge flips sum |P_k| (vs n^2 and n^3!)
       - Total non-zero potential-shift events: sum_k |{v : 0 < d_k(v) < D_k}|
       - Total distinct distance levels per Dijkstra: sum_k |distinct(d_k(v) < D_k)|
       - Total settled vertices sum_k |{v : d_k(v) < D_k}|
       - Total 0-distance vertices sum_k |{v : d_k(v) == 0}|
       - Exact cost cross-checked vs scipy HiGHS LP!
  3. Hostile Adversary Construction for SSP Potential Shifts & Flips:
     Tests whether an adversary can force BOTH sum |P_k| = Theta(n^3) AND
     sum_k |{v : 0 < d_k(v) < D_k}| = Theta(n^3)!
"""

import heapq
import math
import numpy as np
from scipy.optimize import linprog


def exact_lp_unit_circulation(n, edges):
    """Exact unit-capacity min-cost circulation via HiGHS LP."""
    m = len(edges)
    c = np.array([e[2] for e in edges], dtype=np.float64)
    A_eq = np.zeros((n, m), dtype=np.float64)
    for idx, (u, v, cost) in enumerate(edges):
        A_eq[v, idx] += 1.0
        A_eq[u, idx] -= 1.0
    res = linprog(c, A_eq=A_eq, b_eq=np.zeros(n), bounds=[(0.0, 1.0)] * m, method="highs")
    assert res.success, f"LP failed: {res.message}"
    return float(res.fun), res.x


def run_ssp_diagnostics(n, edges, verify_lp=False):
    """
    Pre-saturate all negative-cost edges (unit capacity), then run Multi-Source
    Successive Shortest Paths from S_+ = {v : excess[v] > 0} to S_- = {v : excess[v] < 0}.
    Records detailed primal & dual work statistics!
    edges: list of (u, v, cost)
    """
    # Build residual adjacency list: adj[u] = list of [v, cost, rev_idx, res_cap]
    adj = [[] for _ in range(n)]
    excess = [0] * n
    base_cost = 0.0

    def add_edge(u, v, cost, init_flow):
        idx_u = len(adj[u])
        idx_v = len(adj[v])
        adj[u].append([v, cost, idx_v, 1 - init_flow])
        adj[v].append([u, -cost, idx_u, init_flow])

    for (u, v, cost) in edges:
        if cost < 0.0:
            # Pre-saturate: f = 1, sends 1 from u to v -> excess[v] += 1, excess[u] -= 1
            base_cost += cost
            excess[v] += 1
            excess[u] -= 1
            add_edge(u, v, cost, 1)
        else:
            add_edge(u, v, cost, 0)

    # All residual arcs now have cost >= 0!
    pi = [0.0] * n
    total_excess_init = sum(e for e in excess if e > 0)

    augmentations = 0
    total_path_len = 0
    total_settled = 0
    total_zero_dist = 0
    total_strict_mid = 0       # vertices with 0 < d(v) < D
    total_distinct_levels = 0  # distinct values of d(v) in [0, D)
    total_edges_scanned = 0
    max_path_len = 0
    flow_cost = base_cost

    INF = float("inf")
    tol = 1e-11

    while True:
        sources = [v for v in range(n) if excess[v] > 0]
        if not sources:
            break
        dist = [INF] * n
        parent_v = [-1] * n
        parent_e = [-1] * n
        pq = []
        for s in sources:
            dist[s] = 0.0
            heapq.heappush(pq, (0.0, s))

        target = -1
        target_dist = INF
        settled_nodes = []

        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u] + tol:
                continue
            if excess[u] < 0:
                target = u
                target_dist = d
                break
            settled_nodes.append((u, d))
            pu = pi[u]
            for ei, (v, cost, rev_i, rcap) in enumerate(adj[u]):
                if rcap <= 0:
                    continue
                total_edges_scanned += 1
                rc = cost + pu - pi[v]
                if rc < -1e-9:
                    raise RuntimeError(f"Negative reduced cost {rc}!")
                if rc < 0.0:
                    rc = 0.0
                nd = d + rc
                if nd < dist[v] - tol:
                    dist[v] = nd
                    parent_v[v] = u
                    parent_e[v] = ei
                    heapq.heappush(pq, (nd, v))

        assert target != -1, "No augmenting path found while excess > 0!"

        # Update potentials: pi[v] += min(dist[v], target_dist)
        # Equivalently, shift settled nodes by d - target_dist (<= 0), unsettled by 0!
        # Let's use pi[v] += min(dist[v], target_dist) (standard Johnson)
        for v in range(n):
            if dist[v] < target_dist:
                pi[v] += dist[v]
            else:
                pi[v] += target_dist

        # Stats on settled nodes strictly before target_dist
        strict_mid = 0
        zero_cnt = 0
        levels = set()
        for (u, d) in settled_nodes:
            if d < target_dist - tol:
                if d <= tol:
                    zero_cnt += 1
                    levels.add(0.0)
                else:
                    strict_mid += 1
                    # Quantize relative to target_dist to count distinct shifts
                    levels.add(round(d / max(1e-15, target_dist), 8))
        total_settled += len(settled_nodes)
        total_zero_dist += zero_cnt
        total_strict_mid += strict_mid
        total_distinct_levels += len(levels)

        # Reconstruct path and push 1 unit
        path_len = 0
        curr = target
        while parent_v[curr] != -1:
            pv = parent_v[curr]
            ei = parent_e[curr]
            e_obj = adj[pv][ei]
            rev_i = e_obj[2]
            e_obj[3] -= 1
            adj[curr][rev_i][3] += 1
            flow_cost += e_obj[1]
            curr = pv
            path_len += 1

        excess[curr] -= 1
        excess[target] += 1
        augmentations += 1
        total_path_len += path_len
        if path_len > max_path_len:
            max_path_len = path_len

    if verify_lp:
        lp_cost, _ = exact_lp_unit_circulation(n, edges)
        rel_err = abs(flow_cost - lp_cost) / max(1.0, abs(lp_cost))
        assert rel_err < 1e-8, f"SSP mismatch vs LP: {flow_cost} vs {lp_cost}"

    return {
        "B": total_excess_init,
        "augs": augmentations,
        "total_flips": total_path_len,
        "avg_len": total_path_len / max(1, augmentations),
        "max_len": max_path_len,
        "total_settled": total_settled,
        "total_zero": total_zero_dist,
        "total_strict_mid": total_strict_mid,
        "total_levels": total_distinct_levels,
        "edges_scanned": total_edges_scanned,
        "cost": flow_cost,
    }


def karp_min_mean_cycle(n, active_edges):
    """
    Exact Karp's O(mn) minimum cycle mean on directed graph.
    active_edges: list of (u, v, cost).
    Returns: min_mean (float, or +inf if DAG).
    """
    INF = float("inf")
    # Add super-source connected to all vertices at step 0 with dist 0
    dp = [[INF] * n for _ in range(n + 1)]
    for v in range(n):
        dp[0][v] = 0.0
    for k in range(1, n + 1):
        prev = dp[k - 1]
        cur = dp[k]
        for (u, v, cost) in active_edges:
            if prev[u] < INF:
                val = prev[u] + cost
                if val < cur[v]:
                    cur[v] = val
    mu = INF
    for v in range(n):
        if dp[n][v] == INF:
            continue
        max_ratio = -INF
        for k in range(n):
            if dp[k][v] < INF:
                r = (dp[n][v] - dp[k][v]) / (n - k)
                if r > max_ratio:
                    max_ratio = r
        if max_ratio < mu:
            mu = max_ratio
    return mu


def simulate_tardos_rounds(n, edges):
    """
    Exact Tardos (1985) / Goldberg-Tarjan (1990) Cost-Rounding simulation on unit-capacity MCF.
    In each round:
      1. Compute exact min cycle mean mu of unfixed residual graph G_f. If mu >= -1e-12: DONE!
      2. eps = -mu. Compute eps-optimal potentials pi (Bellman-Ford with edge costs c_e + eps).
      3. Round reduced costs c^pi_e to integers bar_c_e = floor(2*n * c^pi_e / eps) clipped to [-4*n^2, 4*n^2].
         Solve exact MCF with rounded integer costs (using HiGHS LP as ideal weakly-poly oracle!).
         Compute optimal potentials pi' for the rounded problem (or tighten on original costs),
         giving eps' <= eps / (2n)-optimal circulation f'.
      4. Permanently fix EVERY unfixed arc e whose reduced cost |c^{pi'}_e| > n * eps' (exact GT90 rule)!
    Returns: (num_rounds, fixed_per_round_list, final_cost)
    """
    m = len(edges)
    fixed = [False] * m
    flow = [0.0] * m
    rounds = 0
    fixed_counts = []

    while True:
        # Build residual graph of UNFIXED edges
        res_edges = []
        for idx, (u, v, cost) in enumerate(edges):
            if fixed[idx]:
                continue
            if flow[idx] < 0.5:
                res_edges.append((u, v, cost))
            else:
                res_edges.append((v, u, -cost))

        if not res_edges:
            break

        mu = karp_min_mean_cycle(n, res_edges)
        if mu >= -1e-11:
            break

        rounds += 1
        eps = -mu

        # Step 1: Compute potentials pi_0 so c^{pi_0}_e >= -eps on all residual unfixed edges
        # (Bellman-Ford on costs c_e + eps has no negative cycle!)
        pi0 = [0.0] * n
        for _ in range(n):
            upd = False
            for (u, v, cost) in res_edges:
                if pi0[u] + cost + eps < pi0[v] - 1e-12:
                    pi0[v] = pi0[u] + cost + eps
                    upd = True
            if not upd:
                break

        # Step 2: Build rounded-cost subproblem on UNFIXED edges (preserving fixed flows via RHS b!)
        # Scale factor: alpha = eps / (4 * n)
        alpha = eps / (4.0 * n)
        unfixed_idx = [i for i in range(m) if not fixed[i]]
        mu_cnt = len(unfixed_idx)
        c_round = np.zeros(mu_cnt, dtype=np.float64)
        A_eq = np.zeros((n, mu_cnt), dtype=np.float64)
        b_eq = np.zeros(n, dtype=np.float64)
        for idx, (u, v, cost) in enumerate(edges):
            if fixed[idx]:
                b_eq[v] -= flow[idx]
                b_eq[u] += flow[idx]
        for k, idx in enumerate(unfixed_idx):
            u, v, cost = edges[idx]
            rc = cost + pi0[u] - pi0[v]
            # Clip rounded cost to [-8*n^2, 8*n^2] (poly(n)!)
            scaled = math.floor(rc / alpha + 0.5)
            scaled = max(-8 * n * n, min(8 * n * n, scaled))
            c_round[k] = float(scaled)
            A_eq[v, k] += 1.0
            A_eq[u, k] -= 1.0

        res = linprog(c_round, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, 1.0)] * mu_cnt, method="highs")
        assert res.success, f"Rounded LP failed in round {rounds}: {res.message}"

        for k, idx in enumerate(unfixed_idx):
            flow[idx] = round(float(res.x[k]))

        # Step 3: Compute new residual min cycle mean eps_new and potentials pi1 for NEW residual graph
        res_edges_new = []
        for idx in unfixed_idx:
            u, v, cost = edges[idx]
            if flow[idx] < 0.5:
                res_edges_new.append((u, v, cost))
            else:
                res_edges_new.append((v, u, -cost))

        mu_new = karp_min_mean_cycle(n, res_edges_new)
        eps_new = max(0.0, -mu_new)
        # Note: theoretically eps_new <= alpha = eps / (4*n) (unless clipped edges changed it,
        # wait: clipped edges at +/- 8*n^2 cannot participate in any negative cycle of rounded problem!)
        pi1 = [0.0] * n
        for _ in range(n):
            upd = False
            for (u, v, cost) in res_edges_new:
                if pi1[u] + cost + eps_new < pi1[v] - 1e-12:
                    pi1[v] = pi1[u] + cost + eps_new
                    upd = True
            if not upd:
                break

        # Step 4: Fix every unfixed arc with |c^{pi1}_e| > n * eps_new + 1e-9
        # (Exact GT90 / Tardos fixing theorem!)
        thresh = n * eps_new + 1e-9
        newly_fixed = 0
        for idx in unfixed_idx:
            u, v, cost = edges[idx]
            rc = cost + pi1[u] - pi1[v]
            # Wait: check residual arc reduced cost!
            res_rc = rc if flow[idx] < 0.5 else -rc
            if res_rc > thresh:
                fixed[idx] = True
                newly_fixed += 1
        fixed_counts.append(newly_fixed)
        if newly_fixed == 0:
            # Should not happen unless mu_new == 0 (already optimal!)
            if eps_new <= 1e-11:
                break
            raise RuntimeError(f"Tardos round {rounds} fixed 0 arcs! eps={eps}, eps_new={eps_new}")

    total_cost = sum(edges[i][2] * flow[i] for i in range(m))
    return rounds, fixed_counts, total_cost


def build_rand_uniform_kn(n, seed=0):
    rng = np.random.RandomState(seed)
    return [(i, j, float(rng.uniform(-1.0, 1.0))) for i in range(n) for j in range(n) if i != j]


def build_tardos_staircase_kn(n, base=10.0):
    """
    Dense K_n with m/2 = n*(n-1)/2 pairs (u, v), (v, u) at exponentially separated cost scales!
    Use modest base=1.08 or geometric blocks if n large, or exact big-ratio for small n so
    float64 doesn't underflow!
    Wait: for n=8, M=28 pairs; base = 3.0 -> 3^28 ~ 2.3e13 (fits cleanly in float64 with 16 digits!).
    Wait: for Tardos to fix ONLY 2 edges per round, we need ratio > 4*n!
    For n=6, M=15 pairs, 4*n = 24, 30^15 ~ 1.4e22 -> wait: in float64, 30^15 / 30^0 = 1.4e22 > 1e16
    so smallest scales lose precision ONLY relative to largest, NOT relative to each other!
    Even cleaner: test n=5 (M=10 pairs, ratio 25 -> 25^10 = 9.5e13 < 1e15, 100% exact in float64!)
    and n=6 (M=15 pairs, ratio 12 -> 12^15 = 1.5e16, wait: 10^15 works!).
    """
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    M = len(pairs)
    edges = []
    for k, (u, v) in enumerate(pairs):
        scale = base ** (M - 1 - k)
        edges.append((u, v, -scale))
        edges.append((v, u, 0.0))
    return edges


def build_exp_cost_kn(n, base=2.2, seed=0):
    """Lexicographic unit-capacity circulation on K_n: random signs * base^(m-1-k)."""
    rng = np.random.RandomState(seed)
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    rng.shuffle(pairs)
    m = len(pairs)
    edges = []
    for k, (u, v) in enumerate(pairs):
        sign = -1.0 if rng.rand() < 0.5 else 1.0
        # Keep dynamic range within float64 (~1e14) by choosing base = 10^(14 / m)
        edges.append((u, v, sign * (base ** (m - 1 - k))))
    return edges


def build_ssp_adversary_zigzag(n):
    """
    Hostile SSP adversary trying to force long paths & many non-zero potential shifts!
    Constructs a dense K_n where negative edges create Theta(n^2) excess AND the cheapest
    return paths weave through a multi-layered staircase of distinct costs!
    """
    # Partition vertices into L layers of size w (say L = n//4, w = 4? No, B <= w^2 * L?
    # Wait: to have B = Theta(n^2), we MUST have Theta(n) sources with Theta(n) excess each!)
    # Let's try: S_+ (n/3), M (n/3), S_- (n/3), with:
    #  - Pre-saturated negative edges from S_- -> S_+ (Wait: saturating S_- -> S_+ puts +excess on S_+ and -deficit on S_-!)
    #  - Forward edges S_+ -> M with distinct staggered costs
    #  - Internal edges inside M forming a dense DAG with distinct staggered costs (trying to force long paths!)
    #  - Forward edges M -> S_- with distinct staggered costs
    k = n // 3
    S_plus = list(range(0, k))
    M = list(range(k, 2 * k))
    S_minus = list(range(2 * k, 3 * k))
    edges = []
    # Negative edges S_- -> S_+ (all k^2 edges, cost -1e6 so all pre-saturate, giving excess +k on S_+, -k on S_-)
    for t in S_minus:
        for s in S_plus:
            edges.append((t, s, -1e6))
    # Edges S_+ -> M: cost depends on both s and m
    for i, s in enumerate(S_plus):
        for j, m_v in enumerate(M):
            edges.append((s, m_v, 10.0 * j + 0.01 * i))
    # Internal DAG edges inside M: m_a -> m_b (a < b) with small cost so paths chain through M!
    for a in range(k):
        for b in range(a + 1, k):
            # Make (a -> a+1) cheap (cost 1.0), longer jumps (b-a) * 1.0 + 0.5*(b-a)^2
            edges.append((M[a], M[b], float(b - a) + 0.05 * (b - a) ** 2 + 1e-4 * a))
    # Edges M -> S_-: make higher-index M vertices MUCH cheaper to reach S_- so flow wants to traverse M!
    for j, m_v in enumerate(M):
        for r, t in enumerate(S_minus):
            edges.append((m_v, t, 10.0 * (k - 1 - j) + 0.1 * r + 1e-3 * j * r))
    return edges


def main():
    print("=" * 105)
    print("EXP 2A: MECHANISM A1 — TARDOS (1985) COST-ROUNDING ROUNDS ON DENSE K_n")
    print("=" * 105)
    for name, n, edges in [
        ("RandUniform_Kn(n=6)", 6, build_rand_uniform_kn(6, seed=1)),
        ("RandUniform_Kn(n=8)", 8, build_rand_uniform_kn(8, seed=2)),
        ("TardosStaircase(n=4, base=60)", 4, build_tardos_staircase_kn(4, base=60.0)),
        ("TardosStaircase(n=5, base=25)", 5, build_tardos_staircase_kn(5, base=25.0)),
        ("TardosStaircase(n=6, base=8)", 6, build_tardos_staircase_kn(6, base=8.0)),
        ("ExpCost_Kn(n=5, base=10^(12/20))", 5, build_exp_cost_kn(5, base=10 ** (12.0 / 20.0), seed=3)),
    ]:
        lp_cost, _ = exact_lp_unit_circulation(n, edges)
        rounds, fcounts, t_cost = simulate_tardos_rounds(n, edges)
        rel_err = abs(t_cost - lp_cost) / max(1.0, abs(lp_cost))
        assert rel_err < 1e-6, f"Tardos mismatch on {name}: {t_cost} vs {lp_cost}"
        print(
            f"{name:<34} | m={len(edges):>3} | Rounds={rounds:>3} (M={n*(n-1)//2:>2}) | "
            f"AvgFixed/Rd={len(edges)/max(1,rounds):>5.2f} | First 8 fixed: {fcounts[:8]}"
        )

    print("\n" + "=" * 105)
    print("EXP 2B: MECHANISM A2 — SSP PRIMAL/DUAL WORK SCALING ON DENSE UNIT-CAPACITY K_n")
    print("=" * 105)
    print(
        f"{'Family':<22} {'n':>3} {'m':>5} {'B=augs':>6} | "
        f"{'Flips':>7} {'Flips/n^2':>9} {'AvgL':>5} {'MaxL':>4} | "
        f"{'StrictMid':>9} {'Mid/n^2':>8} {'Levels':>7} {'Scanned/n^4':>11}"
    )
    print("-" * 105)
    for fam_name, builder in [
        ("RandUniform_Kn", lambda n: build_rand_uniform_kn(n, seed=42 + n)),
        ("ZigZagDAG_Kn", lambda n: build_ssp_adversary_zigzag(n)),
        ("ExpCost_Kn", lambda n: build_exp_cost_kn(n, base=10 ** (12.0 / (n * (n - 1))), seed=7 + n)),
    ]:
        for n in [12, 18, 24, 36]:
            edges = builder(n)
            m = len(edges)
            stats = run_ssp_diagnostics(n, edges, verify_lp=(n <= 18))
            print(
                f"{fam_name:<22} {n:>3} {m:>5} {stats['augs']:>6} | "
                f"{stats['total_flips']:>7} {stats['total_flips']/(n*n):>9.2f} {stats['avg_len']:>5.2f} {stats['max_len']:>4} | "
                f"{stats['total_strict_mid']:>9} {stats['total_strict_mid']/(n*n):>8.2f} "
                f"{stats['total_levels']:>7} {stats['edges_scanned']/(n**4):>11.5f}"
            )
        print("-" * 105)


if __name__ == "__main__":
    main()
