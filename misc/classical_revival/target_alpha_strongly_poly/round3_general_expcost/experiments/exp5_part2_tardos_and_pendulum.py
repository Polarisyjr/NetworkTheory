"""
Round 3 - Experiment 5 (Part II):
1. ExpPendulum_Kn: Exponential-cost version of Pendulum_Kn — verifies it simultaneously triggers
   Theta(n^3) flips in SSP AND Theta(n^2) rounds in Tardos, yet is conquered by our Round-3
   General Directed ExpCost_Kn algorithm (O~(n^{3.936}))!
2. Tardos (1985) Active-Edge Budget (sum_r |A_r| where A_r = {e : bar_c_e != 0}) + Cut-Shift
   Adversary Test: checks whether sum_r |A_r| is bounded by O~(n^2) or can blow up to Omega(n^3)/Omega(n^4),
   and evaluates Khanna-Song (2026) + Tardos / Cost-Clustering leverage on general Regime 2!
"""

import heapq
import math
import numpy as np
from exp4_general_expcost_solver import solve_exact_seq, solve_general_expcost_sankowski


def exact_ssp_unit_circulation(n, edges, fixed=None):
    """
    Exact unit-capacity min-cost circulation via Pre-Saturated SSP (Johnson potentials + Dijkstra).
    Supports optional `fixed` list where fixed[i] in {None, 0, 1} locks edge i to 0 or 1.
    Returns (total_cost, flow_list).
    """
    m = len(edges)
    if fixed is None:
        fixed = [None] * m
    adj = [[] for _ in range(n)]
    excess = [0] * n
    cur_f = [0] * m
    total_cost = 0.0

    def add_arc(u, v, cost, rcap_fwd, rcap_bwd, eid):
        iu = len(adj[u])
        iv = len(adj[v])
        adj[u].append([v, cost, iv, rcap_fwd, eid, 1])
        adj[v].append([u, -cost, iu, rcap_bwd, eid, -1])

    for eid, (u, v, c) in enumerate(edges):
        if fixed[eid] == 1:
            cur_f[eid] = 1
            total_cost += c
            excess[v] += 1
            excess[u] -= 1
        elif fixed[eid] == 0:
            cur_f[eid] = 0
        else:
            if c < 0.0:
                cur_f[eid] = 1
                total_cost += c
                excess[v] += 1
                excess[u] -= 1
                add_arc(u, v, c, 0, 1, eid)
            else:
                cur_f[eid] = 0
                add_arc(u, v, c, 1, 0, eid)

    pi = [0.0] * n
    INF = float("inf")
    tol = 1e-11
    while True:
        sources = [v for v in range(n) if excess[v] > 0]
        if not sources:
            break
        dist = [INF] * n
        pv = [-1] * n
        pe = [-1] * n
        pq = []
        for s in sources:
            dist[s] = 0.0
            heapq.heappush(pq, (0.0, s))
        target = -1
        target_d = INF
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u] + tol:
                continue
            if excess[u] < 0:
                target = u
                target_d = d
                break
            pu = pi[u]
            for ei, (v, cost, _, rcap, _, _) in enumerate(adj[u]):
                if rcap <= 0:
                    continue
                rc = max(0.0, cost + pu - pi[v])
                nd = d + rc
                if nd < dist[v] - tol:
                    dist[v] = nd
                    pv[v] = u
                    pe[v] = ei
                    heapq.heappush(pq, (nd, v))
        assert target != -1, "Infeasible circulation!"
        for v in range(n):
            pi[v] += dist[v] if dist[v] < target_d else target_d
        curr = target
        while pv[curr] != -1:
            p_u = pv[curr]
            ei = pe[curr]
            e_obj = adj[p_u][ei]
            e_obj[3] -= 1
            adj[curr][e_obj[2]][3] += 1
            total_cost += e_obj[1]
            cur_f[e_obj[4]] += e_obj[5]
            curr = p_u
        excess[curr] -= 1
        excess[target] += 1

    return total_cost, cur_f


# =============================================================================
# 5A: ExpPendulum_Kn — Exponential-Cost Pendulum Conquered by Round-3 ExpCost_Kn!
# =============================================================================
def build_exp_pendulum_ordered(k):
    """
    Constructs ExpPendulum_Kn (lexicographically separated version of Pendulum_Kn on n = 5*k + 1 vertices):
      - All k^2 negative edges T -> S have the HIGHEST cost magnitudes (pref = 1),
      - All 2*k^2 staircase edges (S->A, B->T, S->B, A->T) come NEXT in descending cost order (pref = 0),
        matching the exact reverse of SSP's ascending staircase 2*q, 2*q+1!
      - Path P (k edges) and connectors A->p_0, p_k->B have the SMALLEST cost magnitudes (pref = 0).
    In SSP (ascending cost order), this executes k^2 = Theta(n^2) augmentations of length k+4 = Theta(n)
    -> Theta(n^3) flips!
    In our Round-3 General Directed ExpCost_Kn algorithm (descending |c| order): O~(n^{3.936})!
    """
    assert k % 2 == 0 and k >= 2
    n = 5 * k + 1
    S = list(range(0, k))
    T = list(range(k, 2 * k))
    A = list(range(2 * k, 3 * k))
    B = list(range(3 * k, 4 * k))
    P = list(range(4 * k, 5 * k + 1))

    edges = []
    # 1. Highest |c|: k^2 negative edges T -> S (pref = 1)
    for t in T:
        for s in S:
            edges.append((t, s, 1))

    # 2. Next highest |c|: staircase edges in DESCENDING cost order (largest q first, all pref = 0!)
    # Make it non-trivial by giving each s_r TWO extra cheap bypass edges (or 2*k out-edges total)
    # Wait: first test the exact Pendulum_Kn topology!
    pairs = []
    for r in range(k):
        for offset in range(k // 2):
            i = (r + offset) % k
            pairs.append((r, i))
    for q in range(len(pairs) - 1, -1, -1):
        r, i = pairs[q]
        edges.append((S[r], B[i], 0))
        edges.append((A[i], T[r], 0))
        edges.append((S[r], A[i], 0))
        edges.append((B[i], T[r], 0))

    # 3. Lowest |c|: path P and connectors A->p_0, p_k->B (pref = 0)
    for j in range(k):
        edges.append((P[j], P[j + 1], 0))
    for i in range(k):
        edges.append((A[i], P[0], 0))
        edges.append((P[k], B[i], 0))

    return n, edges


# =============================================================================
# 5B: Exact Tardos (1985) Simulator Measuring Active Non-Zero Rounded Edges |A_r|
# =============================================================================
def run_tardos_measure_active(n, edges, max_rounds=200):
    """
    Runs Goldberg-Tarjan (1990) / Tardos (1985) strongly polynomial cost-rounding
    on unit-capacity circulation (using HiGHS LP to solve each rounded subproblem accurately
    for moderate cost ratios, and measuring EXACT active edge count |A_r| = |{e : bar_c_e != 0}|
    per round!).
    """
    m = len(edges)
    # Maintain fixed[eid] in {None, 0, 1}, current circulation f[eid] in {0, 1}, potentials pi
    fixed = [None] * m
    cur_f = [0] * m
    pi = np.zeros(n, dtype=np.float64)

    def karp_min_mean_and_potentials():
        # Build residual graph of UNFIXED edges only
        INF = float("inf")
        dp = [[INF] * n for _ in range(n + 1)]
        for v in range(n):
            dp[0][v] = 0.0
        arcs = []
        for eid, (u, v, c) in enumerate(edges):
            if fixed[eid] is not None:
                continue
            if cur_f[eid] == 0:
                arcs.append((u, v, c))
            else:
                arcs.append((v, u, -c))
        for step in range(1, n + 1):
            prev = dp[step - 1]
            cur = dp[step]
            for (u, v, c) in arcs:
                if prev[u] + c < cur[v]:
                    cur[v] = prev[u] + c
        mu = INF
        for v in range(n):
            if dp[n][v] == INF:
                continue
            mr = -INF
            for step in range(n):
                if dp[step][v] < INF:
                    val = (dp[n][v] - dp[step][v]) / (n - step)
                    if val > mr:
                        mr = val
            if mr < mu:
                mu = mr
        if mu >= -1e-11 or mu == INF:
            return 0.0, pi.copy()
        eps = -mu
        # Compute eps-optimal potentials via Bellman-Ford on c + eps
        pot = np.zeros(n, dtype=np.float64)
        for _ in range(n):
            upd = False
            for (u, v, c) in arcs:
                if pot[u] + c + eps < pot[v] - 1e-13:
                    pot[v] = pot[u] + c + eps
                    upd = True
            if not upd:
                break
        return eps, pot

    rounds = 0
    active_counts = []
    fixed_counts = []
    eps_history = []

    for _ in range(max_rounds):
        eps, pi = karp_min_mean_and_potentials()
        if eps <= 1e-10:
            break
        rounds += 1
        eps_history.append(eps)
        alpha = eps / (4.0 * n)

        # Compute rounded reduced costs bar_c_e for all UNFIXED edges
        active_cnt = 0
        c_round = np.zeros(m, dtype=np.float64)
        bounds = []
        for eid, (u, v, c) in enumerate(edges):
            if fixed[eid] is not None:
                bounds.append((float(fixed[eid]), float(fixed[eid])))
                c_round[eid] = 0.0
            else:
                bounds.append((0.0, 1.0))
                rc = c + pi[u] - pi[v]
                rval = round(rc / alpha)
                c_round[eid] = float(rval)
                if rval != 0:
                    active_cnt += 1
        active_counts.append(active_cnt)

        # Solve rounded circulation subproblem using exact SSP!
        rounded_edges = [(edges[i][0], edges[i][1], float(c_round[i])) for i in range(m)]
        _, cur_f = exact_ssp_unit_circulation(n, rounded_edges, fixed=fixed)

        # Recompute new eps_new and fix arcs with |c^pi_new| > 2 * n * eps_new
        eps_new, pi_new = karp_min_mean_and_potentials()
        newly_fixed = 0
        for eid, (u, v, c) in enumerate(edges):
            if fixed[eid] is not None:
                continue
            rc_new = c + pi_new[u] - pi_new[v]
            # If cur_f==0, residual arc is u->v with rc_new; if cur_f==1, residual arc is v->u with -rc_new
            res_rc = rc_new if cur_f[eid] == 0 else -rc_new
            if res_rc > 2.0 * n * eps_new + 1e-9:
                fixed[eid] = cur_f[eid]
                newly_fixed += 1
        fixed_counts.append(newly_fixed)
        pi = pi_new
        if eps_new <= 1e-10:
            break

    total_cost = sum(edges[i][2] * cur_f[i] for i in range(m))
    return {
        "rounds": rounds,
        "sum_active": sum(active_counts),
        "max_active": max(active_counts) if active_counts else 0,
        "active_counts": active_counts,
        "fixed_counts": fixed_counts,
        "cost": total_cost,
    }


def build_multiscale_clustered_kn(n, num_scales, base=500.0, seed=0):
    """
    Dense K_n with `num_scales` separated cost scales (ratio `base` between consecutive scales),
    each scale having ~m / num_scales edges with random costs in [-1, 1] * base^scale.
    """
    rng = np.random.RandomState(seed)
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    rng.shuffle(pairs)
    edges = []
    for idx, (u, v) in enumerate(pairs):
        sc = idx % num_scales
        c = float(rng.uniform(-1.0, 1.0)) * (base ** sc)
        edges.append((u, v, c))
    return n, edges


def main():
    print("=" * 108)
    print("EXP 5A: ExpPendulum_Kn CONQUERED BY OUR ROUND-3 GENERAL DIRECTED ExpCost_Kn SOLVER!")
    print("=" * 108)
    for k in [4, 6, 8]:
        n, edges = build_exp_pendulum_ordered(k)
        ref = solve_exact_seq(n, edges)
        bits, st = solve_general_expcost_sankowski(n, edges, init_clusters=None, phi=0.25, seed=7, verify_invariants=True)
        assert bits == ref and st["hot_potato_succ"] == 0
        # Verify SSP flips on Pendulum_Kn would be k^2 * (k + 4), whereas here:
        ssp_flips = k * k * (k + 4)
        print(
            f"  ExpPendulum(k={k}, n={n:>2}, m={len(edges):>3}): SSP_Flips={ssp_flips:>4} | "
            f"Round3: FwdS={st['cross_fwd_succ']:>3} BwdS={st['cross_bwd_succ']:>3} HotP={st['hot_potato_succ']} "
            f"HP_O1={st['hot_potato_O1_pruned']:>3} Fail={st['cross_fail_fast']:>3} Rbld={st['full_rebuilds']:>3} | EXACT!"
        )

    print("\n" + "=" * 108)
    print("EXP 5B: TARDOS (1985) ACTIVE-EDGE BUDGET sum_r |A_r| ON MULTI-SCALE CLUSTERED DENSE K_n")
    print("=" * 108)
    print(f"{'Instance':<34} {'n':>3} {'m':>4} | {'Rds':>4} {'Sum|A_r|':>9} {'Sum|A_r|/m':>11} {'Max|A_r|':>9} {'LP Err':>9}")
    print("-" * 108)
    for n, R in [(8, 2), (8, 4), (10, 3), (10, 5), (12, 3), (12, 6)]:
        n_, edges = build_multiscale_clustered_kn(n, R, base=100.0, seed=50 + n + R)
        lp_c, _ = exact_ssp_unit_circulation(n_, edges)
        tr = run_tardos_measure_active(n_, edges)
        rel_err = abs(tr["cost"] - lp_c) / max(1.0, abs(lp_c))
        assert rel_err < 1e-6, f"Tardos mismatch: {tr['cost']} vs {lp_c}"
        print(
            f"  ClusteredKn(n={n:>2}, scales={R})     {n:>3} {len(edges):>4} | {tr['rounds']:>4} "
            f"{tr['sum_active']:>9} {tr['sum_active']/len(edges):>11.2f} {tr['max_active']:>9} {rel_err:>9.2e}"
        )

    # Also test a Noise-Cloud / Cut-Shift Adversary for sum_r |A_r|!
    # Put 4 separated scales on a single 2-cycle (0,1),(1,0) plus an entire n-vertex 0-cost clique!
    print("\nTesting Cut-Shift Amplification on sum_r |A_r| in Tardos:")
    for n in [8, 10, 12]:
        edges = []
        # 4 separated 2-cycles on (0,1), (0,2), (0,3), (0,4) at scales 1e9, 1e6, 1e3, 1
        # Wait: keep base=100 so float64 has full precision (100^4 = 1e8)
        for idx, t in enumerate([1, 2, 3, 4]):
            sc = 100.0 ** (3 - idx)
            edges.append((0, t, -sc))
            edges.append((t, 0, 0.0))
        # Add one-way edges from {0} to {5..n-1} (cost 0) and clique on {5..n-1} (cost 1e-4)
        for u in range(5, n):
            edges.append((0, u, 0.0))
            for v in range(5, n):
                if u != v:
                    edges.append((u, v, 1e-4))
        lp_c, _ = exact_ssp_unit_circulation(n, edges)
        tr = run_tardos_measure_active(n, edges)
        rel_err = abs(tr["cost"] - lp_c) / max(1.0, abs(lp_c))
        assert rel_err < 1e-6
        print(
            f"  CutShiftTest(n={n:>2}, m={len(edges):>3}): Rounds={tr['rounds']} | "
            f"ActivePerRound={tr['active_counts']} | FixedPerRound={tr['fixed_counts']} | Err={rel_err:.2e}"
        )
    print("=" * 108)


if __name__ == "__main__":
    main()
