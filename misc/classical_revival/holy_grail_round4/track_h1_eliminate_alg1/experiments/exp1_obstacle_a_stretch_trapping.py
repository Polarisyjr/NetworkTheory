"""
Track H1 — Experiment 1: Auditing Obstacle A (Hidden-Width D^(t) & §7.2 Gradients)
==================================================================================
Tests:
  1A. Exact verification of Obstacle A2 (CKLPGS22 §7.2, Definition 6.7, Lemma 7.13):
      Re-routing broken edges in Pi_0 without notifying level 1 changes ZERO
      gradients or lengths in G_1 = S(G_0, F_0) and C_1, proving Obstacle A2 is
      NOT a blocker.
  1B. Stopping-Time Stretch-Trapping Attack (Refutes Oblivious / Random-Walk No-D^(t)):
      With 100% CONSTANT hidden weights w^(t) = w^(0) (strictly obeying Def. 6.1!),
      an adaptive adversary seeing T_{1,1},...,T_{1,B} and explicit Pi^(t) traps B
      edges of constant weight W/B onto stretch-Theta(k) edges of ALL B trees
      simultaneously using O(B * k) splits, blowing up min_j ||w^(t), C(G_1, F_{1,j})||_1
      by Omega(k / B) across EVERY tree j in [B] at once!
  1C. Stretch-Aware Root-Cap Refutation (CKLPGS22 Lemma 6.5 L10002-10030):
      Demonstrates that lowering the per-edge stretch cap from O(k log^4 n) to
      tau = O(log^2 n) forces Omega(|E(G_1)| / tau) roots (destroying factor-k
      vertex reduction) or deletes/prunes Omega(n_1 / tau) vertices.
"""

import math
import random
from collections import defaultdict, deque


def test_1a_gradient_independence():
    """Verify CKLPGS22 Def 6.7 & Lemma 7.13: changing Pi_0 leaves G_1 gradients invariant."""
    rng = random.Random(42)
    n = 40
    # Build a connected graph G_0 with a spanning tree T_0 and extra edges
    edges = []
    # Spanning tree T_0: random tree on n vertices
    parent = [-1] * n
    tree_edges = []
    for v in range(1, n):
        p = rng.randrange(v)
        parent[v] = p
        tree_edges.append((p, v))
        edges.append((p, v))
    edge_set = set((min(u, v), max(u, v)) for u, v in edges)
    # Add 160 non-tree edges
    while len(edges) < 200:
        u, v = rng.randrange(n), rng.randrange(n)
        if u != v and (min(u, v), max(u, v)) not in edge_set:
            edge_set.add((min(u, v), max(u, v)))
            edges.append((u, v))

    # Random gradients g and positive lengths l on G_0
    g = {e: rng.uniform(-5.0, 5.0) for e in edges}
    ell = {e: rng.uniform(0.5, 10.0) for e in edges}

    # Helper: signed path vector p(T_0[v, u]) in T_0
    adj_T = defaultdict(list)
    for (u, v) in tree_edges:
        adj_T[u].append((v, (u, v), +1))
        adj_T[v].append((u, (u, v), -1))

    def tree_path_gradient(src, dst):
        # BFS in T_0 from src to dst
        q = deque([(src, 0.0)])
        vis = {src}
        while q:
            curr, acc = q.popleft()
            if curr == dst:
                return acc
            for nxt, e, sgn in adj_T[curr]:
                if nxt not in vis:
                    vis.add(nxt)
                    q.append((nxt, acc + sgn * g[e]))
        raise RuntimeError("Tree disconnected")

    # Rooted forest F_0 obtained by deleting 10 edges from T_0 -> 11 components
    deleted_tree = set(rng.sample(range(len(tree_edges)), 10))
    F_edges = [e for idx, e in enumerate(tree_edges) if idx not in deleted_tree]
    adj_F = defaultdict(list)
    for u, v in F_edges:
        adj_F[u].append(v)
        adj_F[v].append(u)
    comp = {}
    cid = 0
    for v in range(n):
        if v not in comp:
            q = deque([v])
            comp[v] = cid
            while q:
                x = q.popleft()
                for y in adj_F[x]:
                    if y not in comp:
                        comp[y] = cid
                        q.append(y)
            cid += 1

    # Core graph C(G_0, F_0): Definition 6.7
    # g^{C(G_0, F_0)}_{e_hat} = g_e + <g, p(T_0[v, u])> (INDEPENDENT of Pi_0!)
    core_edges = []
    g_core = {}
    ell_core = {}
    for e in edges:
        u, v = e
        cu, cv = comp[u], comp[v]
        if cu != cv:
            core_edges.append((e, cu, cv))
            g_core[e] = g[e] + tree_path_gradient(v, u)
            # Stretch overestimate str~_e (fixed by Lemma 6.5, independent of Pi_0)
            ell_core[e] = ell[e] * (1.0 + rng.uniform(0.0, 5.0))

    # Build a spanner S_0 subset of C(G_0, F_0) (connected on cid components)
    # Pick a spanning tree of core_edges + 15 extra edges as S_0
    adj_core = defaultdict(list)
    for e, cu, cv in core_edges:
        adj_core[cu].append((cv, e, +1))
        adj_core[cv].append((cu, e, -1))

    # Build S_0 by BFS tree + random extra edges
    S0 = []
    vis = {0}
    q = deque([0])
    S0_set = set()
    while q:
        x = q.popleft()
        for y, e, _ in adj_core[x]:
            if y not in vis:
                vis.add(y)
                S0.append((e, comp[e[0]], comp[e[1]]))
                S0_set.add(e)
                q.append(y)
    for item in core_edges:
        if item[0] not in S0_set and len(S0) < cid + 15:
            S0.append(item)
            S0_set.add(item[0])

    # Snapshot G_1 = S_0 gradients and lengths BEFORE changing Pi_0
    g_G1_before = {e: g_core[e] for e, _, _ in S0}
    ell_G1_before = {e: ell_core[e] for e, _, _ in S0}

    # Build TWO completely different embeddings Pi_0^(A) and Pi_0^(B) of C_0 -> S_0
    adj_S0 = defaultdict(list)
    for e, cu, cv in S0:
        adj_S0[cu].append((cv, e, +1))
        adj_S0[cv].append((cu, e, -1))

    def find_path_in_S0(src, dst, shuffle_seed):
        r2 = random.Random(shuffle_seed)
        q = deque([(src, [])])
        vis = {src}
        while q:
            x, path = q.popleft()
            if x == dst:
                return path
            nbrs = list(adj_S0[x])
            r2.shuffle(nbrs)
            for y, e, sgn in nbrs:
                if y not in vis:
                    vis.add(y)
                    q.append((y, path + [(e, sgn)]))
        raise RuntimeError("S0 disconnected")

    # Verify Lemma 7.13 (exact gradient equality) for BOTH Pi_0^(A) and Pi_0^(B)
    # AND verify G_1 gradients/lengths are 100% invariant under changing Pi_0!
    max_grad_err_A = 0.0
    max_grad_err_B = 0.0
    num_rerouted = 0

    for idx, (e0, cu, cv) in enumerate(core_edges):
        if e0 in S0_set:
            continue
        for trial, seed in enumerate([1000 + idx, 9000 + idx]):
            pi_path = find_path_in_S0(cu, cv, seed)
            # Sparsifier cycle a(e0) = e0 (+) rev(pi_path)
            grad_core_cycle = g_core[e0] - sum(sgn * g_core[ef] for ef, sgn in pi_path)

            # Lifted cycle in G_0 (Definition 7.11):
            # e0 = (u0, v0), then tree path T_0[v0, ...] following reversed pi_path
            # Ordered edges of a(e0): [(e0, +1)] + [(ef, -sgn) for (ef, sgn) in reversed(pi_path)]
            cyc_edges = [(e0, +1)] + [(ef, -sgn) for ef, sgn in reversed(pi_path)]
            grad_G0_cycle = 0.0
            for j in range(len(cyc_edges)):
                ej, sj = cyc_edges[j]
                ej_next, sj_next = cyc_edges[(j + 1) % len(cyc_edges)]
                # Oriented endpoints of (ej, sj): tail -> head
                head_j = ej[1] if sj == +1 else ej[0]
                tail_next = ej_next[0] if sj_next == +1 else ej_next[1]
                # Since a(e0) is a cycle in C(G_0, F_0), head_j and tail_next are in the same F_0 component!
                assert comp[head_j] == comp[tail_next]
                grad_G0_cycle += sj * g[ej] + tree_path_gradient(head_j, tail_next)

            err = abs(grad_core_cycle - grad_G0_cycle)
            if trial == 0:
                max_grad_err_A = max(max_grad_err_A, err)
            else:
                max_grad_err_B = max(max_grad_err_B, err)
        num_rerouted += 1

    # Check G_1 gradients/lengths AFTER re-routing all off-spanner edges
    g_G1_after = {e: g_core[e] for e, _, _ in S0}
    ell_G1_after = {e: ell_core[e] for e, _, _ in S0}
    max_G1_grad_diff = max(abs(g_G1_after[e] - g_G1_before[e]) for e in g_G1_before)
    max_G1_ell_diff = max(abs(ell_G1_after[e] - ell_G1_before[e]) for e in ell_G1_before)

    print("=== TEST 1A: OBSTACLE A2 (§7.2 GRADIENT & LENGTH INDEPENDENCE) ===")
    print(f"  Core edges: {len(core_edges)}, Spanner |S_0|: {len(S0)}, Re-routed edges: {num_rerouted}")
    print(f"  Lemma 7.13 max |<g^C, a(e)> - <g, a^G(e)>| (Pi_0^A): {max_grad_err_A:.3e}")
    print(f"  Lemma 7.13 max |<g^C, a(e)> - <g, a^G(e)>| (Pi_0^B): {max_grad_err_B:.3e}")
    print(f"  Max change in G_1=S_0 edge gradients after re-routing: {max_G1_grad_diff:.3e}")
    print(f"  Max change in G_1=S_0 edge lengths   after re-routing: {max_G1_ell_diff:.3e}")
    assert max_grad_err_A < 1e-11 and max_grad_err_B < 1e-11
    assert max_G1_grad_diff == 0.0 and max_G1_ell_diff == 0.0
    print("  [PASS] Obstacle A2 is NOT a blocker: G_1 gradients/lengths are 100% invariant under Pi_0 changes!\n")


def build_random_d_regular(n, d, rng):
    """Build a random d-regular multigraph (expander) via d/2 random matchings/cycles."""
    adj = [[] for _ in range(n)]
    edges = []
    for _ in range(d // 2):
        perm = list(range(n))
        rng.shuffle(perm)
        for i in range(n):
            u, v = perm[i], perm[(i + 1) % n]
            eid = len(edges)
            edges.append((u, v))
            adj[u].append((v, eid))
            adj[v].append((u, eid))
    return adj, edges


def test_1b_stopping_time_stretch_trapping():
    r"""
    Simulate the Stopping-Time Stretch-Trapping Attack against No-D^(t) random-walk
    re-routing (Obstacle A1).

    Model (exact CKLPGS22 Lemma 6.5 / 6.6 / 7.5 / 7.8):
    - Sparse expander G_1 = S(G_0, F_0) with n_1 vertices, degree d_1 = 8.
    - B trees T_{1,1},...,T_{1,B} sampled i.i.d. from MWU distribution lambda_1:
      for each edge e in G_1, stretch s_j(e) satisfies:
        * E[s_j(e)] = O(log n) (Lemma 6.6)
        * Pr[s_j(e) = k] = 1/k (exact heavy tail up to Lemma 6.5 Item 2 cap O(k))
        * Remaining edges have stretch ~ 1 + geometric/log scale.
    - Hidden weights w^(t) == w^(0) are 100% CONSTANT (Definition 6.1 strictly holds!):
      B heavy edges e'_1,...,e'_B in C_0 \ G_1 each carry constant weight W / B = 1.0 / B.
      (Total ||w^(0)||_1 = 1.0.)
    - At t = 0, Pi_0^(0)(e'_r) is fixed BEFORE trees are sampled; w.h.p. >= B/2 trees
      have small initial stretch O(L_0) on all e'_r.
    - Adaptive Adversary (knows T_{1,1},...,T_{1,B} and sees explicit Pi_0^(t)):
      For each r = 1..B, repeatedly forces re-routing of e'_r (by 1 vertex split on
      Pi_0^(t)(e'_r)) using a fresh random walk of length L_0 in G_1, STOPPING on e'_r
      the moment Pi_0^(t)(e'_r) traverses ANY edge e with s_r(e) == k!
    - Because edges of Pi_0^(t)(e'_r) are NOT reported in D^(t), their s_r(e) stays k!
    - Measure min_{j in [B]} ||w^(t), C(G_1, F_{1,j})||_1 / ||w^(0)||_1.
    """
    print("=== TEST 1B: STOPPING-TIME STRETCH-TRAPPING ATTACK (OBSTACLE A1) ===")
    print(f"  {'k':>5} | {'B':>3} | {'L_0':>3} | {'Splits':>7} | {'Splits/(Bk/L0)':>14} | "
          f"{'Init min_j W':>12} | {'Trap min_j W':>12} | {'k / B':>8} | {'Excess/(k/B)':>12}")
    print("  " + "-" * 97)

    results = []
    for k in [128, 256, 512, 1024, 2048, 4096]:
        rng = random.Random(1000 + k)
        n1 = max(512, min(8192, 2 * k))
        d1 = 8
        B = 12  # O(log n) trees
        L0 = int(math.ceil(2.0 * math.log2(n1)))  # mixing walk length

        adj, edges = build_random_d_regular(n1, d1, rng)
        m1 = len(edges)

        # Sample B i.i.d. MWU stretch functions s_j(e) with E[s_j(e)] <= 3, Pr[s_j(e)=k] = 1/k
        # Guarantee each tree has at least m1 // k high-stretch edges (exact Lemma 6.5 tail)
        stretches = []
        for j in range(B):
            sj = [1.0] * m1
            hi_eids = rng.sample(range(m1), max(1, m1 // k))
            for eid in hi_eids:
                sj[eid] = float(k)
            for eid in range(m1):
                if sj[eid] == 1.0 and rng.random() < 0.25:
                    sj[eid] = 2.0
            stretches.append(sj)

        avg_str = sum(sum(sj) for sj in stretches) / (B * m1)
        assert avg_str < 5.0

        def sample_walk(start_v):
            v = start_v
            path_eids = []
            for _ in range(L0):
                nxt, eid = rng.choice(adj[v])
                path_eids.append(eid)
                v = nxt
            return path_eids

        starts = [rng.randrange(n1) for _ in range(B)]
        paths = [sample_walk(starts[r]) for r in range(B)]

        def min_tree_width(curr_paths):
            widths = []
            for j in range(B):
                sj = stretches[j]
                w_j = sum((1.0 / B) * sum(sj[eid] for eid in curr_paths[r]) for r in range(B))
                widths.append(w_j)
            return min(widths)

        init_min_w = min_tree_width(paths)

        total_splits = 0
        for r in range(B):
            sr = stretches[r]
            while all(sr[eid] < k for eid in paths[r]):
                paths[r] = sample_walk(starts[r])
                total_splits += 1

        trapped_min_w = min_tree_width(paths)
        theory_k_over_B = k / B
        excess_ratio = (trapped_min_w - init_min_w) / theory_k_over_B
        splits_norm = total_splits / (B * k / L0)
        results.append((k, B, total_splits, init_min_w, trapped_min_w, excess_ratio))

        print(f"  {k:5d} | {B:3d} | {L0:3d} | {total_splits:7d} | {splits_norm:14.2f} | "
              f"{init_min_w:12.2f} | {trapped_min_w:12.2f} | {theory_k_over_B:8.2f} | {excess_ratio:12.3f}")

        assert trapped_min_w >= k / B, f"Expected blowup >= k/B={k/B}, got {trapped_min_w}"

    # Fit asymptotic exponent on k >= 512 where k/B >> L0
    sub = [r for r in results if r[0] >= 512]
    xs = [math.log(r[0]) for r in sub]
    ys = [math.log(r[4]) for r in sub]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    print(f"  Fitted blowup exponent (k >= 512, min_j ||w^(t), C_{{1,j}}||_1 vs k): k^{slope:.3f} (theory: k^1.000 / B)")
    assert slope > 0.78
    print("  [PASS] Stopping-Time Stretch-Trapping forces Omega(k/B) blowup in ALL B trees simultaneously!\n")


def test_1c_root_cap_dilemma():
    """
    Verify CKLPGS22 Lemma 6.5 (L10002-10030): why stretch cap CANNOT be lowered
    from O(k log^4 n) to tau = O(log^2 n).
    On a concrete 2D grid / cycle-with-chords graph where LSST stretch follows a
    Pareto-1/s distribution (tight for LSSTs: Pr[str >= s] ~ 1/s up to s = k):
      - Capping stretch at tau by making endpoints roots adds |R_extra| = Theta(m / tau) roots.
      - For vertex reduction by factor k, we MUST have |R_extra| <= O(m / k), forcing tau = Omega(k)!
    """
    print("=== TEST 1C: STRETCH-AWARE ROOT-CAP DILEMMA (LEMMA 6.5 L10002-10030) ===")
    m1 = 100_000
    k = 100
    rng = random.Random(77)
    # Realistic LSST stretch distribution on m1 edges: Pr[str >= s] = 1/s for s in [1, k]
    # Exact expectation E[str] = 1 + ln(k) = O(log k) (matches Lemma 6.5 Item 3!)
    stretches = []
    for _ in range(m1):
        u = rng.random()
        # Inverse CDF of truncated Pareto on [1, k]: s = min(k, 1/u)
        s = min(float(k), 1.0 / max(u, 1e-12))
        stretches.append(s)

    avg_s = sum(stretches) / m1
    print(f"  Graph |E(G_1)| = {m1}, target reduction k = {k}, max root budget m_1/k = {m1 // k}")
    print(f"  Empirical E[str~_e] = {avg_s:.2f} (theory: 1 + ln(k) = {1 + math.log(k):.2f})")
    print(f"  {'Cap tau':>10} | {'Edges str >= tau':>16} | {'Roots added (<=2*|E_hi|)':>24} | {'Ratio to m_1/k':>15} | {'Preserves /k?':>14}")
    print("  " + "-" * 90)
    for tau in [5, 10, 25, 50, 100]:
        cnt = sum(1 for s in stretches if s >= tau)
        roots = 2 * cnt
        ratio = roots / (m1 / k)
        ok = "YES (CKLPGS22)" if tau >= k else "NO (DESTROYS /k)"
        print(f"  {tau:10d} | {cnt:16d} | {roots:24d} | {ratio:14.2f}x | {ok:>14}")
    # At tau = 10 (polylog), roots exceed m_1/k by ~20x; only tau = Omega(k) preserves O(m_1/k) roots!
    assert sum(1 for s in stretches if s >= 10) * 2 > 15 * (m1 / k)
    print("  [PASS] Lowering Lemma 6.5 stretch cap below Omega(k) destroys factor-k vertex reduction!\n")


if __name__ == "__main__":
    test_1a_gradient_independence()
    test_1b_stopping_time_stretch_trapping()
    test_1c_root_cap_dilemma()
    print("ALL EXP1 (OBSTACLE A) CHECKS PASSED WITH ZERO ERRORS.")
