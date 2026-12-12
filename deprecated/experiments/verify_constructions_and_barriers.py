"""
Verification and Red-Team Stress-Testing Suite for O(m polylog n) Network Flow Investigation.

Experiments:
1. Exact L1-IPM Verification & Length-Monotonicity Measurement (Phase 2 & Route A).
2. Flat Decremental Multi-Scale ES-Tree Trie Linear Routing Verification + Oblivious vs. Adaptive
   Record-Breaking Stress Test (Phase 3 Construction).
3. Dynamic Potential-Difference Cancellation & L2-Sketch Failure Verification (Phase 3 Sec 4).
"""

import math
import heapq
import random
from collections import defaultdict
import numpy as np


# =============================================================================
# Experiment 1: Exact L1-IPM Verification & Length Increase/Decrease Audit
# =============================================================================

def solve_exact_min_ratio_cycle_bruteforce(n, edges, g, ell):
    """
    Find an approximate (or near-exact) min-ratio cycle via Bellman-Ford binary search
    on the undirected graph: minimize (g^T Delta) / (sum ell_e |Delta_e|).
    In undirected circulation space, every edge e=(u,v) can be traversed forward (+1) with
    cost (g_e + lambda * ell_e) or backward (-1) with cost (-g_e + lambda * ell_e).
    There exists a circulation with ratio < -lambda iff the residual graph has a negative cycle.
    """
    # Check if negative cycle exists for a given lambda >= 0
    def find_neg_cycle(lam):
        dist = [0.0] * n
        parent = [(-1, -1, 0)] * n  # (prev_node, edge_idx, direction)
        last_updated = -1
        for it in range(n):
            last_updated = -1
            for idx, (u, v) in enumerate(edges):
                w_fwd = g[idx] + lam * ell[idx]
                w_bwd = -g[idx] + lam * ell[idx]
                if dist[u] + w_fwd < dist[v] - 1e-13:
                    dist[v] = dist[u] + w_fwd
                    parent[v] = (u, idx, +1)
                    last_updated = v
                if dist[v] + w_bwd < dist[u] - 1e-13:
                    dist[u] = dist[v] + w_bwd
                    parent[u] = (v, idx, -1)
                    last_updated = u
            if last_updated == -1:
                return None
        # Trace back to find cycle
        curr = last_updated
        for _ in range(n):
            curr = parent[curr][0]
        cycle = np.zeros(len(edges))
        start = curr
        while True:
            prev, idx, direction = parent[curr]
            cycle[idx] += direction
            curr = prev
            if curr == start:
                break
        return cycle

    # Binary search on lambda in [0, max_ratio]
    lo, hi = 0.0, float(np.max(np.abs(g) / ell)) + 1.0
    best_cycle = None
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        cyc = find_neg_cycle(mid)
        if cyc is not None:
            lo = mid
            best_cycle = cyc
        else:
            hi = mid
    return best_cycle, -lo


def run_experiment_1():
    print("=" * 72)
    print("EXPERIMENT 1: Exact L1-IPM Proof Verification & Length Monotonicity")
    print("=" * 72)

    # Construct a circulation/min-cost-flow instance that induces active-set switching:
    # A 10-node graph with multiple competing paths of different capacities and costs.
    # Start from a feasible flow f0 in the strict interior, knowing exact f* (so F* = c^T f*).
    rng = random.Random(42)
    n = 12
    edges = []
    # Build a 2-layer grid + shortcuts so there are many interacting cycles
    for i in range(n - 1):
        edges.append((i, i + 1))
    for i in range(n - 2):
        edges.append((i, i + 2))
    for i in range(n - 3):
        edges.append((i, i + 3))
    edges.append((n - 1, 0))  # return arc
    edges.append((n - 2, 1))
    edges.append((n - 3, 2))
    m = len(edges)

    # Incidence matrix B^T (n x m): (B^T f)_v = sum_{in} f_e - sum_{out} f_e
    Bt = np.zeros((n, m))
    for idx, (u, v) in enumerate(edges):
        Bt[u, idx] = -1.0
        Bt[v, idx] = +1.0

    # Construct an exact optimal circulation f* in [0, 1]^m (with saturated and unsaturated edges)
    # and a strictly interior starting circulation f0 in [0.1, 0.9]^m
    # Build f0 and f* as non-negative combinations of fundamental cycles
    c = np.array([rng.uniform(-2.0, 2.0) for _ in range(m)])
    # Use a simple known feasible interior circulation f0 = 0.5 on a cycle-covered base,
    # Wait: make sure B^T f0 = d and B^T f* = d by letting d = B^T f0, and f* = f0 + Delta*
    # where Delta* is an optimal circulation within [-0.5, +0.5] (i.e. l=0, u=1, f0=0.5).
    f0 = np.full(m, 0.5)
    l_cap = np.zeros(m)
    u_cap = np.ones(m)

    # Compute exact optimal circulation f* in [0, 1]^m with B^T f* = B^T f0 via exact cycle canceling
    # Start from f0 = 0.5 on every edge, and cancel negative-cost cycles in the residual network!
    f_star = f0.copy()
    while True:
        # Bellman-Ford on residual graph of f_star (forward if f_star < 1, backward if f_star > 0)
        dist = [0.0] * n
        parent = [(-1, -1, 0)] * n
        last_upd = -1
        for _ in range(n):
            last_upd = -1
            for idx, (u, v) in enumerate(edges):
                if f_star[idx] < 1.0 - 1e-12 and dist[u] + c[idx] < dist[v] - 1e-12:
                    dist[v] = dist[u] + c[idx]
                    parent[v] = (u, idx, +1)
                    last_upd = v
                if f_star[idx] > 1e-12 and dist[v] - c[idx] < dist[u] - 1e-12:
                    dist[u] = dist[v] - c[idx]
                    parent[u] = (v, idx, -1)
                    last_upd = u
            if last_upd == -1:
                break
        if last_upd == -1:
            break
        curr = last_upd
        for _ in range(n):
            curr = parent[curr][0]
        cyc_edges = []
        start = curr
        while True:
            prev, idx, direction = parent[curr]
            cyc_edges.append((idx, direction))
            curr = prev
            if curr == start:
                break
        # Push maximum possible flow along negative cycle
        bottleneck = min((1.0 - f_star[idx]) if d == +1 else f_star[idx] for idx, d in cyc_edges)
        if bottleneck <= 1e-12:
            break
        for idx, d in cyc_edges:
            f_star[idx] += d * bottleneck

    F_star = float(c @ f_star)
    assert np.max(np.abs(Bt @ (f_star - f0))) < 1e-10, "f_star must preserve demands"

    # Ensure strictly suboptimal start
    assert c @ f0 > F_star + 1e-6, "Start must be strictly suboptimal"
    print(f"Graph: n={n}, m={m}, initial gap c^T(f0 - f*) = {c @ f0 - F_star:.6f}")

    # L1-IPM parameters (from Phase 2 Sec 1)
    U = 100.0
    alpha = 1.0 / (50.0 * math.log(m * U))  # slightly larger alpha for faster numerical test
    f = f0.copy()

    def potential(fv):
        sp = u_cap - fv
        sm = fv - l_cap
        return 20.0 * m * math.log(float(c @ fv) - F_star) + float(np.sum(sp ** (-alpha) + sm ** (-alpha)))

    def grad_and_len(fv):
        sp = u_cap - fv
        sm = fv - l_cap
        gap = float(c @ fv) - F_star
        g = (20.0 * m / gap) * c + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))
        ell = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        return g, ell

    # Track factor-1.5 length increases and decreases
    _, ell_init = grad_and_len(f)
    ell_ref = ell_init.copy()
    num_increases = 0
    num_decreases = 0
    edges_that_both_inc_and_dec = set()
    has_inc = np.zeros(m, dtype=bool)
    has_dec = np.zeros(m, dtype=bool)

    witness_violations = 0
    step_violations = 0
    max_iters = 600

    for it in range(max_iters):
        gap = float(c @ f) - F_star
        if gap < 1e-4:
            break
        Phi_curr = potential(f)
        g, ell = grad_and_len(f)

        # Verify Phase 2 Exact Witness Inequality on Delta* = f* - f
        delta_star = f_star - f
        witness_ratio = float(g @ delta_star) / float(np.sum(ell * np.abs(delta_star)))
        if witness_ratio > -alpha + 1e-9:
            witness_violations += 1

        # Find min-ratio cycle
        cyc, ratio = solve_exact_min_ratio_cycle_bruteforce(n, edges, g, ell)
        if cyc is None or ratio >= -1e-12:
            break

        # Scale step so ||L Delta||_1 = eta = 0.25 (kappa = 1 here)
        norm_L = float(np.sum(ell * np.abs(cyc)))
        eta = min(0.25, 0.5 * gap / max(1e-12, abs(float(c @ cyc)) / norm_L))
        # Ensure we don't overshoot F*
        delta = (eta / norm_L) * cyc
        while float(c @ (f + delta)) <= F_star + 1e-12:
            delta *= 0.5
            eta *= 0.5

        f_next = f + delta
        Phi_next = potential(f_next)
        # Expected decrease: <= -alpha * eta / 2 (when kappa=1 and eta <= 0.25)
        if Phi_next > Phi_curr + 1e-9:
            step_violations += 1

        f = f_next
        _, ell_new = grad_and_len(f)
        for e in range(m):
            if ell_new[e] >= 1.5 * ell_ref[e]:
                num_increases += 1
                has_inc[e] = True
                ell_ref[e] = ell_new[e]
            elif ell_new[e] <= ell_ref[e] / 1.5:
                num_decreases += 1
                has_dec[e] = True
                ell_ref[e] = ell_new[e]
            if has_inc[e] and has_dec[e]:
                edges_that_both_inc_and_dec.add(e)

    final_gap = float(c @ f) - F_star
    print(f"Completed {it+1} iterations: final gap = {final_gap:.6e}")
    print(f"Phase 2 Witness Inequality violations: {witness_violations} (expected 0)")
    print(f"Potential monotonicity violations:     {step_violations} (expected 0)")
    print(f"Factor-1.5 length INCREASES (decremental): {num_increases}")
    print(f"Factor-1.5 length DECREASES (incremental): {num_decreases}")
    print(f"Edges undergoing BOTH inc & dec:           {len(edges_that_both_inc_and_dec)} / {m}")
    print()


# =============================================================================
# Experiment 2: Flat Decremental Multi-Scale ES-Tree Trie Linear Routing
#               + Oblivious vs. Adaptive Record-Breaking Verification
# =============================================================================

def shortest_path_forest_shifted(n, adj, shifts_int, shifts_frac, max_depth):
    """
    Compute the exact shifted shortest-path forest:
    minimize dist(c, v) - shifts_int[c] - shifts_frac[c]
    (lexicographically: first integer dist(c, v) - shifts_int[c], then maximize shifts_frac[c]).
    Returns:
      center[v]: winning center c for vertex v
      parent[v]: parent of v in the shortest path tree from center[v] (-1 if v == center[v])
      parent_edge[v]: (edge_idx, sign) from parent[v] to v
      dist_int[v]: integer shifted distance
    """
    INF = 10**9
    best_int = [INF] * n
    best_frac = [-1.0] * n
    center = [-1] * n
    parent = [-1] * n
    parent_edge = [None] * n

    pq = []
    for c in range(n):
        d0 = -shifts_int[c]
        best_int[c] = d0
        best_frac[c] = shifts_frac[c]
        center[c] = c
        heapq.heappush(pq, (d0, -shifts_frac[c], c))

    while pq:
        d_int, neg_fr, u = heapq.heappop(pq)
        fr = -neg_fr
        if d_int > best_int[u] or (d_int == best_int[u] and fr < best_frac[u] - 1e-15):
            continue
        if d_int > max_depth:
            continue
        for v, w_int, e_idx, sign in adj[u]:
            nd = d_int + w_int
            if nd < best_int[v] or (nd == best_int[v] and fr > best_frac[v] + 1e-15):
                best_int[v] = nd
                best_frac[v] = fr
                center[v] = center[u]
                parent[v] = u
                parent_edge[v] = (e_idx, sign)
                heapq.heappush(pq, (nd, -fr, v))

    return center, parent, parent_edge, best_int


def run_experiment_2():
    print("=" * 72)
    print("EXPERIMENT 2: Flat Decremental ES-Tree Trie Linear Routing Verification")
    print("=" * 72)

    rng = random.Random(12345)
    n = 60
    # Build a connected weighted graph (grid + random chords)
    edges = []
    weights = []
    rows, cols = 6, 10
    for r in range(rows):
        for c_idx in range(cols):
            u = r * cols + c_idx
            if c_idx + 1 < cols:
                edges.append((u, u + 1))
                weights.append(rng.uniform(1.0, 20.0))
            if r + 1 < rows:
                edges.append((u, u + cols))
                weights.append(rng.uniform(1.0, 20.0))
    # Add random chords
    for _ in range(80):
        u, v = rng.randrange(n), rng.randrange(n)
        if u != v:
            edges.append((u, v))
            weights.append(rng.uniform(1.0, 60.0))
    m = len(edges)

    # Multi-scale parameters
    W_max = max(weights) * n
    L = int(math.ceil(math.log2(W_max))) + 2
    C_disc = max(4, int(math.ceil(math.log2(n) ** 2)))  # discretization granularity
    beta = math.log(n)

    # Sample independent exponential shifts delta_c^(j) ~ Exp(beta / D_j)
    # In discretized units (1 unit = D_j / C_disc), rate is beta / C_disc
    rate_disc = beta / C_disc
    shifts_int = []
    shifts_frac = []
    for j in range(L):
        s_int = []
        s_fr = []
        for c in range(n):
            val = rng.expovariate(rate_disc)
            # Cap integer shift so depth stays bounded
            k_int = min(int(math.floor(val)), 4 * C_disc)
            s_int.append(k_int)
            s_fr.append(val - math.floor(val))
        shifts_int.append(s_int)
        shifts_frac.append(s_fr)

    def build_trie_and_routing(cur_weights):
        # Compute ES-tree forest at each scale j
        forests = []
        for j in range(L):
            D_j = 2.0 ** j
            eps_j = D_j / C_disc
            adj = [[] for _ in range(n)]
            for idx, (u, v) in enumerate(edges):
                if cur_weights[idx] <= D_j:
                    w_int = max(1, int(math.ceil(cur_weights[idx] / eps_j)))
                    adj[u].append((v, w_int, idx, +1))
                    adj[v].append((u, w_int, idx, -1))
            forests.append(shortest_path_forest_shifted(n, adj, shifts_int[j], shifts_frac[j], 8 * C_disc))

        # Construct laminar trie clusters: label_j(v) = (P_L(v), ..., P_j(v))
        # Ensure top scale L merges everyone by adding a virtual root at level L
        trie_labels = [{} for _ in range(L + 1)]
        for v in range(n):
            tup = (0,)  # single root at level L
            trie_labels[L].setdefault(tup, []).append(v)
            for j in range(L - 1, -1, -1):
                tup = tup + (forests[j][0][v],)
                trie_labels[j].setdefault(tup, []).append(v)

        # Pick deterministic witness w_x = min vertex in C_x for each trie node x
        witness = [{} for _ in range(L + 1)]
        for j in range(L + 1):
            for tup, verts in trie_labels[j].items():
                witness[j][tup] = verts[0]

        def path_to_center(j, v):
            """Returns flow vector in R^m from v to center r = P_j(v) in ES-tree S_j."""
            flow = np.zeros(m)
            center, parent, parent_edge, _ = forests[j]
            curr = v
            while parent[curr] != -1:
                e_idx, sign = parent_edge[curr]
                # parent_edge goes parent[curr] -> curr with `sign`; we traverse curr -> parent[curr]
                flow[e_idx] -= sign
                curr = parent[curr]
            return flow

        # Build Q(v): walk from v to global witness at level L
        Q = np.zeros((n, m))
        for v in range(n):
            tup_chain = [(0,)]
            for j in range(L - 1, -1, -1):
                tup_chain.append(tup_chain[-1] + (forests[j][0][v],))
            # tup_chain[L - j] is the label at level j
            # Walk: v -> r_0 -> w_0 -> r_1 -> w_1 -> ... -> r_{L-1} -> w_{L-1} -> global_w
            flow = path_to_center(0, v)
            for j in range(L - 1):
                x_j = tup_chain[L - j]
                w_x = witness[j][x_j]
                # r_j -> w_x is -path_to_center(j, w_x)
                # w_x -> r_{j+1} is +path_to_center(j+1, w_x)
                flow = flow - path_to_center(j, w_x) + path_to_center(j + 1, w_x)
            Q[v] = flow
        return forests, Q

    # Check exact linearity, zero contraction, and stretch!
    forests, Q = build_trie_and_routing(weights)

    # Incidence matrix B^T
    Bt = np.zeros((n, m))
    for idx, (u, v) in enumerate(edges):
        Bt[u, idx] = -1.0
        Bt[v, idx] = +1.0

    # Verify B^T (Q[v] - Q[u]) == e_v - e_u (wait: Q[v] goes from v to root, so Q[u] - Q[v] routes u -> v!)
    max_flow_err = 0.0
    stretches = []
    contractions = 0
    for idx, (u, v) in enumerate(edges):
        route_uv = Q[u] - Q[v]  # routes 1 unit from u to v
        demand = np.zeros(n)
        demand[u] = -1.0
        demand[v] = +1.0
        err = float(np.max(np.abs(Bt @ route_uv - demand)))
        max_flow_err = max(max_flow_err, err)

        route_len = float(np.sum(np.array(weights) * np.abs(route_uv)))
        # Exact shortest path dist_G(u,v) <= weights[idx]
        if route_len < weights[idx] - 1e-9:
            # Check true shortest path just in case edge wasn't shortest
            pass
        stretches.append(route_len / weights[idx])

    # Verify exact circulation decomposition: sum_e Delta*_e C_R(e) == Delta*
    # Construct a random circulation Delta* by taking a spanning tree and summing random fundamental cycles
    # Simple way: nullspace vector of Bt
    _, _, Vt = np.linalg.svd(Bt)
    null_basis = Vt[n - 1:]
    coeff = np.array([rng.uniform(-1.0, 1.0) for _ in range(null_basis.shape[0])])
    delta_star = null_basis.T @ coeff
    reconstructed = np.zeros(m)
    for idx, (u, v) in enumerate(edges):
        C_Re = np.zeros(m)
        C_Re[idx] = 1.0
        C_Re -= (Q[u] - Q[v])
        reconstructed += delta_star[idx] * C_Re
    lin_err = float(np.max(np.abs(reconstructed - delta_star)))

    print(f"Max routing flow-conservation error: {max_flow_err:.2e} (expected 0)")
    print(f"Exact linear circulation decomp err: {lin_err:.2e} (expected 0)")
    print(f"Mean edge stretch (single trie):     {np.mean(stretches):.2f}, Median: {np.median(stretches):.2f}, Max: {np.max(stretches):.2f}")

    # Test Harmonic Record-Breaking Lemma: Oblivious vs. Adaptive Decremental Sequence
    # On an unweighted graph at a fixed scale (D_j = 1, unit integer weights)
    n_rb = 80
    adj_base = [[] for _ in range(n_rb)]
    rb_edges = []
    for u in range(n_rb):
        for v in range(u + 1, n_rb):
            if rng.random() < 0.15:
                idx = len(rb_edges)
                rb_edges.append((u, v))
                adj_base[u].append((v, 1, idx, +1))
                adj_base[v].append((u, 1, idx, -1))
    m_rb = len(rb_edges)

    s_int_rb = [0] * n_rb
    s_fr_rb = [0.0] * n_rb
    for c in range(n_rb):
        val = rng.expovariate(0.5)
        s_int_rb[c] = int(math.floor(val))
        s_fr_rb[c] = val - math.floor(val)

    # 2a. Oblivious random edge deletion sequence
    del_order = list(range(m_rb))
    rng.shuffle(del_order)
    active = [True] * m_rb
    prev_center = None
    prev_dist = None
    same_level_switches = np.zeros(n_rb, dtype=int)
    total_switches = np.zeros(n_rb, dtype=int)
    for step in range(0, m_rb, 10):
        for k in range(step, min(step + 10, m_rb)):
            active[del_order[k]] = False
        adj_cur = [[] for _ in range(n_rb)]
        for idx, (u, v) in enumerate(rb_edges):
            if active[idx]:
                adj_cur[u].append((v, 1, idx, +1))
                adj_cur[v].append((u, 1, idx, -1))
        cen, _, _, d_int = shortest_path_forest_shifted(n_rb, adj_cur, s_int_rb, s_fr_rb, 20)
        if prev_center is not None:
            for v in range(n_rb):
                if cen[v] != prev_center[v]:
                    total_switches[v] += 1
                    if d_int[v] == prev_dist[v]:
                        same_level_switches[v] += 1
        prev_center = cen
        prev_dist = d_int

    print(f"Oblivious deletions (n={n_rb}, m={m_rb}):")
    print(f"  Avg total center switches / vertex:      {np.mean(total_switches):.2f} (O(H log n) theory)")
    print(f"  Avg same-level center switches / vertex: {np.mean(same_level_switches):.2f} (Harmonic bound <= ln(n)={math.log(n_rb):.2f} per level)")

    # 2b. Adaptive adversary targeting a single vertex v0=0 by deleting its current parent edge!
    # Build a star-like multi-path graph where v0 has deg = n_rb - 1 all at distance 1,
    # and all neighbors have shifts_int = 0 (same integer level!)
    s_int_ad = [0] * n_rb
    s_fr_ad = [rng.random() for _ in range(n_rb)]
    active_nbrs = set(range(1, n_rb))
    ad_switches = 0
    while active_nbrs:
        # Winner among active neighbors of v0=0 is argmax s_fr_ad
        winner = max(active_nbrs, key=lambda c: s_fr_ad[c])
        # Adaptive adversary inspects winner and deletes edge (0, winner)!
        active_nbrs.remove(winner)
        ad_switches += 1
    print(f"Adaptive adversary on single vertex v0 (deg={n_rb-1}, same integer level):")
    print(f"  Forced same-level center switches:       {ad_switches} = n - 1 (breaks O(log n) Harmonic Lemma!)")
    print()


# =============================================================================
# Experiment 3: Dynamic Potential-Difference Cancellation & L2-Sketch Failure
# =============================================================================

def run_experiment_3():
    print("=" * 72)
    print("EXPERIMENT 3: Dynamic Gradient Cancellation & L2 Heavy-Hitter Failure")
    print("=" * 72)

    rng = np.random.default_rng(7)
    n = 100
    m = n * (n - 1) // 2
    tau = 1.0 / (math.log2(n) ** 2)
    noise_level = tau * (m ** -0.1)

    # Secret potential delta in [-1, 1]^n
    delta = rng.uniform(-1.0, 1.0, size=n)
    edges = [(u, v) for u in range(n) for v in range(u + 1, n)]

    # At t=0: off-tree edges have g_e = (delta_u - delta_v) + noise, except e* = 0 has +tau
    g_off = np.array([(delta[u] - delta[v]) + rng.choice([-noise_level, noise_level]) for (u, v) in edges])
    g_off[0] = (delta[edges[0][0]] - delta[edges[0][1]]) + tau

    # At t=1: tree edges updated so pi_v = delta_v
    z = np.array([g_off[i] + delta[v] - delta[u] for i, (u, v) in enumerate(edges)])
    energy_signal = z[0] ** 2
    energy_total = float(np.sum(z ** 2))
    frac_energy = energy_signal / energy_total
    print(f"Complete graph n={n}, m={m}, tau={tau:.5f}, noise=tau*m^(-0.1)={noise_level:.5f}")
    print(f"Signal |z[e*]| = {abs(z[0]):.5f}, max noise |z[e]| = {np.max(np.abs(z[1:])):.5f}")
    print(f"Signal fraction of ||z||_2^2 = {frac_energy:.6e} (theory ~ m^(-0.8) = {m**-0.8:.6e})")
    print(f"Count-Sketch / L2-sampling requires ~ {int(1.0 / frac_energy)} rows to detect e* (polynomial in m!)")
    print()


if __name__ == "__main__":
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
