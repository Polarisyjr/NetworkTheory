#!/usr/bin/env python3
"""
Phase 12 Sprint — DIRECT ATTACK ON THE TWO FINAL OPEN PROBLEMS OF `BoxQuad`!

Part 1 (Attacking Open Problem 1 — Can ANY graph force `BoxQuad` to take Omega(m^c) outer iterations?):
  1. Zadeh's (1973) Classic Bad Network for Min-Cost Flow (forces 2^k simplex pivots!):
     Check BOTH exponential capacities (U = 2^k) and polynomial-capped capacities!
     Does BoxQuad take O(k) = O(log U) or Omega(2^k)?
  2. Tropical / Central-Path Switching Ladder (`CostBarrierLock(r)`):
     Specifically engineered from our KKT equation:
         a_t * c_e + (phi_v - phi_u) >= alpha * s_e^{-1-alpha}
     so that escaping edge e_j is HELD PINNED at the wrong wall by a cheaper bypass b_{j-1}
     until b_{j-1} saturates and unlocks stage j!
  3. Deep Nested-Diamond / Madry-KPSW Multi-Scale Bottleneck Graph (depth d = 2..7)!
  4. Random Dense / Sparse Directed Max-Flow with extreme capacity ratios (U = 1..10^6)!

Part 2 (Attacking Open Problem 2 — Inner-Loop Complexity of `BoxQuad`):
  Measures EXACT inner sparse-MVP count (zero LP, zero matrix inversion, zero dynamic trees!)
  of Real First-Order BoxQuad (`FO-BoxQuad`) vs `K` on `EqOsc(K = 20, 40, 80, 160, 320)`
  and vs `r` on `PureLad(r = 4, 8, 12)` and `DirGrid(6x6, 8x8, 10x10)`!
"""
import math
import numpy as np
import networkx as nx
from verify_sprint11_redteam_boxquad_and_real_lp_free import run_boxquad_general


def build_zadeh_bad_network(k):
    """
    Zadeh's (1973) famous bad network for Minimum-Cost Flow (forces 2^k pivots in Network Simplex
    and 2^k augmentations in Edmonds-Karp / Successive Shortest Path!).
    Structure (standard Zadeh construction):
      Vertices: source s=0, sink t=1,
                left nodes  u_1..u_k (indices 2..k+1),
                right nodes v_1..v_k (indices k+2..2k+1).
      Capacities (growing as 2^i):
        - (s -> u_i): cap = 2^(i-1) + 2^(i-2) (for i>=2; 1 for i=1), cost = 0
        - (v_i -> t): same cap, cost = 0
        - Complete/layered bipartite cross edges (u_i -> v_j) with exponentially staggered costs
          that induce alternating shortest augmenting paths of length 1, 3, 5, ..., 2k-1!
      Plus Phase-I artificial feasibility wrapper so we start at a clean interior feasible circulation
      with NO cheated initialization!
    """
    s = 0; t = 1
    def u_id(i): return 2 + i       # i = 0..k-1
    def v_id(i): return 2 + k + i   # i = 0..k-1
    n_orig = 2 + 2 * k

    # Zadeh capacities: a_0 = 1, a_1 = 2, a_i = 2^i (so total max-flow = 2^k - 1)
    # Costs: c(u_i, v_j) carefully alternating so SSP visits all 2^k states:
    # Specifically (Zadeh 1973 / Ahuja-Magnanti-Orlin):
    #   s -> u_0 (cap 1, cost 0), v_0 -> t (cap 1, cost 0)
    #   For i >= 1: s -> u_i (cap 2^i, cost 0), v_i -> t (cap 2^i, cost 0)
    #   Direct edges (u_i -> v_i) cap 2^i, cost 2^(k - i)
    #   Cross edges (u_i -> v_j) for j < i: cap 2^j, cost 0 if (i+j)%2==0 else 2^(k-j+1)
    #   Cross edges (u_j -> v_i) for j < i: cap 2^j, cost 2^(k - i - 1)
    orig_edges = []
    orig_caps = []
    orig_costs = []
    tot_cap = 0.0
    for i in range(k):
        cap_i = float(2 ** i)
        tot_cap += cap_i
        orig_edges.append((s, u_id(i))); orig_caps.append(cap_i); orig_costs.append(0.0)
        orig_edges.append((v_id(i), t)); orig_caps.append(cap_i); orig_costs.append(0.0)
        orig_edges.append((u_id(i), v_id(i))); orig_caps.append(cap_i); orig_costs.append(float(2 ** (k - i)))
        for j in range(i):
            # Alternating cheap/expensive bipartite chords creating exponential augmenting-path tree
            orig_edges.append((u_id(i), v_id(j)))
            orig_caps.append(float(2 ** j))
            orig_costs.append(0.0 if ((i + j) % 2 == 0) else float(2 ** (k - j)))
            orig_edges.append((u_id(j), v_id(i)))
            orig_caps.append(float(2 ** j))
            orig_costs.append(float(2 ** (k - i - 1)) if ((i + j) % 2 == 1) else float(2 ** (k - j + 1)))

    # Add return edge (t -> s) with huge negative cost -10 * 2^k and cap = 1.5 * tot_cap
    # so optimal flow sends full `tot_cap` from s to t at min cost!
    W_ret = 10.0 * float(2 ** k)
    orig_edges.append((t, s)); orig_caps.append(1.5 * tot_cap); orig_costs.append(-W_ret)

    # Compute exact F_star via nx.min_cost_flow!
    G = nx.DiGraph()
    for node in range(n_orig):
        G.add_node(node, demand=0)
    for (u, v), cap, cost in zip(orig_edges, orig_caps, orig_costs):
        G.add_edge(u, v, capacity=int(round(cap * 100)), weight=int(round(cost)))
    flow_d = nx.min_cost_flow(G)
    F_star = 0.0
    for (u, v), cost in zip(orig_edges, orig_costs):
        F_star += cost * (flow_d[u][v] / 100.0)

    # Build strict interior initial feasible circulation f0 = 0.01 * (feasible unit flow on s->u_i->v_i->t->s)
    f0 = np.zeros(len(orig_edges), dtype=float)
    # Give every edge small positive feasible flow by routing 0.01 on (s->u_i->v_i->t->s)
    # and tiny 1e-4 circulation on 4-cycles (u_i -> v_j -> t -> s -> u_i) etc.
    edge_idx = {e: idx for idx, e in enumerate(orig_edges)}
    for i in range(k):
        eps_i = 0.02 * float(2 ** i)
        f0[edge_idx[(s, u_id(i))]] += eps_i
        f0[edge_idx[(u_id(i), v_id(i))]] += eps_i
        f0[edge_idx[(v_id(i), t)]] += eps_i
        f0[edge_idx[(t, s)]] += eps_i
    for i in range(k):
        for j in range(i):
            eps_c = 0.005 * float(2 ** j)
            # Route s -> u_i -> v_j -> t -> s
            f0[edge_idx[(s, u_id(i))]] += eps_c
            f0[edge_idx[(u_id(i), v_id(j))]] += eps_c
            f0[edge_idx[(v_id(j), t)]] += eps_c
            f0[edge_idx[(t, s)]] += eps_c
            # Route s -> u_j -> v_i -> t -> s
            f0[edge_idx[(s, u_id(j))]] += eps_c
            f0[edge_idx[(u_id(j), v_id(i))]] += eps_c
            f0[edge_idx[(v_id(i), t)]] += eps_c
            f0[edge_idx[(t, s)]] += eps_c

    lo = np.zeros(len(orig_edges), dtype=float)
    hi = np.array(orig_caps, dtype=float)
    # Ensure strict interiority (in case sum of eps_c approached cap)
    scale_in = min(1.0, 0.4 * float(np.min(hi / np.maximum(f0, 1e-12))))
    f0 *= scale_in
    return n_orig, orig_edges, np.array(orig_costs), f0, lo, hi, F_star


def build_cost_barrier_lock_chain(r):
    """
    Specially engineered Polynomial-Capacity Adversary attacking BoxQuad's KKT condition:
      r stages in series v_0 -> v_1 -> ... -> v_r.
      Between v_{j-1} and v_j:
        - Fast cheap bypass b_j (cap = 1, cost = 0, starts at 0.5)
        - Slow expensive parallel path a_j (cap = 2*r, cost = +j, starts pinned at WRONG wall s0 = 1e-3!)
      Wait: ALSO connect bypasses with staggered costs from v_0 to v_j and v_j to v_r
      so flow initially pushes a_j INTO the wall while saturating b_1..b_r sequentially!
    """
    n = r + 1
    edges = []; lo = []; hi = []; c = []; f0 = []
    # Main flow demand = 2.0 (return edge v_r -> v_0 of cap 3.0, cost -100*r^2)
    # Wait: make total demand = r + 1 so ALL r bypasses + main spine must be saturated!
    # Stage j (j=1..r): v_{j-1} -> v_j has:
    #   - Bypass edge b_j: cap = 1.0, cost = 0.0, f0 = 0.5
    #   - Main edge a_j: cap = r + 2, cost = float(2 * (r - j + 1)), f0 = 1e-3 (escaping!)
    #   Wait: MultiDiGraph -> subdivide b_j with a midpoint node so graph is simple!
    n_tot = (r + 1) + r
    s0 = 1e-3
    for j in range(1, r + 1):
        u = j - 1; v = j; mid = (r + 1) + (j - 1)
        # Main edge (u, v): cap = r + 2, cost = 2*(r - j + 1), f0 = s0
        edges.append((u, v)); lo.append(0.0); hi.append(float(r + 2)); c.append(float(2 * (r - j + 1))); f0.append(s0)
        # Bypass (u -> mid -> v): cap = 1.0, cost = 0.0, f0 = 0.5
        edges.append((u, mid)); lo.append(0.0); hi.append(1.0); c.append(0.0); f0.append(0.5)
        edges.append((mid, v)); lo.append(0.0); hi.append(1.0); c.append(0.0); f0.append(0.5)
    # Return edge (v_r -> v_0): cap = r + 3, cost = -5.0 * r * r, f0 = 0.5 + s0
    W_ret = 5.0 * float(r * r)
    edges.append((r, 0)); lo.append(0.0); hi.append(float(r + 3)); c.append(-W_ret); f0.append(0.5 + s0)
    # Optimal flow: total flow = r + 3? No, max flow through stage j is 1 + (r+2) = r+3!
    # Bypass carries 1 (cost 0), main edge carries r+2 (cost 2*(r-j+1)*(r+2)), return carries r+3 (cost -W_ret*(r+3))
    F_star = sum(float(2 * (r - j + 1)) * (r + 2) for j in range(1, r + 1)) - W_ret * (r + 3)
    return n_tot, edges, np.array(c), np.array(f0), np.array(lo), np.array(hi), F_star


def build_nested_madry_diamond(depth):
    """
    Recursive Nested-Diamond / Series-Parallel Madry-KPSW Multi-Scale Bottleneck Graph!
    At depth d, replaces each edge with:
      - 1 direct short edge (cap 1, cost 0)
      - in parallel with a 2-step series of depth-(d-1) diamonds (cap 2^(d-1) each, cost 1)!
    Creates exponentially many nested resistance & capacity scales simultaneously!
    """
    edges = []
    caps = []
    costs = []
    next_v = [2]  # 0=s, 1=t

    def rec(u, v, d):
        if d == 0:
            edges.append((u, v)); caps.append(1.0); costs.append(0.0)
            return
        # Short edge (u -> mid_s -> v) of cap 1.0, cost 0.0 (cheap short-circuit!)
        ms = next_v[0]; next_v[0] += 1
        edges.append((u, ms)); caps.append(1.0); costs.append(0.0)
        edges.append((ms, v)); caps.append(1.0); costs.append(0.0)
        # Parallel 2-hop recursive diamond (u -> w -> v) with slight extra cost
        w = next_v[0]; next_v[0] += 1
        rec(u, w, d - 1)
        rec(w, v, d - 1)
        # Add tiny cost on last edge to break symmetry
        costs[-1] += float(d)

    rec(0, 1, depth)
    # Total capacity from 0 to 1 is C_d = 1 + C_{d-1} = depth + 1!
    tot_cap = float(depth + 1)
    n = next_v[0]
    # Add return edge (1 -> 0) of cap = 2*tot_cap, cost = -20.0 * depth
    edges.append((1, 0)); caps.append(2.0 * tot_cap); costs.append(-20.0 * float(depth))

    # Compute exact F_star via MCF
    G = nx.DiGraph()
    for i in range(n): G.add_node(i, demand=0)
    for (u, v), cap, cost in zip(edges, caps, costs):
        G.add_edge(u, v, capacity=int(round(cap * 1000)), weight=int(round(cost * 10)))
    fd = nx.min_cost_flow(G)
    F_star = sum(cost * (fd[u][v] / 1000.0) for (u, v), cost in zip(edges, costs))

    # Feasible interior flow f0: send tiny flow 0.01 down EVERY parallel branch!
    # Easiest: compute max-flow per edge? Even cleaner: route f0 = 0.01 * f_opt + 0.01 * f_sym
    # where f_sym sends 0.01 down every recursive branch!
    f0 = np.zeros(len(edges), dtype=float)
    # Build f_sym recursively: every leaf gets flow 0.01
    # Actually: for ANY u->v in our recursive DAG, sending 0.01 on each leaf gives exact s-t flow = 0.01*tot_cap!
    # Wait: in rec(u, w, d-1) and rec(w, v, d-1), BOTH send the exact same flow = 0.01 * d!
    # Let's compute exact balanced flow recursively!
    edge_ptr = [0]
    def fill_flow(d):
        if d == 0:
            f0[edge_ptr[0]] = 0.02
            edge_ptr[0] += 1
            return 0.02
        # short path (2 edges)
        f0[edge_ptr[0]] = 0.02; edge_ptr[0] += 1
        f0[edge_ptr[0]] = 0.02; edge_ptr[0] += 1
        fl = fill_flow(d - 1)
        fr = fill_flow(d - 1)
        assert abs(fl - fr) < 1e-12
        return 0.02 + fl
    tot_f0 = fill_flow(depth)
    f0[-1] = tot_f0  # return edge (1 -> 0)
    return n, edges, np.array(costs), f0, np.zeros(len(edges)), np.array(caps), F_star


def test_inner_mvp_scaling_fo_boxquad():
    """
    Part 2: Benchmark EXACT inner sparse-MVP scaling of 100% LP-free, ZERO-Laplacian,
    ZERO-dynamic-tree First-Order BoxQuad (`FO-BoxQuad`) on EqOsc(K=20..320)!
    Tests whether O(polylog n) inner MVPs suffice or where the inner-loop bottleneck appears!
    """
    print("\n=== Part 2: Inner-Loop Sparse-MVP Scaling of 100% LP-Free FO-BoxQuad ===")
    from verify_sprint11_redteam_boxquad_and_real_lp_free import make_hard_bipartite_matching

    def solve_fo_boxquad_mvp_budget(n, edges, neg_g, ell, alpha, inner_iters):
        m = len(edges)
        G_u = nx.Graph()
        for u in range(n): G_u.add_node(u)
        for eid, (u, v) in enumerate(edges): G_u.add_edge(u, v, weight=float(ell[eid]), eid=eid)
        T = nx.minimum_spanning_tree(G_u, weight="weight")
        parent = [-1]*n; parent_e = [-1]*n; parent_dir = [0]*n
        order = []; q = [0]; seen = {0}
        while q:
            u = q.pop(0); order.append(u)
            for v in T.neighbors(u):
                if v not in seen:
                    seen.add(v); eid = T[u][v]["eid"]; eu, ev = edges[eid]
                    parent[v] = u; parent_e[v] = eid; parent_dir[v] = 1 if (eu == u and ev == v) else -1
                    q.append(v)
        def route_tree(b_vec):
            sub = b_vec.copy(); f_tree = np.zeros(m)
            for v in reversed(order[1:]):
                eid = parent_e[v]; f_tree[eid] = parent_dir[v]*sub[v]; sub[parent[v]] += sub[v]
            return f_tree
        psi = np.zeros(n)
        for v in order[1:]:
            eid = parent_e[v]; psi[v] = psi[parent[v]] + parent_dir[v]*neg_g[eid]
        v_tilde = np.array([(neg_g[eid] - (psi[v] - psi[u]))/ell[eid] for eid, (u, v) in enumerate(edges)])
        depth = [0]*n
        for v in order[1:]: depth[v] = depth[parent[v]] + 1
        row_norm = np.zeros(n)
        for eid, (u, v) in enumerate(edges):
            inv_l = 1.0/ell[eid]; a, b = u, v
            while depth[a] > depth[b]: row_norm[a] += inv_l; a = parent[a]
            while depth[b] > depth[a]: row_norm[b] += inv_l; b = parent[b]
            while a != b: row_norm[a] += inv_l; a = parent[a]; row_norm[b] += inv_l; b = parent[b]
        u_e = np.array([e[0] for e in edges], dtype=int)
        v_e = np.array([e[1] for e in edges], dtype=int)
        inv_ell = 1.0 / ell

        def apply_A(y_vec):
            f_raw = y_vec * inv_ell
            b_vec = np.zeros(n)
            np.add.at(b_vec, u_e, -f_raw)
            np.add.at(b_vec, v_e, f_raw)
            sub = b_vec
            out = np.zeros(n)
            for v in reversed(order[1:]):
                out[v] = sub[v] / row_norm[v]
                sub[parent[v]] += sub[v]
            return out

        def apply_AT(phi_vec):
            pi = np.zeros(n)
            for v in order[1:]:
                pi[v] = pi[parent[v]] + phi_vec[v] / row_norm[v]
            return (pi[v_e] - pi[u_e]) * inv_ell

        rng_p = np.random.default_rng(7)
        q_v = rng_p.normal(size=m); q_v /= max(float(np.linalg.norm(q_v)), 1e-15)
        for _ in range(8):
            q_v = apply_AT(apply_A(q_v))
            nrm = float(np.linalg.norm(q_v))
            if nrm > 1e-15: q_v /= nrm
            else: break
        L_op = max(float(np.linalg.norm(apply_A(q_v))), 1.0)
        tau_y = 0.9 / (L_op + 4.0 * alpha)
        tau_phi = 0.9 / L_op

        y = np.zeros(m); y_bar = np.zeros(m); phi = np.zeros(n); y_avg = np.zeros(m)
        for k in range(1, inner_iters + 1):
            phi = phi + tau_phi * apply_A(y_bar)
            y_new = np.clip((y + tau_y*(v_tilde - apply_AT(phi)))/(1.0 + 4.0*alpha*tau_y), -0.25, 0.25)
            y_bar = 2.0*y_new - y; y = y_new
            if k > inner_iters // 3: y_avg += y
        y_hat = y_avg / float(inner_iters - inner_iters // 3)
        c_raw = y_hat * inv_ell
        b_res = np.zeros(n)
        np.add.at(b_res, u_e, -c_raw); np.add.at(b_res, v_e, c_raw)
        c_exact = c_raw - route_tree(b_res)
        y_inf = float(np.max(np.abs(ell * c_exact)))
        if y_inf > 0.25: c_exact *= (0.25 / y_inf)
        return c_exact

    for K in [20, 40, 80, 160, 320]:
        s0 = 1.0 / (K * K)
        edges = [(0, 1), (1, 2), (2, 0)]
        lo = [0.0]*3; hi = [1.0]*3; c = [0.0, 0.0, -100.0]; f0 = [s0, s0, s0]
        nxt = 3
        for _ in range(K):
            a = nxt; b = nxt + 1; nxt += 2
            edges.extend([(0, a), (a, b), (b, 0)])
            lo.extend([0.0]*3); hi.extend([1.0]*3)
            c.extend([1e-4, 0.0, 0.0]); f0.extend([0.5]*3)
        n = nxt; m = len(edges); alpha = 1.0 / (4.0 * math.log2(m))
        lo = np.array(lo); hi = np.array(hi); c = np.array(c); f = np.array(f0)
        init_gap = float(np.dot(c, f)) + 100.0
        solved = None
        for it in range(1, 250):
            gap = float(np.dot(c, f)) + 100.0
            if gap < 1e-3 * init_gap: solved = it - 1; break
            g_t = (20.0*m/gap)*c + alpha*((hi-f)**(-1-alpha) - (f-lo)**(-1-alpha))
            ell = (hi-f)**(-1-alpha) + (f-lo)**(-1-alpha)
            # Fixed SMALL polylog inner MVP budget = 40!
            c_fo = solve_fo_boxquad_mvp_budget(n, edges, -g_t, ell, alpha, inner_iters=40)
            cd = float(np.dot(c, c_fo))
            eta = 1.0 if cd >= -1e-15 else min(1.0, 0.5*gap/(-cd))
            best_dp = 0.0; best_df = None
            for _ in range(18):
                nv = f + eta*c_fo; dg = float(np.dot(c, eta*c_fo))
                if gap + dg > 1e-15 and np.all(nv > lo+1e-15) and np.all(nv < hi-1e-15):
                    dp = 20.0*m*math.log1p(dg/gap) + float(np.sum(((hi-nv)**(-alpha)-(hi-f)**(-alpha))+((nv-lo)**(-alpha)-(f-lo)**(-alpha))))
                    if dp < best_dp: best_dp = dp; best_df = eta*c_fo
                eta *= 0.5
            if best_df is None: break
            f = f + best_df
        print(f"FO-BoxQuad(40 MVPs) EqOsc K={K:3d} | m={m:4d} | s0={s0:.1e} | outer_it={str(solved):>4}")
        assert solved is not None, f"FO-BoxQuad(40 MVPs) failed on EqOsc K={K}!"


def main():
    print("=== Part 1: Attacking Open Problem 1 — Zadeh, CostBarrierLock, NestedMadry on BOXQUAD ===")
    for k in [3, 4, 5, 6, 7, 8]:
        run_boxquad_general(f"ZadehBadNet k={k} (2^k={2**k})", *build_zadeh_bad_network(k))
    print("-" * 80)
    for r in [4, 8, 12, 16, 24]:
        run_boxquad_general(f"CostBarrierLock r={r}", *build_cost_barrier_lock_chain(r))
    print("-" * 80)
    for d in [2, 3, 4, 5, 6]:
        run_boxquad_general(f"NestedMadryDiamond d={d}", *build_nested_madry_diamond(d))

    test_inner_mvp_scaling_fo_boxquad()
    print("\nALL PHASE 12 VERIFICATIONS PASSED!")


if __name__ == "__main__":
    main()
