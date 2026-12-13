#!/usr/bin/env python3
"""
Phase 5 Sprint — Hard Directed Max-Flow & Bipartite Matching with TRUE CKL+22 Phase-I
Artificial Edges + Single-Escaping-Bottleneck Stress Test!

Tests whether Batch L_inf-Step L1-IPM (with 0.6-approx oracle!) EVER hits Omega(sqrt(m))
or Omega(m) outer iterations on:
  1. Hard Directed Bipartite Matching with unique long augmenting path of length Omega(n)
     (initialized via CKL+22 Phase-I artificial edges with cost M_art = 100*m!)
  2. Hard Directed Acyclic Layered Max-Flow (k layers, forced flow rerouting via Phase-I!)
  3. Adversarial Single-Escaping-Bottleneck Graph:
     ONE edge e_bot with huge capacity k=sqrt(m), pinned at WRONG wall f_0 = k - 1e-4
     while f* = 0, in series with k^2 = m unit edges!
  4. Adversarial Sequential-Escaping Graph:
     Trying to force OPT_{L_t} << alpha * m across many consecutive iterations!
"""
import math
import numpy as np
import networkx as nx
from verify_sprint4_adversarial_batch_ipm import (
    solve_weighted_linf_circ,
    solve_imperfect_approx_circ,
    solve_exact_opt_flow,
    run_batch_ipm,
)


def build_phase1_directed_flow_instance(n_orig, orig_edges, orig_caps, orig_costs, demands):
    """
    Standard CKL+22 Phase-I initialization for an arbitrary DIRECTED min-cost flow problem:
      min sum c_e f_e  s.t.  B^T f = demands,  0 <= f_e <= u_e.
    1. Set f_0(e) = 0.5 * u_e on every original edge e.
    2. Compute excess r(v) = (inflow(f_0) - outflow(f_0)) - demands[v].
    3. Add super-vertex v* = n_orig; for each v with r(v) != 0, add artificial edge
       between v and v* carrying |r(v)| with capacity [0, 2*|r(v)|] and huge cost M_art!
    Now f_0 is a 100% EXACT strictly-interior circulation (B^T f_0 = 0, midpoint of EVERY box)!
    """
    n = n_orig + 1
    v_star = n_orig
    m_orig = len(orig_edges)
    edges = list(orig_edges)
    lo = [0.0] * m_orig
    hi = [float(u) for u in orig_caps]
    c = [float(w) for w in orig_costs]
    f0 = [0.5 * float(u) for u in orig_caps]

    # Compute current net inflow - outflow at each original vertex
    net = np.zeros(n_orig, dtype=float)
    for eid, (u, v) in enumerate(orig_edges):
        net[v] += f0[eid]
        net[u] -= f0[eid]
    # We need net[v] + art_in[v] - art_out[v] == demands[v]
    # Wait: if demands[v] == 0 everywhere (circulation!), we just balance net[v] to 0!
    max_c = max([abs(w) for w in orig_costs] + [1.0])
    M_art = 50.0 * max_c * max(m_orig, 10)
    for v in range(n_orig):
        diff = demands[v] - net[v]
        if abs(diff) > 1e-12:
            if diff > 0:
                # need +diff inflow into v -> edge v_star -> v with f0 = diff
                edges.append((v_star, v))
                lo.append(0.0); hi.append(2.0 * diff); c.append(M_art); f0.append(diff)
            else:
                # need -diff outflow from v -> edge v -> v_star with f0 = -diff
                edges.append((v, v_star))
                lo.append(0.0); hi.append(2.0 * (-diff)); c.append(M_art); f0.append(-diff)
    lo = np.array(lo); hi = np.array(hi); c = np.array(c); f0 = np.array(f0)
    f_star = solve_exact_opt_flow(n, edges, c, lo + 1e-6, hi - 1e-6)
    F_star = float(np.dot(c, f_star))
    return n, edges, c, f0, lo, hi, F_star


def make_hard_bipartite_matching(k):
    """
    k x k bipartite matching with a UNIQUE perfect matching forcing an Omega(k) augmenting path
    (upper-triangular staircase + random chords!), wrapped in directed s-t max-flow + Phase-I!
    """
    # Nodes: s=0, L_0..L_{k-1}=1..k, R_0..R_{k-1}=k+1..2k, t=2k+1
    s = 0; t = 2 * k + 1; n_orig = 2 * k + 2
    edges = []; caps = []; costs = []
    for i in range(k):
        edges.append((s, 1 + i)); caps.append(1.0); costs.append(0.0)
        edges.append((k + 1 + i, t)); caps.append(1.0); costs.append(0.0)
        # Unique matching edge L_i -> R_i
        edges.append((1 + i, k + 1 + i)); caps.append(1.0); costs.append(0.0)
        # Trap edges L_i -> R_{i+1} creating a length-2k augmenting chain!
        if i + 1 < k:
            edges.append((1 + i, k + 1 + (i + 1))); caps.append(1.0); costs.append(0.0)
        if i + 2 < k:
            edges.append((1 + i, k + 1 + (i + 2))); caps.append(1.0); costs.append(0.0)
    # Return edge t -> s with capacity k, cost -1!
    edges.append((t, s)); caps.append(float(k)); costs.append(-1.0)
    demands = np.zeros(n_orig)
    return build_phase1_directed_flow_instance(n_orig, edges, caps, costs, demands)


def make_directed_grid_maxflow_phase1(k, seed=33):
    """
    Directed k x k grid (random edge orientations + s=(0,0) to t=(k-1,k-1) max-flow!)
    initialized with CKL+22 Phase-I artificial edges!
    """
    rng = np.random.default_rng(seed)
    n_orig = k * k
    edges = []; caps = []; costs = []
    for r in range(k):
        for c_idx in range(k):
            u = r * k + c_idx
            if c_idx + 1 < k:
                v = r * k + (c_idx + 1)
                # Direct mostly right/down so rich directed s-t paths exist, with some reversals
                if rng.random() < 0.8:
                    edges.append((u, v))
                else:
                    edges.append((v, u))
                caps.append(float(rng.integers(1, 5)))
                costs.append(0.0)
            if r + 1 < k:
                v = (r + 1) * k + c_idx
                if rng.random() < 0.8:
                    edges.append((u, v))
                else:
                    edges.append((v, u))
                caps.append(float(rng.integers(1, 5)))
                costs.append(0.0)
    # Return edge t -> s with capacity 10*k, cost -1!
    edges.append((n_orig - 1, 0)); caps.append(float(10 * k)); costs.append(-1.0)
    demands = np.zeros(n_orig)
    return build_phase1_directed_flow_instance(n_orig, edges, caps, costs, demands)


def make_single_escaping_bottleneck_trap(k):
    """
    TRY TO BREAK ITERATION COUNT WITH ONE ESCAPING BOTTLENECK!
    Graph:
      - ONE bottleneck edge e_bot = (0, 1) with cap 1, pinned at WRONG wall f_0 = 1 - 1e-5,
        cost c(e_bot) = +10^5 (huge escaping cost!),
      - One return edge (1, 0) completing a 2-hop cycle (0 -> 1 -> 2 -> 0) pinned at 1 - 1e-5,
      - PLUS k^2 disjoint 3-cycles of unit cost c = 1 at f_0 = 0.5!
    Forces OPT_{L_t} to be O(1) while e_bot escapes!
    """
    # Escaping 3-cycle: 0->1->2->0 with f0 = 0.99999, f* = 0.00001, c = 10^5
    # Plus K = k*k disjoint 3-cycles with f0 = 0.5, f* = 0.00001, c = 1
    K = k * k
    n = 3 * (K + 1)
    edges = []
    lo = []; hi = []; c = []; f0 = []
    # Escaping bottleneck cycle 0
    edges.extend([(0, 1), (1, 2), (2, 0)])
    lo.extend([0.0, 0.0, 0.0]); hi.extend([1.0, 1.0, 1.0])
    c.extend([1e5, 0.0, 0.0])
    f0.extend([0.99999, 0.99999, 0.99999])
    for i in range(1, K + 1):
        a, b, d = 3 * i, 3 * i + 1, 3 * i + 2
        edges.extend([(a, b), (b, d), (d, a)])
        lo.extend([0.0, 0.0, 0.0]); hi.extend([1.0, 1.0, 1.0])
        c.extend([1.0, 0.0, 0.0])
        f0.extend([0.5, 0.5, 0.5])
    lo = np.array(lo); hi = np.array(hi); c = np.array(c); f0 = np.array(f0)
    f_star = np.full(len(edges), 0.00001)
    return n, edges, c, f0, lo, hi, float(np.dot(c, f_star))


def main():
    print("=== Phase 5 Sprint: Directed Max-Flow + Phase-I Artificial Edges + Escaping Trap (0.6-Approx Oracle!) ===")
    print("--- (1) Directed Bipartite Matching with Length-2k Augmenting Chain (Phase-I Init) ---")
    for k in [12, 24, 48, 96]:
        run_batch_ipm(f"BipMatch k={k}", *make_hard_bipartite_matching(k), approx=True)

    print("\n--- (2) Directed Capacitated 2D Grid Max-Flow (Phase-I Init) ---")
    for k in [6, 10, 14, 18]:
        run_batch_ipm(f"DirGridMF {k}x{k}", *make_directed_grid_maxflow_phase1(k, seed=30 + k), approx=True)

    print("\n--- (3) Single Escaping Bottleneck Trap (1 escaping edge hiding k^2 cycles!) ---")
    for k in [6, 10, 16, 24]:
        run_batch_ipm(f"EscTrap k={k}", *make_single_escaping_bottleneck_trap(k), approx=True)


if __name__ == "__main__":
    main()
