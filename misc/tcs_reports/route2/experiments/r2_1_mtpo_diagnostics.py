"""
Route 2 Stage R2-1 Sprint 1: MTPO Mechanism Diagnostics & Scaling Stress-Tests.

Tests 4 concrete MTPO implementations on B1 (G_zigzag), B2 (G_cascading_zigzag),
B3 (layered DAG), B3-Hard (Serial-Diamond DAG), and B3-Creep (adversarial prefix-creep
DAG crafted to red-team Threshold DFS!), recording ALL mandatory metrics from
ref/Route2_Roadmap.md Section 6:
  - queries, output_path_edges, scanned_edges, rescan_multiplier (scanned/m),
    update_ops, flow_val, approx_ratio, cut_val, cut_flow_ratio, peak_state_entries.
"""

from __future__ import annotations
import heapq
import math
from typing import List, Tuple, Optional
from benchmarks import (
    DiGraph,
    RunMetrics,
    dinic_unit_max_flow,
    deterministic_cut_sweep,
    make_B1_zigzag,
    make_B2_cascading_zigzag,
    make_B3_bottleneck_layered_dag,
    make_B3_hard_serial_diamond,
)


def make_B3_prefix_creep_dag(K_levels: int, W: int) -> DiGraph:
    """
    Adversarial DAG designed to red-team Threshold-DFS with Lazy Lower Bounds:
    A spine of K_levels stages connected to a shared "trap sub-DAG" of width W,
    with distinct prefix paths of varying lengths feeding into the trap hub u*,
    aiming to trigger repeated failed DFS visits with slowly increasing remaining budgets.
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    # Build K_levels parallel prefix chains of lengths 1, 2, ..., K_levels from s to hub h_i,
    # coupled into a K_levels x W serial-diamond suffix to t.
    hubs = []
    for k in range(K_levels):
        prev = s
        for _ in range(k + 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        hubs.append(prev)

    # Serial diamond of depth K_levels and width W
    grid = [[0] * W for _ in range(K_levels)]
    for l in range(K_levels):
        for i in range(W):
            grid[l][i] = vid; vid += 1
    # Connect hub k to layer k (all W nodes? No, keep sparse degree O(1): connect hub k to grid[k][0..1])
    for k in range(K_levels):
        edges.append((hubs[k], grid[k][0]))
        if W > 1:
            edges.append((hubs[k], grid[k][1]))
        # Also give hub k a direct edge to grid[0][k % W] to create varying prefix lengths into layer 0!
        edges.append((hubs[k], grid[0][k % W]))
    for l in range(K_levels - 1):
        for i in range(W):
            edges.append((grid[l][i], grid[l + 1][i]))
            edges.append((grid[l][i], grid[l + 1][(i + 1) % W]))
    for i in range(W):
        edges.append((grid[K_levels - 1][i], t))
    return DiGraph(name=f"B3_creep(K={K_levels},W={W})", n=vid, s=s, t=t, edges=edges, is_dag=True)


# ---------------------------------------------------------------------------
# Mechanism 1: Baseline Static Topological DP per Query (Reference Wall)
# ---------------------------------------------------------------------------

def run_mech1_static_topo_mwu(G: DiGraph, alpha: float = 2.0) -> RunMetrics:
    out_adj, _ = G.build_adj()
    topo = G.topo_order()
    rev_topo = list(reversed(topo))
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))

    queries = 0
    output_edges = 0
    scanned = 0
    updates = 0
    INF = float("inf")

    while True:
        queries += 1
        dist_t = [INF] * G.n
        best_e = [-1] * G.n
        best_v = [-1] * G.n
        dist_t[G.t] = 0.0
        for u in rev_topo:
            if u == G.t:
                continue
            du = INF
            be = -1
            bv = -1
            for v, eid in out_adj[u]:
                scanned += 1
                cand = lengths[eid] + dist_t[v]
                if cand < du:
                    du = cand
                    be = eid
                    bv = v
            dist_t[u] = du
            best_e[u] = be
            best_v[u] = bv

        if dist_t[G.s] > 1.0 / alpha:
            break
        # Reconstruct path
        curr = G.s
        while curr != G.t:
            eid = best_e[curr]
            x[eid] += 1
            lengths[eid] *= 2.0
            output_edges += 1
            updates += 1
            curr = best_v[curr]

    Fstar, _ = dinic_unit_max_flow(G)
    T = sum(x[eid] for eid, (u, v) in enumerate(G.edges) if u == G.s)
    flow_val = T / K
    cut_val, _ = deterministic_cut_sweep(G, lengths)
    return RunMetrics(
        algorithm="M1_StaticTopo",
        graph_name=G.name,
        n=G.n,
        m=m,
        exact_Fstar=Fstar,
        queries=queries,
        output_path_edges=output_edges,
        scanned_edges=scanned,
        update_ops=updates,
        flow_val=flow_val,
        cut_val=cut_val,
        peak_state_entries=3 * G.n + 2 * m,
    )


# ---------------------------------------------------------------------------
# Mechanism 2: Lazy Exact Backward-DP Maintenance (DAG Reverse-Topo Dirty Heap)
# ---------------------------------------------------------------------------

def run_mech2_lazy_exact_backward_dp(G: DiGraph, alpha: float = 2.0) -> RunMetrics:
    out_adj, in_adj = G.build_adj()
    topo = G.topo_order()
    rev_topo = list(reversed(topo))
    topo_pos = [0] * G.n
    for idx, u in enumerate(topo):
        topo_pos[u] = idx

    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))

    INF = float("inf")
    dist_t = [INF] * G.n
    best_e = [-1] * G.n
    best_v = [-1] * G.n
    dist_t[G.t] = 0.0

    scanned = 0
    updates = 0
    # Initial exact backward DP
    for u in rev_topo:
        if u == G.t:
            continue
        du = INF
        be = -1
        bv = -1
        for v, eid in out_adj[u]:
            scanned += 1
            cand = lengths[eid] + dist_t[v]
            if cand < du:
                du = cand
                be = eid
                bv = v
        dist_t[u] = du
        best_e[u] = be
        best_v[u] = bv

    # Reverse-topological dirty max-heap (process larger topo_pos first!)
    in_heap = [False] * G.n
    dirty_heap: List[Tuple[int, int]] = []  # (-topo_pos[u], u)
    peak_heap = 0

    def mark_dirty(u: int):
        nonlocal peak_heap
        if not in_heap[u] and u != G.t:
            in_heap[u] = True
            heapq.heappush(dirty_heap, (-topo_pos[u], u))
            if len(dirty_heap) > peak_heap:
                peak_heap = len(dirty_heap)

    queries = 0
    output_edges = 0
    while True:
        queries += 1
        # Flush dirty vertices in strict reverse topological order
        while dirty_heap:
            _, u = heapq.heappop(dirty_heap)
            in_heap[u] = False
            old_d = dist_t[u]
            du = INF
            be = -1
            bv = -1
            for v, eid in out_adj[u]:
                scanned += 1
                cand = lengths[eid] + dist_t[v]
                if cand < du:
                    du = cand
                    be = eid
                    bv = v
            dist_t[u] = du
            best_e[u] = be
            best_v[u] = bv
            if du > old_d + 1e-18:
                # Only parents whose witness edge was (p, u) might have increased dist_t!
                for p, peid in in_adj[u]:
                    scanned += 1
                    if best_e[p] == peid:
                        mark_dirty(p)

        if dist_t[G.s] > 1.0 / alpha:
            break

        # Extract shortest path and double its edges
        curr = G.s
        path_nodes = []
        while curr != G.t:
            eid = best_e[curr]
            nxt = best_v[curr]
            x[eid] += 1
            lengths[eid] *= 2.0
            output_edges += 1
            updates += 1
            path_nodes.append(curr)
            curr = nxt
        for u in path_nodes:
            mark_dirty(u)

    Fstar, _ = dinic_unit_max_flow(G)
    T = sum(x[eid] for eid, (u, v) in enumerate(G.edges) if u == G.s)
    flow_val = T / K
    cut_val, _ = deterministic_cut_sweep(G, lengths)
    return RunMetrics(
        algorithm="M2_LazyExactDP",
        graph_name=G.name,
        n=G.n,
        m=m,
        exact_Fstar=Fstar,
        queries=queries,
        output_path_edges=output_edges,
        scanned_edges=scanned,
        update_ops=updates,
        flow_val=flow_val,
        cut_val=cut_val,
        peak_state_entries=4 * G.n + 2 * m + peak_heap,
    )


# ---------------------------------------------------------------------------
# Mechanism 3A: Lazy Threshold DFS with Exact Lower Bounds (No Proactive Cascade!)
# ---------------------------------------------------------------------------

def run_mech3a_threshold_dfs_lazy_lb(G: DiGraph, alpha: float = 2.0) -> RunMetrics:
    """
    Pure threshold oracle (target length <= 1.0, certify dist > 1/alpha):
    Maintains a valid lower bound lb[u] <= dist_t[u] with ZERO proactive backward
    propagation on edge doublings!
    Uses cyclic current-arc pointer ptr[u] and iteratively runs DFS from s with
    budget 1.0:
      - Can traverse edge e=(u,v) iff pref + lengths[e] + lb[v] <= 1.0.
      - If DFS from u fails to reach t with budget B = 1.0 - pref, then EVERY
        outgoing edge (u,v) now satisfies lengths[e] + lb[v] > B, so we can
        validly update lb[u] = max(lb[u], min_{(u,v)} (lengths[e] + lb[v])) > B!
      - Stops as soon as lb[s] > 1/alpha (Wait: if DFS from s fails with budget 1.0,
        then lb[s] > 1.0 > 1/alpha IMMEDIATELY certifies dist(s,t) > 1.0 > 1/alpha!).
    """
    out_adj, _ = G.build_adj()
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))

    INF = float("inf")
    lb = [0.0] * G.n  # valid lower bound: lb[u] <= dist_t(u) ALWAYS!
    ptr = [0] * G.n   # cyclic pointer for out_adj[u]

    queries = 0
    output_edges = 0
    scanned = 0
    updates = 0

    # Iterative DFS to avoid Python recursion limits on long paths (L ~ sqrt(n))
    while True:
        queries += 1
        if lb[G.s] > 1.0:
            break
        # Stack frame: [u, pref, start_ptr, tried_count, min_exit_est]
        stack: List[List] = [[G.s, 0.0, ptr[G.s], 0, INF]]
        path_edges: List[int] = []
        found = False

        while stack:
            frame = stack[-1]
            u, pref, start_p, tried, min_est = frame
            if u == G.t:
                found = True
                break
            adj_u = out_adj[u]
            deg = len(adj_u)
            if deg == 0:
                lb[u] = INF
                stack.pop()
                if path_edges:
                    eid_back = path_edges.pop()
                    # Update parent's min_est
                    parent_f = stack[-1]
                    cand = lengths[eid_back] + lb[u]
                    if cand < parent_f[4]:
                        parent_f[4] = cand
                continue

            budget = 1.0 - pref
            advanced = False
            while tried < deg:
                idx = (start_p + tried) % deg
                v, eid = adj_u[idx]
                tried += 1
                scanned += 1
                est = lengths[eid] + lb[v]
                if est <= budget + 1e-15:
                    # Save progress on u (keep ptr[u] at idx so next query can reuse or advance)
                    ptr[u] = idx
                    frame[3] = tried
                    frame[4] = min_est
                    path_edges.append(eid)
                    stack.append([v, pref + lengths[eid], ptr[v], 0, INF])
                    advanced = True
                    break
                else:
                    if est < min_est:
                        min_est = est
                        frame[4] = min_est

            if not advanced:
                # All outgoing edges of u failed for this budget!
                # Since every edge (u, v) now has lengths[eid] + lb[v] > budget,
                # min_est is a 100% valid lower bound on dist_t[u] (and strictly > budget)!
                if min_est > lb[u]:
                    lb[u] = min_est
                ptr[u] = 0
                stack.pop()
                if path_edges:
                    eid_back = path_edges.pop()
                    parent_f = stack[-1]
                    cand = lengths[eid_back] + lb[u]
                    if cand < parent_f[4]:
                        parent_f[4] = cand

        if not found:
            # Failed from s with budget 1.0 => lb[s] > 1.0 => dist(s,t) > 1.0 > 1/alpha!
            break

        # Double all edges on found path P (verify length <= 1.0!)
        plen = sum(lengths[eid] for eid in path_edges)
        assert plen <= 1.0 + 1e-9, f"Threshold violation: plen={plen}"
        for eid in path_edges:
            x[eid] += 1
            lengths[eid] *= 2.0
            output_edges += 1
            updates += 1

    Fstar, _ = dinic_unit_max_flow(G)
    T = sum(x[eid] for eid, (u, v) in enumerate(G.edges) if u == G.s)
    flow_val = T / K
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    assert dist_st > 1.0 / alpha - 1e-9, f"Invalid certification: dist_st={dist_st}"
    return RunMetrics(
        algorithm="M3A_ThreshDFS_LB",
        graph_name=G.name,
        n=G.n,
        m=m,
        exact_Fstar=Fstar,
        queries=queries,
        output_path_edges=output_edges,
        scanned_edges=scanned,
        update_ops=updates,
        flow_val=flow_val,
        cut_val=cut_val,
        peak_state_entries=3 * G.n + 2 * m,
    )


# ---------------------------------------------------------------------------
# Mechanism 3B: Scale-Phase Blocking Threshold DFS (Strict Current-Arc Dead Pruning!)
# ---------------------------------------------------------------------------

def run_mech3b_phase_blocking_mwu(G: DiGraph, alpha: float = 2.0) -> RunMetrics:
    """
    Phase-based MTPO (Track 2A + 2C hybrid):
    Each phase computes exact dist_t[u] in ONE O(m) reverse-topo pass (stopping if
    dist_t[s] > 1/alpha). Then sets phase target threshold:
        tau_phase = min(1.0, alpha * dist_t[s])  (or simply 1.0!)
    Wait: try TWO variants:
      - M3B_Fixed1: fixed threshold 1.0 per phase, using lb = dist_t and dead-pruning
        only when all outgoing edges exceed budget (i.e., exact LB refresh per phase? No,
        with Dinic-style dead-marking if we restrict edges to a scale? Here test:
        in each phase, allow edges with lengths[e] <= 2 * avg or simply run blocking DFS
        with permanent-within-phase pointer advancement whenever a recursive call fails!).
    WAIT: if you advance ptr[u] permanently within a phase on failure, you might miss a
    valid path for a SMALLER pref later in the same phase — which is FINE! Because as soon
    as the phase finishes, you recompute exact dist_t in O(m) and either certify dist > 1/alpha
    or start the next phase!
    Let's check: EVERY edge is scanned AT MOST ONCE per phase + once per path edge pushed!
    So total scanned edges = O(num_phases * m + output_path_edges)!!
    THE ONLY QUESTION IS: HOW MANY PHASES DOES IT TAKE?!
    """
    out_adj, _ = G.build_adj()
    rev_topo = list(reversed(G.topo_order()))
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))
    INF = float("inf")

    queries = 0
    phases = 0
    output_edges = 0
    scanned = 0
    updates = 0

    while True:
        phases += 1
        # 1. One O(m) exact backward DP
        dist_t = [INF] * G.n
        dist_t[G.t] = 0.0
        for u in rev_topo:
            if u == G.t:
                continue
            du = INF
            for v, eid in out_adj[u]:
                scanned += 1
                cand = lengths[eid] + dist_t[v]
                if cand < du:
                    du = cand
            dist_t[u] = du

        if dist_t[G.s] > 1.0 / alpha:
            queries += 1
            break

        # 2. Blocking phase: Dinic-style monotonic current-arc pointer ptr[u]!
        # Each edge is scanned at most ONCE when ptr[u] advances past it!
        # Wait: when a path SUCCEEDS through edge e = adj_u[ptr[u]], we keep ptr[u] at e
        # (so e can be reused until it fails!). When e FAILS (pref + len[e] + dist_t[v] > 1
        # OR child failed), we advance ptr[u] += 1 permanently for this phase!
        ptr = [0] * G.n
        phase_pushed = 0
        while True:
            queries += 1
            stack: List[Tuple[int, float]] = [(G.s, 0.0)]
            path_edges: List[int] = []
            found = False

            while stack:
                u, pref = stack[-1]
                if u == G.t:
                    found = True
                    break
                adj_u = out_adj[u]
                budget = 1.0 - pref
                advanced = False
                while ptr[u] < len(adj_u):
                    v, eid = adj_u[ptr[u]]
                    scanned += 1
                    if pref + lengths[eid] + dist_t[v] <= 1.0 + 1e-15:
                        path_edges.append(eid)
                        stack.append((v, pref + lengths[eid]))
                        advanced = True
                        break
                    ptr[u] += 1
                if not advanced:
                    stack.pop()
                    if path_edges:
                        path_edges.pop()
                        # Advance parent's ptr because this edge failed in current phase
                        pu, _ = stack[-1]
                        ptr[pu] += 1

            if not found:
                break

            phase_pushed += 1
            plen = sum(lengths[eid] for eid in path_edges)
            assert plen <= 1.0 + 1e-9
            for eid in path_edges:
                x[eid] += 1
                lengths[eid] *= 2.0
                output_edges += 1
                updates += 1

        assert phase_pushed > 0, "Phase made zero progress despite dist_t[s] <= 1/alpha!"

    Fstar, _ = dinic_unit_max_flow(G)
    T = sum(x[eid] for eid, (u, v) in enumerate(G.edges) if u == G.s)
    flow_val = T / K
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    assert dist_st > 1.0 / alpha - 1e-9
    return RunMetrics(
        algorithm=f"M3B_PhaseBlock(ph={phases})",
        graph_name=G.name,
        n=G.n,
        m=m,
        exact_Fstar=Fstar,
        queries=queries,
        output_path_edges=output_edges,
        scanned_edges=scanned,
        update_ops=updates,
        flow_val=flow_val,
        cut_val=cut_val,
        peak_state_entries=2 * G.n + 2 * m,
    )


def print_header():
    print(
        f"{'Algorithm':22s} | {'Graph':32s} | {'m':6s} | {'F*':4s} | "
        f"{'Qry':5s} | {'OutE':7s} | {'ScanE':8s} | {'Rescan':7s} | {'Approx':6s} | {'Cut/Fl':6s}"
    )
    print("-" * 124)


def print_row(rm: RunMetrics):
    print(
        f"{rm.algorithm:22s} | {rm.graph_name:32s} | {rm.m:6d} | {rm.exact_Fstar:4d} | "
        f"{rm.queries:5d} | {rm.output_path_edges:7d} | {rm.scanned_edges:8d} | "
        f"{rm.rescan_multiplier:7.2f} | {rm.approx_ratio:6.2f} | {rm.cut_flow_ratio:6.2f}"
    )


def main():
    print("=" * 124)
    print("STAGE R2-1 SPRINT 1: Head-to-Head MTPO Mechanisms Across Benchmarks (alpha = 2.0)")
    print("=" * 124)
    print_header()

    suite = [
        make_B1_zigzag(20),
        make_B2_cascading_zigzag(20, k=5),
        make_B3_bottleneck_layered_dag(W=25, D=25, seed=7),
        make_B3_hard_serial_diamond(W=25, D=25),
        make_B3_prefix_creep_dag(K_levels=25, W=25),
    ]

    for G in suite:
        for fn in [
            run_mech1_static_topo_mwu,
            run_mech2_lazy_exact_backward_dp,
            run_mech3a_threshold_dfs_lazy_lb,
            run_mech3b_phase_blocking_mwu,
        ]:
            rm = fn(G, alpha=2.0)
            print_row(rm)
        print("-" * 124)

    # Scaling study on B3-Hard (Serial-Diamond) & B3-Creep to expose asymptotic scaling!
    print()
    print("=" * 124)
    print("SCALING STUDY: M2 vs M3A vs M3B as n grows 16x (W = D = 10 -> 20 -> 40 -> 80)")
    print("=" * 124)
    print_header()
    for s in [10, 20, 40, 80]:
        G = make_B3_hard_serial_diamond(W=s, D=s)
        for fn in [
            run_mech2_lazy_exact_backward_dp,
            run_mech3a_threshold_dfs_lazy_lb,
            run_mech3b_phase_blocking_mwu,
        ]:
            print_row(fn(G, alpha=2.0))
        print("-" * 124)

    print()
    print("SCALING STUDY ON B3-CREEP (K = W = 10 -> 20 -> 40 -> 80)")
    print_header()
    for s in [10, 20, 40, 80]:
        G = make_B3_prefix_creep_dag(K_levels=s, W=s)
        for fn in [
            run_mech2_lazy_exact_backward_dp,
            run_mech3a_threshold_dfs_lazy_lb,
            run_mech3b_phase_blocking_mwu,
        ]:
            print_row(fn(G, alpha=2.0))
        print("-" * 124)


if __name__ == "__main__":
    main()
