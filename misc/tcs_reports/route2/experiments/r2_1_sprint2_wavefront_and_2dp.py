"""
Route 2 Stage R2-1 Sprint 2:
Testing Escape Hatches A & B to defeat Heavy-Prefix Pointer Poisoning WITHOUT
triggering Reason-3 Slack Pruning:

1. M3B_Budget2Dp: Phase-blocking DFS with phase budget B_p = min(1.0, 2.0 * D_p)
   (NO dist_s guard -> zero Reason-3 fires!).
2. M3B_Budget2Dp_Sorted: Same, with out_adj[u] sorted by (len[e] + dist_t[v]) at
   phase start (testing whether lightest-first ordering kills column poisoning).
3. M4_TopoWavefront_MWU (Track 2A): Pure O(m) deterministic topological forward-push
   + backward-pullback fractional flow inside the 2*D_p corridor, updating
   len[e] *= 2^(f_e) — ZERO DFS, ZERO backtracking, ZERO pointer poisoning!
4. Adversarial Dead-End Trap DAG (`B3_dead_end_trap`) specifically crafted to
   red-team M4_TopoWavefront_MWU!
"""

from __future__ import annotations
import math
from typing import List, Tuple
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
from r2_1_mtpo_diagnostics import make_B3_prefix_creep_dag, print_header, print_row
from r2_1_adversarial_phase_test import make_B3_poison_ladder


def make_B3_dead_end_trap(F: int) -> DiGraph:
    """
    Adversarial DAG specifically engineered to RED-TEAM M4_TopoWavefront_MWU!
    Each of F parallel paths P_i has length ~ 2*F, and at EVERY step along a shared
    corridor (or from a shared hub), each vertex splits into:
      - 1 true edge continuing along P_i, AND
      - d_trap = 2 distraction edges that all funnel into a SINGLE capacity-1 bottleneck
        edge (trap_hub -> t) of the SAME length as P_i!
    Wait: for M4_TopoWavefront_MWU, during forward sweep the trap looks reachable and
    short (dist_t[trap] == dist_t[P_i]), so forward splitting dumps most of the flow
    into the trap, and backward pullback cancels it!
    Even nastier: chain k = F/2 trap-choke hubs so splitting (1/2) into the trap at
    every layer attenuates the surviving flow along P_i exponentially?
    Wait: if P_i has its own unit-capacity incoming flow 1, splitting 1/2 into a trap
    at EVERY layer l = 1..L attenuates P_i's flow to (1/2)^L = 2^{-sqrt(n)}!!
    LET'S BUILD THAT EXACT EXPONENTIAL-LEAK TRAP DAG!
    """
    s, t = 0, 1
    trap_sink = 2
    vid = 3
    edges: List[Tuple[int, int]] = []
    # Single unit-capacity drain from trap_sink to t
    edges.append((trap_sink, t))

    # F parallel paths of length L = F; at every layer l = 0..L-2, vertex (i, l) has:
    #   (i, l) -> (i, l+1)  (true path edge)
    #   (i, l) -> trap_node(l+1) (leak edge into a single shared capacity-1 trap chain!)
    L = F
    trap_chain = [vid + l for l in range(L)]
    vid += L
    for l in range(L - 1):
        edges.append((trap_chain[l], trap_chain[l + 1]))
    edges.append((trap_chain[L - 1], trap_sink))

    grid = [[0] * F for _ in range(L)]
    for l in range(L):
        for i in range(F):
            grid[l][i] = vid; vid += 1
    for i in range(F):
        edges.append((s, grid[0][i]))
        edges.append((grid[L - 1][i], t))
    for l in range(L - 1):
        for i in range(F):
            edges.append((grid[l][i], grid[l + 1][i]))
            # Leak edge of exact same remaining distance to t!
            edges.append((grid[l][i], trap_chain[l + 1]))

    return DiGraph(name=f"B3_exp_leak_trap(F={F})", n=vid, s=s, t=t, edges=edges, is_dag=True)


# ---------------------------------------------------------------------------
# Mechanism M3B_Budget2Dp (and Sorted variant)
# ---------------------------------------------------------------------------

def run_m3b_budget_2dp(G: DiGraph, alpha: float = 2.0, sort_edges: bool = False) -> RunMetrics:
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

        Dp = dist_t[G.s]
        if Dp > 1.0 / alpha:
            queries += 1
            break

        B_phase = min(1.0, 2.0 * Dp)
        if sort_edges:
            phase_adj = [
                sorted(out_adj[u], key=lambda ve: lengths[ve[1]] + dist_t[ve[0]])
                for u in range(G.n)
            ]
            # Count sorting comparisons conservatively as m * log(avg_deg) ~ 2*m
            scanned += m
        else:
            phase_adj = out_adj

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
                adj_u = phase_adj[u]
                advanced = False
                while ptr[u] < len(adj_u):
                    v, eid = adj_u[ptr[u]]
                    scanned += 1
                    if pref + lengths[eid] + dist_t[v] <= B_phase + 1e-15:
                        path_edges.append(eid)
                        stack.append((v, pref + lengths[eid]))
                        advanced = True
                        break
                    ptr[u] += 1
                if not advanced:
                    stack.pop()
                    if path_edges:
                        path_edges.pop()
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

        assert phase_pushed > 0, f"Zero progress in phase {phases}"

    Fstar, _ = dinic_unit_max_flow(G)
    T = sum(x[eid] for eid, (u, v) in enumerate(G.edges) if u == G.s)
    flow_val = T / K
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    assert dist_st > 1.0 / alpha - 1e-9
    tag = "M3B_2Dp_Sort" if sort_edges else "M3B_2Dp"
    return RunMetrics(
        algorithm=f"{tag}(ph={phases})",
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


# ---------------------------------------------------------------------------
# Mechanism M4: Topological Concurrent Fractional Wavefront MWU (Track 2A)
# ---------------------------------------------------------------------------

def run_m4_topo_wavefront_mwu(G: DiGraph, alpha: float = 2.0, max_rounds: int = 400) -> RunMetrics:
    """
    Pure O(m)-per-round topological concurrent wavefront MWU:
    In each round r:
      1. Compute dist_s and dist_t in 2 O(m) topo passes. Stop if dist_t[s] > 1/alpha.
      2. Define corridor edges: dist_s[u] + len[e] + dist_t[v] <= min(1.0, 2.0 * D_p).
      3. Forward topo pass: push feasible unit-capacity preflow starting with excess[s]=deg(s),
         splitting evenly among corridor outgoing edges (capped at capacity 1.0 per edge).
      4. Backward topo pass: cancel excess at every non-t vertex proportionally across
         incoming flow edges, yielding an EXACT conserved feasible fractional s-t flow f^(r)
         supported entirely inside the corridor!
      5. Wait: check actual average path length <len, f^(r)> / |f^(r)| <= 1.0!
         Update x[e] += f_e, len[e] *= 2^(f_e) (so each unit of flow on edge e doubles len[e],
         matching MWU potential: delta_W <= sum_e len[e] * (2^{f_e} - 1) <= sum_e len[e] * f_e <= |f^(r)|!).
    Note: this is fractional (not path-reporting), testing whether concurrent topological
    wavefronts can beat O(sqrt(n)) rounds — AND testing if B3_exp_leak_trap breaks it!
    """
    out_adj, in_adj = G.build_adj()
    topo = G.topo_order()
    rev_topo = list(reversed(topo))
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0.0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))
    INF = float("inf")

    rounds = 0
    scanned = 0
    updates = 0
    output_support = 0

    while rounds < max_rounds:
        rounds += 1
        dist_s = [INF] * G.n
        dist_s[G.s] = 0.0
        for u in topo:
            du = dist_s[u]
            if du == INF:
                continue
            for v, eid in out_adj[u]:
                scanned += 1
                nd = du + lengths[eid]
                if nd < dist_s[v]:
                    dist_s[v] = nd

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

        Dp = dist_t[G.s]
        if Dp > 1.0 / alpha:
            break

        B_phase = min(1.0, 2.0 * Dp)
        # Forward topological pass
        f = [0.0] * m
        inflow = [0.0] * G.n
        inflow[G.s] = float(len(out_adj[G.s]))
        for u in topo:
            if u == G.t or inflow[u] <= 1e-15:
                continue
            adm = []
            for v, eid in out_adj[u]:
                scanned += 1
                if dist_s[u] + lengths[eid] + dist_t[v] <= B_phase + 1e-15:
                    adm.append((v, eid))
            if not adm:
                continue
            # Evenly distribute inflow[u] up to capacity 1 per admissible edge
            rem = inflow[u]
            share = min(1.0, rem / len(adm))
            for v, eid in adm:
                f[eid] = share
                inflow[v] += share

        # Backward topological pullback to enforce exact flow conservation
        outflow = [0.0] * G.n
        for eid, (u, v) in enumerate(G.edges):
            outflow[u] += f[eid]

        for u in rev_topo:
            if u in (G.s, G.t):
                continue
            exc = inflow[u] - outflow[u]
            if exc > 1e-15 and inflow[u] > 1e-15:
                scale = outflow[u] / inflow[u]
                for p, eid in in_adj[u]:
                    scanned += 1
                    if f[eid] > 0.0:
                        dropped = f[eid] * (1.0 - scale)
                        f[eid] *= scale
                        outflow[p] -= dropped
                inflow[u] = outflow[u]

        # Compute actual routed flow value and check weighted length
        val_r = sum(f[eid] for _, eid in out_adj[G.s])
        if val_r <= 1e-12:
            break
        w_cost = sum(lengths[eid] * f[eid] for eid in range(m))
        # Ensure step obeys <len, f> <= val_r (corridor edges could combine to > B_phase if non-tight;
        # rescale step if needed, or report violation!)
        # Actually scale by 1 if w_cost <= val_r else val_r / w_cost
        step_scale = 1.0 if w_cost <= val_r else (val_r / w_cost)
        for eid in range(m):
            fe = f[eid] * step_scale
            if fe > 1e-15:
                x[eid] += fe
                lengths[eid] *= (2.0 ** fe)
                updates += 1
                output_support += 1

    Fstar, _ = dinic_unit_max_flow(G)
    max_x = max(x) if x else 1.0
    denom = max(float(K), max_x)
    T_tot = sum(x[eid] for _, eid in out_adj[G.s])
    flow_val = T_tot / denom
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    status = "OK" if dist_st > 1.0 / alpha - 1e-9 else "TIMEOUT"
    return RunMetrics(
        algorithm=f"M4_Wave(r={rounds},{status})",
        graph_name=G.name,
        n=G.n,
        m=m,
        exact_Fstar=Fstar,
        queries=rounds,
        output_path_edges=output_support,
        scanned_edges=scanned,
        update_ops=updates,
        flow_val=flow_val,
        cut_val=cut_val,
        peak_state_entries=4 * G.n + 3 * m,
    )


def main():
    print("=" * 124)
    print("STAGE R2-1 SPRINT 2 TEST A: M3B_2Dp vs M3B_2Dp_Sort vs M4_Wavefront on Core Benchmarks")
    print("=" * 124)
    print_header()
    suite = [
        make_B1_zigzag(20),
        make_B2_cascading_zigzag(20, k=5),
        make_B3_bottleneck_layered_dag(W=25, D=25, seed=7),
        make_B3_prefix_creep_dag(K_levels=25, W=25),
        make_B3_poison_ladder(40),
        make_B3_dead_end_trap(20),
    ]
    for G in suite:
        print_row(run_m3b_budget_2dp(G, alpha=2.0, sort_edges=False))
        print_row(run_m3b_budget_2dp(G, alpha=2.0, sort_edges=True))
        print_row(run_m4_topo_wavefront_mwu(G, alpha=2.0, max_rounds=200))
        print("-" * 124)

    print()
    print("=" * 124)
    print("STAGE R2-1 SPRINT 2 TEST B: Scaling on Serial-Diamond (W = D = 20 -> 40 -> 80 -> 160)")
    print("=" * 124)
    print_header()
    for s in [20, 40, 80, 160]:
        G = make_B3_hard_serial_diamond(W=s, D=s)
        print_row(run_m3b_budget_2dp(G, alpha=2.0, sort_edges=False))
        print_row(run_m3b_budget_2dp(G, alpha=2.0, sort_edges=True))
        print_row(run_m4_topo_wavefront_mwu(G, alpha=2.0, max_rounds=200))
        print("-" * 124)

    print()
    print("=" * 124)
    print("STAGE R2-1 SPRINT 2 TEST C: Scaling on Exponential-Leak Trap DAG (F = 10 -> 20 -> 40 -> 80)")
    print("=" * 124)
    print_header()
    for F in [10, 20, 40, 80]:
        G = make_B3_dead_end_trap(F)
        print_row(run_m3b_budget_2dp(G, alpha=2.0, sort_edges=False))
        print_row(run_m4_topo_wavefront_mwu(G, alpha=2.0, max_rounds=200))
        print("-" * 124)


if __name__ == "__main__":
    main()
