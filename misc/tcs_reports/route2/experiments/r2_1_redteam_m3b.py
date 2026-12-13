"""
Route 2 Stage R2-1 Red-Team Experiment:
1. Construct the explicit adversarial Heavy-Prefix Funnel DAG (`B3_heavy_funnel`)
   designed to break M3B_PhaseBlock by poisoning ptr[u*] with a heavy prefix before
   light prefixes arrive, forcing Omega(F) phases!
2. Test whether M3B_PhaseBlock really degrades to Omega(F) phases (Omega(m * F) work)
   on B3_heavy_funnel!
3. Also test M3B_PhaseBlock + Reduced-Cost / Prefix-Guard variants on B3_heavy_funnel
   and B3_hard_serial_diamond to see if the Reason-3 counterexample also triggers!
"""

from __future__ import annotations
import math
from typing import List, Tuple
from benchmarks import DiGraph, dinic_unit_max_flow, deterministic_cut_sweep
from r2_1_mtpo_diagnostics import (
    run_mech3a_threshold_dfs_lazy_lb,
    run_mech3b_phase_blocking_mwu,
    print_header,
    print_row,
)


def make_B3_heavy_funnel_adversary(F: int) -> DiGraph:
    """
    Adversarial DAG designed specifically to break M3B_PhaseBlock!
    Structure:
      - Hub u* in the middle.
      - From s to u*:
          * Heavy prefix chain A of length L_A = 6*F (placed FIRST in s's adj list!)
          * F parallel light prefix chains B_0..B_{F-1} of length 2 each (placed AFTER A!)
      - From u* to t:
          * F parallel suffix chains Q_0..Q_{F-1} of strictly increasing lengths
            L(Q_i) = 1 + 2*i (wait: to keep m = O(F^2), L(Q_i) = F + 4*i, or staggered
            by 1 hop so each phase saturates only O(1) suffixes via A and poisons the rest!)
    WAIT: in M3B_PhaseBlock, budget is FIXED at 1.0, and initially delta = 1/(2*alpha*m),
    so initially ALL paths have length << 1!
    To trigger poisoning near budget 1.0, we add a thin bottleneck edge on A or make
    F parallel heavy prefixes whose lengths grow right up to the threshold 1.0 when
    the first suffix Q_0 saturates!
    Even better: let's build BOTH:
      (a) Staggered-Length Funnel DAG (F light prefixes + F staggered heavy prefixes + F staggered suffixes)
      (b) Multi-Hop Staggered Cascade (chaining F hubs so each phase only advances by 1 suffix!)
    """
    s, t = 0, 1
    u_star = 2
    vid = 3
    edges: List[Tuple[int, int]] = []

    def add_chain(u: int, v: int, hops: int):
        nonlocal vid
        prev = u
        for _ in range(hops - 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, v))

    # 1. Heavy prefix chains A_0..A_{F-1} FIRST in out_adj[s] (lengths ~ 4F to 8F)
    # Wait: keep total edges O(F^2) by using a single spine of length 6F with shortcuts to u*!
    spine = [s]
    for _ in range(6 * F):
        spine.append(vid); vid += 1
        edges.append((spine[-2], spine[-1]))
    # Connect spine nodes from LONGEST first to u* so out_adj[s] goes into the spine FIRST!
    for k in range(F):
        idx = 6 * F - 4 * k
        if idx >= 1:
            edges.append((spine[idx], u_star))

    # 2. F light parallel prefixes B_0..B_{F-1} of length 2 (AFTER spine in out_adj[s]!)
    for _ in range(F):
        add_chain(s, u_star, 2)

    # 3. F parallel suffixes Q_0..Q_{F-1} from u* to t of staggered lengths 2, 4, 6, ..., 2F
    for i in range(F):
        add_chain(u_star, t, 2 * (i + 1))

    return DiGraph(name=f"B3_heavy_funnel(F={F})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def run_mech3c_doubling_scale_phase_block(G: DiGraph, alpha: float = 4.0) -> tuple:
    """
    Variant M3C: Phase-p uses budget = 4 * D_p (capped at 1.0) AND prefix-tightness
    guard `pref + len[e] <= 2 * dist_s[v]` (the exact variant we analyzed!).
    Tests whether Reason 3 causes extra phases on B3_heavy_funnel & Serial-Diamond!
    """
    out_adj, _ = G.build_adj()
    topo = G.topo_order()
    rev_topo = list(reversed(topo))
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
    reason3_fires = 0

    while True:
        phases += 1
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
            queries += 1
            break

        B_phase = min(1.0, 4.0 * Dp)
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
                advanced = False
                while ptr[u] < len(adj_u):
                    v, eid = adj_u[ptr[u]]
                    scanned += 1
                    npref = pref + lengths[eid]
                    if npref + dist_t[v] <= B_phase + 1e-15:
                        if npref <= 2.0 * dist_s[v] + 1e-15:
                            path_edges.append(eid)
                            stack.append((v, npref))
                            advanced = True
                            break
                        else:
                            reason3_fires += 1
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

        assert phase_pushed > 0, f"Zero progress in phase {phases} (Dp={Dp})"

    Fstar, _ = dinic_unit_max_flow(G)
    T = sum(x[eid] for eid, (u, v) in enumerate(G.edges) if u == G.s)
    flow_val = T / K
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    assert dist_st > 1.0 / alpha - 1e-9
    from benchmarks import RunMetrics
    rm = RunMetrics(
        algorithm=f"M3C_Guard(ph={phases})",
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
    return rm, phases, reason3_fires


def main():
    print("=" * 124)
    print("RED-TEAM TEST: Heavy-Prefix Funnel DAG vs M3A / M3B / M3C (F = 10 -> 20 -> 40 -> 80)")
    print("=" * 124)
    print_header()
    for F in [10, 20, 40, 80]:
        G = make_B3_heavy_funnel_adversary(F)
        print_row(run_mech3a_threshold_dfs_lazy_lb(G, alpha=2.0))
        print_row(run_mech3b_phase_blocking_mwu(G, alpha=2.0))
        rm_c, ph_c, r3 = run_mech3c_doubling_scale_phase_block(G, alpha=4.0)
        print_row(rm_c)
        print(f"    -> M3C details: phases={ph_c}, reason3_fires={r3}")
        print("-" * 124)


if __name__ == "__main__":
    main()
