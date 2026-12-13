"""
Route 2 Stage R2-1 Sprint 2B:
Testing M4_BiDirCap_Wave (Backward Capacity-Sharing + Forward Proportional Wavefront +
Backward Pullback) across:
  1. All standard benchmarks (B1, B2, B3, B3-Creep, B3-Poison)
  2. Serial-Diamond scaling up to W=D=160 (m=51,200)
  3. B3_serial_exp_leak (R = 2 -> 4 -> 8 -> 16) [the nuclear killer of M4_Wave!]
  4. B3_combined_diamond_leak (Serial-Diamond + Serial-Exp-Leak simultaneously!)
  5. B3_in_deg_dilution_trap [BRAND-NEW red-team graph crafted to kill M4_BiDirCap_Wave
     by flooding true-path vertices with fake incoming edges from a capacity-1 bottleneck!]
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
from r2_1_redteam_m4_wavefront import make_B3_serial_exp_leak


def make_B3_in_deg_dilution_trap(F: int, R: int, B: int = 8) -> DiGraph:
    """
    Red-team graph specifically crafted to kill M4_BiDirCap_Wave!
    Take B3_serial_exp_leak(F, R, B), AND add a single capacity-1 upstream fake source
    chain `fake[0..L-1]` fed by ONE edge `(s -> fake[0])`.
    At every layer l, connect `fake[l]` via `k_fake` parallel 2-hop twigs into every
    true-path node `grid[l+1][i]`, inflating in_deg(grid[l+1][i]) so backward capacity-sharing
    dilutes cap_edge on true edges exponentially while leak edges stay undiluted!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L = R * B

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

    # R serial capacity-1 trap chains T_0 .. T_{R-1}
    for r in range(R):
        start_l = r * B
        t_nodes = {}
        for l in range(start_l + 1, L):
            t_nodes[l] = vid; vid += 1
        for l in range(start_l + 1, L - 1):
            edges.append((t_nodes[l], t_nodes[l + 1]))
        if L - 1 in t_nodes:
            edges.append((t_nodes[L - 1], t))
        for b in range(B):
            l = start_l + b
            if l + 1 < L:
                for i in range(F):
                    edges.append((grid[l][i], t_nodes[l + 1]))

    # Capacity-1 fake-indegree amplifier chain!
    # s -> fake_root (cap 1!) -> fake_layer[0] -> ... -> fake_layer[L-1]
    # Wait: to keep exact path length matching (so fake edges are INSIDE the 2*D_p corridor!),
    # fake_layer[l] is at distance l+1 from s; connect fake_layer[l-1] -> twig -> grid[l+1][i]
    # (distance l+2 = exact distance of grid[l+1][i]!).
    fake = [vid + l for l in range(L)]
    vid += L
    edges.append((s, fake[0]))
    for l in range(L - 1):
        edges.append((fake[l], fake[l + 1]))
    # Add 4 fake twigs per true node at each layer l >= 2 (still sparse: +8 edges per grid node!)
    for l in range(2, L):
        for i in range(F):
            for _ in range(4):
                tw = vid; vid += 1
                edges.append((fake[l - 2], tw))
                edges.append((tw, grid[l][i]))

    return DiGraph(name=f"B3_indeg_dilute(F={F},R={R})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def run_m4_bidircap_wave_mwu(G: DiGraph, alpha: float = 2.0, max_rounds: int = 300) -> RunMetrics:
    """
    M4_BiDirCap_Wave:
    In each round r:
      1. Compute dist_s, dist_t in 2 O(m) topo passes. Stop if dist_t[s] > 1/alpha.
      2. Corridor E_p = {e=(u,v) : dist_s[u] + len[e] + dist_t[v] <= min(1.0, 2.0 * D_p)}.
      3. Backward capacity-sharing pass (1 O(m) rev-topo pass):
           cap_out[t] = INF;
           for v in rev_topo:
             cap_out[v] = sum_{e=(v,w) in E_p} cap_e[e]
             share_in = min(1.0, cap_out[v] / in_deg_cor(v))
             for (u, e) in in_cor[v]: cap_e[e] = share_in
      4. Forward topological pass (1 O(m) topo pass):
           Split inflow[u] across outgoing corridor edges PROPORTIONAL to cap_e[e],
           each capped at 1.0 (iterating 1 water-filling pass or simple cap-proportional).
      5. Backward pullback pass (1 O(m) rev-topo pass) to enforce exact conservation.
      6. Update x[e] += f_e, len[e] *= 2^(f_e).
    Total cost per round: EXACTLY O(m) (5 linear passes, zero DFS, zero backtracking!).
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
        in_cor = [False] * m
        in_deg_cor = [0] * G.n
        for eid, (u, v) in enumerate(G.edges):
            scanned += 1
            if dist_s[u] + lengths[eid] + dist_t[v] <= B_phase + 1e-15:
                in_cor[eid] = True
                in_deg_cor[v] += 1

        # 3. Backward capacity-sharing pass
        cap_e = [0.0] * m
        for v in rev_topo:
            if v == G.s:
                continue
            if v == G.t:
                for p, eid in in_adj[v]:
                    scanned += 1
                    if in_cor[eid]:
                        cap_e[eid] = 1.0
            else:
                cap_out_v = 0.0
                for w, eid in out_adj[v]:
                    if in_cor[eid]:
                        cap_out_v += cap_e[eid]
                if in_deg_cor[v] > 0 and cap_out_v > 0.0:
                    share = min(1.0, cap_out_v / in_deg_cor[v])
                    for p, eid in in_adj[v]:
                        scanned += 1
                        if in_cor[eid]:
                            cap_e[eid] = share

        # 4. Forward proportional pass (proportional to cap_e[eid], capped at 1.0)
        f = [0.0] * m
        inflow = [0.0] * G.n
        inflow[G.s] = float(sum(1 for _, eid in out_adj[G.s] if in_cor[eid]))
        for u in topo:
            if u == G.t or inflow[u] <= 1e-18:
                continue
            adm = []
            tot_w = 0.0
            for v, eid in out_adj[u]:
                scanned += 1
                if in_cor[eid] and cap_e[eid] > 0.0:
                    adm.append((v, eid, cap_e[eid]))
                    tot_w += cap_e[eid]
            if not adm or tot_w <= 1e-30:
                continue
            rem = inflow[u]
            # Proportional split capped at 1.0 (2-pass water-filling if any edge hits 1.0)
            scale = rem / tot_w
            for v, eid, w in adm:
                push = min(1.0, w * scale)
                f[eid] = push
                inflow[v] += push

        # 5. Backward pullback pass
        outflow = [0.0] * G.n
        for eid, (u, v) in enumerate(G.edges):
            outflow[u] += f[eid]

        for u in rev_topo:
            if u in (G.s, G.t):
                continue
            exc = inflow[u] - outflow[u]
            if exc > 1e-18 and inflow[u] > 1e-18:
                scale = outflow[u] / inflow[u]
                for p, eid in in_adj[u]:
                    scanned += 1
                    if f[eid] > 0.0:
                        dropped = f[eid] * (1.0 - scale)
                        f[eid] *= scale
                        outflow[p] -= dropped
                inflow[u] = outflow[u]

        val_r = sum(f[eid] for _, eid in out_adj[G.s])
        if val_r <= 1e-15:
            break
        w_cost = sum(lengths[eid] * f[eid] for eid in range(m))
        step_scale = 1.0 if w_cost <= val_r else (val_r / w_cost)
        for eid in range(m):
            fe = f[eid] * step_scale
            if fe > 1e-18:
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
        algorithm=f"M4_BiDir(r={rounds},{status})",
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
        peak_state_entries=5 * G.n + 4 * m,
    )


def main():
    print("=" * 124)
    print("TEST 1: M4_BiDirCap_Wave on Serial-Diamond (W=D=20..160) & Serial-Exp-Leak (R=2..16)")
    print("=" * 124)
    print_header()
    for s in [20, 40, 80, 160]:
        print_row(run_m4_bidircap_wave_mwu(make_B3_hard_serial_diamond(s, s), alpha=2.0))
    print("-" * 124)
    for R in [2, 4, 8, 16]:
        print_row(run_m4_bidircap_wave_mwu(make_B3_serial_exp_leak(F=20, R=R, B=12), alpha=2.0))
    print("-" * 124)

    print()
    print("=" * 124)
    print("TEST 2: RED-TEAM AGAINST M4_BiDirCap_Wave — B3_in_deg_dilution_trap (R = 2 -> 4 -> 8 -> 16)")
    print("=" * 124)
    print_header()
    for R in [2, 4, 8, 16]:
        print_row(run_m4_bidircap_wave_mwu(make_B3_in_deg_dilution_trap(F=20, R=R, B=8), alpha=2.0, max_rounds=300))
    print("-" * 124)


if __name__ == "__main__":
    main()
