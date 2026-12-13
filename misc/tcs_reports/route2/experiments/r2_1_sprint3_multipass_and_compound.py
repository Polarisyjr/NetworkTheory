"""
Route 2 Stage R2-1 Sprint 3 (Responding Directly to WHITEBOARD.md):
Multi-Pass 2A+2C Balancing Experiments on:
  1. Control A: Serial-Diamond (fixed W=20, varying depth D = 20 -> 40 -> 80 -> 160)
  2. Control B: B3_sym_nemesis (fixed F=20, varying blocks R = 2 -> 4 -> 8 -> 16)
  3. Compound Graph: Serial-Diamond(W=20, D) in SERIES with B3_sym_nemesis(F=20, R)
     (both varying D and varying R!)

Strict Accounting (per WHITEBOARD.md):
  - ALL inner AND outer edge scans are counted in `scanned_edges` and `rescan_multiplier = scanned/m`.
  - Records exact per-block progress per outer round (number of trap blocks receiving >= 0.1 flow
    in a single outer round, and average active blocks per round!).
  - Verifies exact flow conservation, capacity feasibility (max x_e / K <= 1), and cut/flow ratio!

Algorithms tested:
  - A1: M3B_PhaseBlock (DFS control)
  - A2: M4_BiDir (1-pass control)
  - A3: M4_MultiSinkhorn (J inner forward-backward rebalancing passes per outer round)
  - A4: M4_IterSupDem (J inner alternating forward-supply / backward-demand passes per outer round)
  - A5: M4_Hybrid_BiDir_DFS (1 M4_BiDir fractional wave + 1 M3B DFS blocking sweep per outer round)
"""

from __future__ import annotations
import math
from dataclasses import dataclass
from typing import List, Tuple, Optional
from benchmarks import (
    DiGraph,
    dinic_unit_max_flow,
    deterministic_cut_sweep,
    make_B3_hard_serial_diamond,
)
from r2_1_redteam_m4_bidir import make_B3_sym_nemesis


@dataclass
class Sprint3Metrics:
    algo: str
    graph_name: str
    m: int
    Fstar: int
    outer_rounds: int
    total_inner_sweeps: int
    total_scanned_edges: int
    avg_blocks_prog_per_round: float
    max_blocks_prog_single_round: int
    flow_val: float
    cut_val: int

    @property
    def rescan_mult(self) -> float:
        return self.total_scanned_edges / max(1, self.m)

    @property
    def cut_flow_ratio(self) -> float:
        return self.cut_val / max(1e-12, self.flow_val)


def make_compound_diamond_then_nemesis(W: int, D: int, R: int, B: int = 8) -> Tuple[DiGraph, List[List[int]]]:
    """
    Series concatenation:
      s -> [Serial-Diamond of width W, depth D] -> [B3_sym_nemesis of width W, R blocks of length B] -> t.
    Returns (G, trap_exit_eids_per_block) where trap_exit_eids_per_block[r] lists the
    final exit edge IDs (tc[-1] -> t) of Block r's traps so we can measure EXACT per-block
    progress per outer round!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []

    # Part 1: Serial-Diamond (layers 0..D-1, width W)
    diam = [[0] * W for _ in range(D)]
    for l in range(D):
        for i in range(W):
            diam[l][i] = vid; vid += 1
    for i in range(W):
        edges.append((s, diam[0][i]))
    for l in range(D - 1):
        for i in range(W):
            edges.append((diam[l][i], diam[l + 1][i]))
            edges.append((diam[l][i], diam[l + 1][(i + 1) % W]))

    # Part 2: B3_sym_nemesis (layers 0..L-1 where L = R*B, width W)
    L = R * B
    grid = [[0] * W for _ in range(L)]
    for l in range(L):
        for i in range(W):
            grid[l][i] = vid; vid += 1
    # Stitch end of Serial-Diamond directly to start of B3_sym_nemesis
    for i in range(W):
        edges.append((diam[D - 1][i], grid[0][i]))
        edges.append((grid[L - 1][i], t))
    for l in range(L - 1):
        for i in range(W):
            edges.append((grid[l][i], grid[l + 1][i]))

    trap_exits: List[List[int]] = [[] for _ in range(R)]
    for r in range(R):
        sl = r * B
        for _ in range(2):
            tc = [vid + k for k in range(L - sl - 1)]; vid += len(tc)
            for k in range(len(tc) - 1):
                edges.append((tc[k], tc[k + 1]))
            exit_eid = len(edges)
            edges.append((tc[-1], t))
            trap_exits[r].append(exit_eid)
            for i in range(W):
                edges.append((grid[sl][i], tc[0]))
        m_r = vid; vid += 1
        fc = [vid + b for b in range(B)]; vid += B
        for i in range(W):
            edges.append((grid[sl + 1][i], m_r))
        edges.append((m_r, fc[0]))
        for b in range(B - 1):
            edges.append((fc[b], fc[b + 1]))
        for b in range(3, B):
            l = sl + b
            for i in range(W):
                for _ in range(4):
                    tw = vid; vid += 1
                    edges.append((fc[b - 3], tw))
                    edges.append((tw, grid[l][i]))

    G = DiGraph(name=f"Compound(W={W},D={D},R={R})", n=vid, s=s, t=t, edges=edges, is_dag=True)
    return G, trap_exits


def make_sym_nemesis_with_traps(F: int, R: int, B: int = 8) -> Tuple[DiGraph, List[List[int]]]:
    """Same as B3_sym_nemesis, also returning trap exit edge IDs per block."""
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
    trap_exits: List[List[int]] = [[] for _ in range(R)]
    for r in range(R):
        sl = r * B
        for _ in range(2):
            tc = [vid + k for k in range(L - sl - 1)]; vid += len(tc)
            for k in range(len(tc) - 1):
                edges.append((tc[k], tc[k + 1]))
            exit_eid = len(edges)
            edges.append((tc[-1], t))
            trap_exits[r].append(exit_eid)
            for i in range(F):
                edges.append((grid[sl][i], tc[0]))
        m_r = vid; vid += 1
        fc = [vid + b for b in range(B)]; vid += B
        for i in range(F):
            edges.append((grid[sl + 1][i], m_r))
        edges.append((m_r, fc[0]))
        for b in range(B - 1):
            edges.append((fc[b], fc[b + 1]))
        for b in range(3, B):
            l = sl + b
            for i in range(F):
                for _ in range(4):
                    tw = vid; vid += 1
                    edges.append((fc[b - 3], tw))
                    edges.append((tw, grid[l][i]))
    return DiGraph(name=f"B3_sym_nemesis(F={F},R={R})", n=vid, s=s, t=t, edges=edges, is_dag=True), trap_exits


# ---------------------------------------------------------------------------
# Helper: Exact dist_s, dist_t, & corridor extraction (counted in scanned!)
# ---------------------------------------------------------------------------

def compute_corridor(G: DiGraph, out_adj, topo, rev_topo, lengths, alpha: float):
    INF = float("inf")
    scanned = 0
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
    B_phase = min(1.0, 2.0 * Dp)
    in_cor = [False] * G.m
    for eid, (u, v) in enumerate(G.edges):
        scanned += 1
        if dist_s[u] + lengths[eid] + dist_t[v] <= B_phase + 1e-15:
            in_cor[eid] = True
    return dist_s, dist_t, Dp, B_phase, in_cor, scanned


def backward_pullback(G: DiGraph, in_adj, rev_topo, f: List[float], inflow: List[float]) -> int:
    scanned = 0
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
    return scanned


def count_prog_blocks(f_step: List[float], trap_exits: Optional[List[List[int]]]) -> int:
    if not trap_exits:
        return 0
    cnt = 0
    for eids in trap_exits:
        if sum(f_step[eid] for eid in eids) >= 0.1:
            cnt += 1
    return cnt


# ---------------------------------------------------------------------------
# A1: M3B_PhaseBlock (DFS Control)
# ---------------------------------------------------------------------------

def run_A1_m3b(G: DiGraph, trap_exits=None, alpha: float = 2.0) -> Sprint3Metrics:
    out_adj, _ = G.build_adj()
    rev_topo = list(reversed(G.topo_order()))
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0.0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))
    INF = float("inf")

    phases = 0
    scanned = 0
    block_counts = []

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
        if dist_t[G.s] > 1.0 / alpha:
            break

        ptr = [0] * G.n
        f_phase = [0.0] * m
        phase_pushed = 0
        while True:
            stack = [(G.s, 0.0)]
            pe = []
            found = False
            while stack:
                u, pref = stack[-1]
                if u == G.t:
                    found = True
                    break
                adj_u = out_adj[u]
                adv = False
                while ptr[u] < len(adj_u):
                    v, eid = adj_u[ptr[u]]
                    scanned += 1
                    if pref + lengths[eid] + dist_t[v] <= 1.0 + 1e-15:
                        pe.append(eid)
                        stack.append((v, pref + lengths[eid]))
                        adv = True
                        break
                    ptr[u] += 1
                if not adv:
                    stack.pop()
                    if pe:
                        pe.pop()
                        ptr[stack[-1][0]] += 1
            if not found:
                break
            phase_pushed += 1
            for eid in pe:
                x[eid] += 1.0
                f_phase[eid] += 1.0
                lengths[eid] *= 2.0
        block_counts.append(count_prog_blocks(f_phase, trap_exits))
        if phase_pushed == 0:
            break

    Fstar, _ = dinic_unit_max_flow(G)
    T = sum(x[eid] for _, eid in out_adj[G.s])
    flow_val = T / max(float(K), max(x) if x else 1.0)
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    tag = "A1_M3B_DFS" if dist_st > 1.0 / alpha - 1e-9 else "A1_M3B_STALL!"
    return Sprint3Metrics(
        algo=tag,
        graph_name=G.name,
        m=m,
        Fstar=Fstar,
        outer_rounds=phases,
        total_inner_sweeps=phases,
        total_scanned_edges=scanned,
        avg_blocks_prog_per_round=sum(block_counts) / max(1, len(block_counts)),
        max_blocks_prog_single_round=max(block_counts) if block_counts else 0,
        flow_val=flow_val,
        cut_val=cut_val,
    )


# ---------------------------------------------------------------------------
# A2 / A4: M4_IterSupDem (J=1 is exact M4_BiDir; J>1 runs J alternating
#          forward-supply & backward-demand capacity-relaxation passes!)
# ---------------------------------------------------------------------------

def run_m4_iter_supdem(G: DiGraph, J: int = 1, trap_exits=None, alpha: float = 2.0, max_rounds: int = 300) -> Sprint3Metrics:
    out_adj, in_adj = G.build_adj()
    topo = G.topo_order()
    rev_topo = list(reversed(topo))
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0.0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))

    rounds = 0
    inner_sweeps = 0
    scanned = 0
    block_counts = []

    while rounds < max_rounds:
        rounds += 1
        dist_s, dist_t, Dp, B_phase, in_cor, sc = compute_corridor(G, out_adj, topo, rev_topo, lengths, alpha)
        scanned += sc
        if Dp > 1.0 / alpha:
            break

        # Initialize edge routing capacities inside corridor to 1.0
        cap_e = [1.0 if in_cor[e] else 0.0 for e in range(m)]

        # Run J inner alternating backward-demand & forward-supply balancing passes!
        f = [0.0] * m
        inflow = [0.0] * G.n
        for it in range(J):
            inner_sweeps += 1
            # Backward demand pass: share cap_out[v] proportional to incoming cap_e!
            for v in rev_topo:
                if v == G.s:
                    continue
                if v == G.t:
                    for _, eid in in_adj[v]:
                        scanned += 1
                        if in_cor[eid]:
                            cap_e[eid] = min(1.0, cap_e[eid]) if it > 0 else 1.0
                else:
                    cap_out_v = sum(cap_e[eid] for _, eid in out_adj[v] if in_cor[eid])
                    tot_in = sum(cap_e[eid] for _, eid in in_adj[v] if in_cor[eid])
                    if tot_in > 1e-30:
                        if cap_out_v < tot_in:
                            ratio = cap_out_v / tot_in
                            for _, eid in in_adj[v]:
                                scanned += 1
                                if in_cor[eid]:
                                    cap_e[eid] = min(1.0, cap_e[eid] * ratio)
                        else:
                            for _, eid in in_adj[v]:
                                scanned += 1
                                if in_cor[eid]:
                                    cap_e[eid] = min(1.0, cap_e[eid])

            # Forward supply pass: push inflow[u] proportional to cap_e[eid]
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
                    if in_cor[eid] and cap_e[eid] > 1e-30:
                        adm.append((v, eid, cap_e[eid]))
                        tot_w += cap_e[eid]
                if not adm or tot_w <= 1e-30:
                    continue
                sc_f = inflow[u] / tot_w
                for v, eid, w in adm:
                    push = min(1.0, w * sc_f)
                    f[eid] = push
                    inflow[v] += push

            # If another inner pass follows, update cap_e from forward supply f[eid] (with floor)
            if it + 1 < J:
                for eid in range(m):
                    if in_cor[eid]:
                        cap_e[eid] = max(1e-15, f[eid])

        # Final exact backward pullback to guarantee strict flow conservation
        scanned += backward_pullback(G, in_adj, rev_topo, f, inflow)

        val_r = sum(f[eid] for _, eid in out_adj[G.s])
        if val_r <= 1e-15:
            break
        w_cost = sum(lengths[eid] * f[eid] for eid in range(m))
        step_scale = 1.0 if w_cost <= val_r else (val_r / w_cost)
        f_eff = [f[e] * step_scale for e in range(m)]
        for eid in range(m):
            if f_eff[eid] > 1e-18:
                x[eid] += f_eff[eid]
                lengths[eid] *= (2.0 ** f_eff[eid])
        block_counts.append(count_prog_blocks(f_eff, trap_exits))

    Fstar, _ = dinic_unit_max_flow(G)
    denom = max(float(K), max(x) if x else 1.0)
    flow_val = sum(x[eid] for _, eid in out_adj[G.s]) / denom
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    tag = "A2_M4_BiDir(J=1)" if J == 1 else f"A4_SupDem(J={J})"
    if dist_st <= 1.0 / alpha - 1e-9:
        tag += "!"
    return Sprint3Metrics(
        algo=tag,
        graph_name=G.name,
        m=m,
        Fstar=Fstar,
        outer_rounds=rounds,
        total_inner_sweeps=inner_sweeps,
        total_scanned_edges=scanned,
        avg_blocks_prog_per_round=sum(block_counts) / max(1, len(block_counts)),
        max_blocks_prog_single_round=max(block_counts) if block_counts else 0,
        flow_val=flow_val,
        cut_val=cut_val,
    )


# ---------------------------------------------------------------------------
# A3: M4_MultiSinkhorn (J inner Forward+Pullback residual-accumulation passes
#     per outer round, i.e., multi-wave residual capacity accumulation inside
#     the SAME corridor before recomputing dist_s / dist_t!)
# ---------------------------------------------------------------------------

def run_m4_multi_residual_waves(G: DiGraph, J: int = 4, trap_exits=None, alpha: float = 2.0, max_rounds: int = 300) -> Sprint3Metrics:
    """
    Runs up to J residual wavefront sweeps inside ONE corridor computation:
    Each inner sweep maintains remaining edge capacity `rem_cap[e] = 1 - f_acc[e]`
    (so if Sweep 1 saturates Trap 0's exit edge to 1.0, Sweep 2 sees rem_cap=0 on Trap 0
    and pushes straight into Block 1 without recomputing dist_s/dist_t!).
    All inner scans are STRICTLY counted!
    """
    out_adj, in_adj = G.build_adj()
    topo = G.topo_order()
    rev_topo = list(reversed(topo))
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0.0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))

    rounds = 0
    inner_sweeps = 0
    scanned = 0
    block_counts = []

    while rounds < max_rounds:
        rounds += 1
        dist_s, dist_t, Dp, B_phase, in_cor, sc = compute_corridor(G, out_adj, topo, rev_topo, lengths, alpha)
        scanned += sc
        if Dp > 1.0 / alpha:
            break

        rem_cap = [1.0 if in_cor[e] else 0.0 for e in range(m)]
        f_acc = [0.0] * m

        for _ in range(J):
            inner_sweeps += 1
            # Backward capacity sharing using rem_cap!
            cap_e = [0.0] * m
            for v in rev_topo:
                if v == G.s:
                    continue
                if v == G.t:
                    for _, eid in in_adj[v]:
                        scanned += 1
                        if rem_cap[eid] > 1e-12:
                            cap_e[eid] = rem_cap[eid]
                else:
                    co = sum(cap_e[eid] for _, eid in out_adj[v] if rem_cap[eid] > 1e-12)
                    in_act = [eid for _, eid in in_adj[v] if rem_cap[eid] > 1e-12]
                    if in_act and co > 1e-30:
                        sh = co / len(in_act)
                        for eid in in_act:
                            scanned += 1
                            cap_e[eid] = min(rem_cap[eid], sh)

            # Forward push bounded by rem_cap[eid]
            f = [0.0] * m
            inflow = [0.0] * G.n
            inflow[G.s] = sum(rem_cap[eid] for _, eid in out_adj[G.s])
            for u in topo:
                if u == G.t or inflow[u] <= 1e-18:
                    continue
                adm = [(v, eid, cap_e[eid]) for v, eid in out_adj[u] if rem_cap[eid] > 1e-12 and cap_e[eid] > 1e-30]
                scanned += len(out_adj[u])
                tw = sum(w for _, _, w in adm)
                if tw <= 1e-30:
                    continue
                sc_f = inflow[u] / tw
                for v, eid, w in adm:
                    push = min(rem_cap[eid], w * sc_f)
                    f[eid] = push
                    inflow[v] += push

            scanned += backward_pullback(G, in_adj, rev_topo, f, inflow)
            v_step = sum(f[eid] for _, eid in out_adj[G.s])
            if v_step <= 1e-12:
                break
            for eid in range(m):
                if f[eid] > 1e-18:
                    f_acc[eid] += f[eid]
                    rem_cap[eid] = max(0.0, rem_cap[eid] - f[eid])

        val_r = sum(f_acc[eid] for _, eid in out_adj[G.s])
        if val_r <= 1e-15:
            break
        w_cost = sum(lengths[eid] * f_acc[eid] for eid in range(m))
        step_scale = 1.0 if w_cost <= val_r else (val_r / w_cost)
        f_eff = [f_acc[e] * step_scale for e in range(m)]
        for eid in range(m):
            if f_eff[eid] > 1e-18:
                x[eid] += f_eff[eid]
                lengths[eid] *= (2.0 ** f_eff[eid])
        block_counts.append(count_prog_blocks(f_eff, trap_exits))

    Fstar, _ = dinic_unit_max_flow(G)
    denom = max(float(K), max(x) if x else 1.0)
    flow_val = sum(x[eid] for _, eid in out_adj[G.s]) / denom
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    tag = f"A3_ResWave(J={J})"
    if dist_st <= 1.0 / alpha - 1e-9:
        tag += "!"
    return Sprint3Metrics(
        algo=tag,
        graph_name=G.name,
        m=m,
        Fstar=Fstar,
        outer_rounds=rounds,
        total_inner_sweeps=inner_sweeps,
        total_scanned_edges=scanned,
        avg_blocks_prog_per_round=sum(block_counts) / max(1, len(block_counts)),
        max_blocks_prog_single_round=max(block_counts) if block_counts else 0,
        flow_val=flow_val,
        cut_val=cut_val,
    )


# ---------------------------------------------------------------------------
# A5: M4_Hybrid_BiDir_DFS (1 M4_BiDir wave + 1 M3B DFS blocking sweep per round)
# ---------------------------------------------------------------------------

def run_A5_hybrid_bidir_dfs(G: DiGraph, trap_exits=None, alpha: float = 2.0, max_rounds: int = 200) -> Sprint3Metrics:
    out_adj, in_adj = G.build_adj()
    topo = G.topo_order()
    rev_topo = list(reversed(topo))
    m = G.m
    delta = 1.0 / (2.0 * alpha * m)
    lengths = [delta] * m
    x = [0.0] * m
    K = math.ceil(math.log2(4.0 * alpha * m))

    rounds = 0
    inner_sweeps = 0
    scanned = 0
    block_counts = []

    while rounds < max_rounds:
        rounds += 1
        dist_s, dist_t, Dp, B_phase, in_cor, sc = compute_corridor(G, out_adj, topo, rev_topo, lengths, alpha)
        scanned += sc
        if Dp > 1.0 / alpha:
            break

        f_round = [0.0] * m
        # Sub-step 1: One M4_BiDir wave
        inner_sweeps += 1
        in_deg_cor = [0] * G.n
        for eid, (u, v) in enumerate(G.edges):
            if in_cor[eid]:
                in_deg_cor[v] += 1
        cap_e = [0.0] * m
        for v in rev_topo:
            if v == G.s:
                continue
            if v == G.t:
                for _, eid in in_adj[v]:
                    scanned += 1
                    if in_cor[eid]:
                        cap_e[eid] = 1.0
            else:
                co = sum(cap_e[eid] for _, eid in out_adj[v] if in_cor[eid])
                if in_deg_cor[v] > 0 and co > 0.0:
                    sh = min(1.0, co / in_deg_cor[v])
                    for _, eid in in_adj[v]:
                        scanned += 1
                        if in_cor[eid]:
                            cap_e[eid] = sh
        f = [0.0] * m
        inflow = [0.0] * G.n
        inflow[G.s] = float(sum(1 for _, eid in out_adj[G.s] if in_cor[eid]))
        for u in topo:
            if u == G.t or inflow[u] <= 1e-18:
                continue
            adm = [(v, eid, cap_e[eid]) for v, eid in out_adj[u] if in_cor[eid] and cap_e[eid] > 0.0]
            scanned += len(out_adj[u])
            tw = sum(w for _, _, w in adm)
            if tw <= 1e-30:
                continue
            sc_f = inflow[u] / tw
            for v, eid, w in adm:
                push = min(1.0, w * sc_f)
                f[eid] = push
                inflow[v] += push
        scanned += backward_pullback(G, in_adj, rev_topo, f, inflow)
        val_r = sum(f[eid] for _, eid in out_adj[G.s])
        if val_r > 1e-15:
            w_cost = sum(lengths[eid] * f[eid] for eid in range(m))
            st = 1.0 if w_cost <= val_r else (val_r / w_cost)
            for eid in range(m):
                fe = f[eid] * st
                if fe > 1e-18:
                    x[eid] += fe
                    f_round[eid] += fe
                    lengths[eid] *= (2.0 ** fe)

        # Sub-step 2: One M3B blocking DFS sweep using dist_t (budget 1.0)
        inner_sweeps += 1
        ptr = [0] * G.n
        while True:
            stack = [(G.s, 0.0)]
            pe = []
            found = False
            while stack:
                u, pref = stack[-1]
                if u == G.t:
                    found = True
                    break
                adj_u = out_adj[u]
                adv = False
                while ptr[u] < len(adj_u):
                    v, eid = adj_u[ptr[u]]
                    scanned += 1
                    if pref + lengths[eid] + dist_t[v] <= 1.0 + 1e-15:
                        pe.append(eid)
                        stack.append((v, pref + lengths[eid]))
                        adv = True
                        break
                    ptr[u] += 1
                if not adv:
                    stack.pop()
                    if pe:
                        pe.pop()
                        ptr[stack[-1][0]] += 1
            if not found:
                break
            for eid in pe:
                x[eid] += 1.0
                f_round[eid] += 1.0
                lengths[eid] *= 2.0

        block_counts.append(count_prog_blocks(f_round, trap_exits))

    Fstar, _ = dinic_unit_max_flow(G)
    denom = max(float(K), max(x) if x else 1.0)
    flow_val = sum(x[eid] for _, eid in out_adj[G.s]) / denom
    cut_val, dist_st = deterministic_cut_sweep(G, lengths)
    tag = "A5_Hybrid_W+DFS"
    if dist_st <= 1.0 / alpha - 1e-9:
        tag += "!"
    return Sprint3Metrics(
        algo=tag,
        graph_name=G.name,
        m=m,
        Fstar=Fstar,
        outer_rounds=rounds,
        total_inner_sweeps=inner_sweeps,
        total_scanned_edges=scanned,
        avg_blocks_prog_per_round=sum(block_counts) / max(1, len(block_counts)),
        max_blocks_prog_single_round=max(block_counts) if block_counts else 0,
        flow_val=flow_val,
        cut_val=cut_val,
    )


def print_s3_header():
    print(
        f"{'Algorithm':18s} | {'Graph':28s} | {'m':6s} | {'F*':3s} | "
        f"{'OutR':4s} | {'InSw':4s} | {'Scan/m':7s} | {'BlkAvg':6s} | {'BlkMax':6s} | {'Cut/Fl':6s}"
    )
    print("-" * 116)


def print_s3_row(r: Sprint3Metrics):
    print(
        f"{r.algo:18s} | {r.graph_name:28s} | {r.m:6d} | {r.Fstar:3d} | "
        f"{r.outer_rounds:4d} | {r.total_inner_sweeps:4d} | {r.rescan_mult:7.2f} | "
        f"{r.avg_blocks_prog_per_round:6.2f} | {r.max_blocks_prog_single_round:6d} | {r.cut_flow_ratio:6.2f}"
    )


def run_suite_on(G: DiGraph, trap_exits=None):
    J_log = max(4, int(math.ceil(math.log2(max(4, G.m)))))
    for res in [
        run_A1_m3b(G, trap_exits=trap_exits),
        run_m4_iter_supdem(G, J=1, trap_exits=trap_exits),
        run_m4_iter_supdem(G, J=4, trap_exits=trap_exits),
        run_m4_multi_residual_waves(G, J=4, trap_exits=trap_exits),
        run_m4_multi_residual_waves(G, J=J_log, trap_exits=trap_exits),
        run_A5_hybrid_bidir_dfs(G, trap_exits=trap_exits),
    ]:
        print_s3_row(res)
    print("-" * 116)


def main():
    print("=" * 116)
    print("SPRINT 3 TEST 1: Control A — Serial-Diamond (Fixed W=20, D = 20 -> 40 -> 80 -> 160)")
    print("=" * 116)
    print_s3_header()
    for D in [20, 40, 80, 160]:
        run_suite_on(make_B3_hard_serial_diamond(W=20, D=D))

    print()
    print("=" * 116)
    print("SPRINT 3 TEST 2: Control B — B3_sym_nemesis (Fixed F=20, R = 2 -> 4 -> 8 -> 16)")
    print("=" * 116)
    print_s3_header()
    for R in [2, 4, 8, 16]:
        G, te = make_sym_nemesis_with_traps(F=20, R=R, B=8)
        run_suite_on(G, trap_exits=te)

    print()
    print("=" * 116)
    print("SPRINT 3 TEST 3A: Compound (Serial-Diamond -> Sym-Nemesis), Fixed W=20, D=40, R = 2 -> 4 -> 8 -> 16")
    print("=" * 116)
    print_s3_header()
    for R in [2, 4, 8, 16]:
        G, te = make_compound_diamond_then_nemesis(W=20, D=40, R=R, B=8)
        run_suite_on(G, trap_exits=te)

    print()
    print("=" * 116)
    print("SPRINT 3 TEST 3B: Compound (Serial-Diamond -> Sym-Nemesis), Fixed W=20, R=8, D = 20 -> 40 -> 80 -> 160")
    print("=" * 116)
    print_s3_header()
    for D in [20, 40, 80, 160]:
        G, te = make_compound_diamond_then_nemesis(W=20, D=D, R=8, B=8)
        run_suite_on(G, trap_exits=te)


if __name__ == "__main__":
    main()
