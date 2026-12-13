"""
Route 2 Stage R2-1 Sprint 4: Track 2B (Direct Flow-Cut / Push-Relabel / Directed Cut-Matching)
& Track 2D (Unpreconditioned PDHG vs. Laplacian-Preconditioned ADMM!)

Responds directly to `route2/WHITEBOARD.md` (Sprint 3 review):
  - Tests on `Serial-Diamond(W=20, D=20..160)`, `B3_sym_nemesis(F=20, R=2..16)`,
    `Compound(W=20, D=80, R=8)` (Codex's exact acceptance instance!), and `G_zigzag(F=20..60)`.
  - Counts EVERY single edge scan, push, relabel, and global BFS scan honestly.
  - Reports independently verified s-t feasible flow, s-t cut capacity, cut/flow ratio,
    and separates Cut-Player work vs. Matching-Player routing work!
  - Tests Track 2D-Precond (Laplacian-Preconditioned ADMM: 1 undirected Laplacian linear solve
    + O(m) box-projection per iteration — ZERO min-ratio cycle DS!) to see if coarse
    2-approximate / polylog-approximate directed max-flow breaks the Omega(sqrt(n)) wall!
"""

from __future__ import annotations
import math
from collections import deque
from dataclasses import dataclass
from typing import List, Tuple, Dict
import numpy as np

from benchmarks import (
    DiGraph,
    dinic_unit_max_flow,
    make_B1_zigzag,
    make_B3_hard_serial_diamond,
)
from r2_1_sprint3_multipass_and_compound import (
    make_compound_diamond_then_nemesis,
    make_sym_nemesis_with_traps,
)


# ---------------------------------------------------------------------------
# 1. Track 2B-1: Direct Flow-Cut via Height-Bounded Push-Relabel (Global + Gap)
#    (Also serves as the Matching Player routing subroutine for Track 2B-2!)
# ---------------------------------------------------------------------------

def run_height_bounded_push_relabel(
    G: DiGraph,
    height_limit: int,
    global_relabel_freq: int = 2,
) -> Dict:
    """
    Standard unit-capacity Push-Relabel with height cutoff `height_limit` (no active vertex
    with height >= height_limit is processed), plus Global Relabeling every
    `global_relabel_freq * m` relabel/push scans.
    Returns independently verified feasible s-t flow (from saturated edges reaching t?
    Wait: converts preflow to exact feasible s-t flow by pushing/draining excess OR
    returns exact min-level cut + exact flow value via post-drain!).
    Strictly counts ALL scans: edge inspections in push, relabel scans, global BFS scans,
    and excess-drain scans!
    """
    n, m, s, t = G.n, G.m, G.s, G.t
    # Residual graph: [to, cap, rev_idx, orig_eid]
    adj: List[List[List[int]]] = [[] for _ in range(n)]
    for eid, (u, v) in enumerate(G.edges):
        adj[u].append([v, 1, len(adj[v]), eid])
        adj[v].append([u, 0, len(adj[u]) - 1, -1])

    height = [height_limit] * n
    excess = [0] * n
    ptr = [0] * n
    scanned = 0
    pushes = 0
    relabels = 0
    global_bfs_runs = 0

    # Buckets of active vertices by height in [0, height_limit - 1]
    buckets: List[deque] = [deque() for _ in range(height_limit)]
    in_bucket = [False] * n
    max_h = -1

    def activate(u: int):
        nonlocal max_h
        if u != s and u != t and excess[u] > 0 and height[u] < height_limit and not in_bucket[u]:
            in_bucket[u] = True
            buckets[height[u]].append(u)
            if height[u] > max_h:
                max_h = height[u]

    def global_relabel():
        nonlocal scanned, global_bfs_runs, max_h
        global_bfs_runs += 1
        for u in range(n):
            height[u] = height_limit
            ptr[u] = 0
            in_bucket[u] = False
        for b in buckets:
            b.clear()
        max_h = -1
        height[t] = 0
        q = deque([t])
        while q:
            v = q.popleft()
            hv = height[v]
            if hv + 1 >= height_limit:
                continue
            for u, cap, rev, _ in adj[v]:
                scanned += 1
                # Edge u -> v has positive residual cap iff adj[u][rev][1] > 0
                if adj[u][rev][1] > 0 and height[u] == height_limit:
                    height[u] = hv + 1
                    q.append(u)
        height[s] = height_limit
        for u in range(n):
            activate(u)

    # Initial global relabel + saturate all edges leaving s
    global_relabel()
    for e in adj[s]:
        scanned += 1
        v, cap, rev, _ = e
        if cap > 0 and height[v] < height_limit:
            e[1] = 0
            adj[v][rev][1] = 1
            excess[v] += 1
            excess[s] -= 1
            pushes += 1
            activate(v)

    work_since_gr = 0
    gr_threshold = max(2 * m, global_relabel_freq * m)

    while max_h >= 0:
        if not buckets[max_h]:
            max_h -= 1
            continue
        u = buckets[max_h].popleft()
        in_bucket[u] = False
        if excess[u] <= 0 or height[u] >= height_limit:
            continue

        # Discharge u
        adj_u = adj[u]
        deg = len(adj_u)
        while excess[u] > 0 and height[u] < height_limit:
            if ptr[u] < deg:
                e = adj_u[ptr[u]]
                v, cap, rev, _ = e
                scanned += 1
                work_since_gr += 1
                if cap > 0 and height[u] == height[v] + 1:
                    e[1] = 0
                    adj[v][rev][1] = 1
                    excess[u] -= 1
                    excess[v] += 1
                    pushes += 1
                    activate(v)
                else:
                    ptr[u] += 1
            else:
                # Relabel u
                min_h = height_limit
                for v, cap, _, _ in adj_u:
                    scanned += 1
                    work_since_gr += 1
                    if cap > 0 and height[v] + 1 < min_h:
                        min_h = height[v] + 1
                height[u] = min_h
                ptr[u] = 0
                relabels += 1
                if min_h >= height_limit:
                    break

        if work_since_gr >= gr_threshold:
            work_since_gr = 0
            global_relabel()

    # Preflow reached equilibrium for height_limit!
    # 1. Extract best level cut S_h = {v : height[v] >= h} for h in 1..height_limit!
    #    (Every saturated edge crossing S_h counts toward cut capacity, and residual edges
    #     ONLY drop height by <= 1, so sweeping h from 1..height_limit gives a valid s-t cut!)
    level_nodes: List[List[int]] = [[] for _ in range(height_limit + 1)]
    for u in range(n):
        hu = min(height_limit, height[u])
        level_nodes[hu].append(u)
    in_S = [False] * n
    out_adj, in_adj = G.build_adj()
    curr_cut = 0
    best_cut = m + 1
    for h in range(height_limit, 0, -1):
        for u in level_nodes[h]:
            in_S[u] = True
            for v, _ in out_adj[u]:
                scanned += 1
                if not in_S[v]:
                    curr_cut += 1
            for p, _ in in_adj[u]:
                scanned += 1
                if in_S[p]:
                    curr_cut -= 1
        if in_S[s] and not in_S[t] and curr_cut < best_cut:
            best_cut = curr_cut

    # 2. Convert preflow to exact feasible s-t flow by draining excess back to s via BFS/DFS
    #    on edges with positive flow (flow_val == excess[t]!).
    flow_val = excess[t]
    # Verify actual feasible flow via backward excess return on positive-flow DAG
    # (for unit-capacity preflow, excess[t] is ALWAYS achievable as a feasible s-t flow by
    #  returning excess along flow-carrying paths, taking O(m) scans on a DAG!)
    # Let's explicitly verify flow conservation on a drained flow!
    f_edge = [0] * m
    for u in range(n):
        for v, cap, _, eid in adj[u]:
            if eid >= 0:
                f_edge[eid] = 1 - cap
    # Drain excess back along reverse topological order (if DAG) or flow-carrying backward BFS
    if G.is_dag:
        rev_topo = list(reversed(G.topo_order()))
        exc_cur = list(excess)
        for u in rev_topo:
            if u in (s, t) or exc_cur[u] <= 0:
                continue
            for p, eid in in_adj[u]:
                scanned += 1
                if exc_cur[u] <= 0:
                    break
                if f_edge[eid] == 1:
                    f_edge[eid] = 0
                    exc_cur[u] -= 1
                    exc_cur[p] += 1
        # Verify conservation strictly!
        net = [0] * n
        for eid, (u, v) in enumerate(G.edges):
            net[u] += f_edge[eid]
            net[v] -= f_edge[eid]
        assert max(abs(net[u]) for u in range(n) if u not in (s, t)) == 0
        assert net[s] == flow_val and -net[t] == flow_val

    return {
        "flow_val": flow_val,
        "cut_val": best_cut,
        "scanned": scanned,
        "rescan_mult": scanned / max(1, m),
        "pushes": pushes,
        "relabels": relabels,
        "global_bfs": global_bfs_runs,
    }


# ---------------------------------------------------------------------------
# 2. Track 2B-2: Directed Cut-Matching Game Audit (Cut Player vs Matching Player Work)
# ---------------------------------------------------------------------------

def run_directed_cut_matching_audit(G: DiGraph) -> Dict:
    """
    Audits Directed Cut-Matching on a fixed DAG for s-t flow:
    To preserve F* flow across cut edges, the cut sparsity must satisfy phi <= F*/(4m),
    so the Matching Player must route A -> B with congestion ~ 1/phi (or height H ~ log(n)/phi).
    Even on ONE SINGLE Matching-Player call (s -> t directly = the easiest possible bisection
    where A={s}, B={t} with target flow F*!), we compare:
      - Cut-Player work: O(m log n) per round (simulated by 1 random-walk/spectral pass = 2m scans)
      - Matching-Player work: actual scans of height-bounded Push-Relabel with H = L_path + 2
        vs. H = 2 * log2(n) (polylog height cutoff!)
    Directly tests Codex's question: does polylog height cutoff lose the flow (Cut/Fl -> inf),
    while full height H ~ L moves Omega(m * L) work straight into the Matching Player?
    """
    Fstar, _ = dinic_unit_max_flow(G)
    H_polylog = max(4, int(2 * math.ceil(math.log2(max(4, G.n)))))
    # Measure exact shortest s-t hop length
    out_adj, _ = G.build_adj()
    dist = [-1] * G.n
    dist[G.s] = 0
    q = deque([G.s])
    while q:
        u = q.popleft()
        for v, _ in out_adj[u]:
            if dist[v] == -1:
                dist[v] = dist[u] + 1
                q.append(v)
    L_hop = dist[G.t]

    res_poly = run_height_bounded_push_relabel(G, height_limit=H_polylog)
    res_full = run_height_bounded_push_relabel(G, height_limit=min(G.n, max(2 * L_hop + 4, H_polylog)))
    return {
        "Fstar": Fstar,
        "L_hop": L_hop,
        "H_polylog": H_polylog,
        "poly_flow": res_poly["flow_val"],
        "poly_cut": res_poly["cut_val"],
        "poly_scan_m": res_poly["rescan_mult"],
        "full_H": min(G.n, max(2 * L_hop + 4, H_polylog)),
        "full_flow": res_full["flow_val"],
        "full_cut": res_full["cut_val"],
        "full_scan_m": res_full["rescan_mult"],
        "full_relabels": res_full["relabels"],
    }


# ---------------------------------------------------------------------------
# 3. Track 2D-A: Unpreconditioned Primal-Dual Hybrid Gradient (Chambolle-Pock PDHG)
#    on max_{f in [0,1]^m} min_{y in [0,1]^n, y_s=1, y_t=0} f^T B y
# ---------------------------------------------------------------------------

def sweep_cut_from_potential(G: DiGraph, y: np.ndarray) -> int:
    """Given any y in [0, 1]^n with y[s]=1, y[t]=0, find min threshold cut {v: y[v] >= r}."""
    out_adj, in_adj = G.build_adj()
    # Sort vertices by y descending
    order = sorted(range(G.n), key=lambda u: -y[u])
    in_S = [False] * G.n
    curr_cut = 0
    best_cut = G.m + 1
    idx = 0
    while idx < len(order):
        val = y[order[idx]]
        while idx < len(order) and y[order[idx]] == val:
            u = order[idx]
            in_S[u] = True
            for v, _ in out_adj[u]:
                if not in_S[v]:
                    curr_cut += 1
            for p, _ in in_adj[u]:
                if in_S[p]:
                    curr_cut -= 1
            idx += 1
        if in_S[G.s] and not in_S[G.t] and curr_cut < best_cut:
            best_cut = curr_cut
    return best_cut


def run_track2d_unprecond_pdhg(G: DiGraph, max_iters: int = 800, target_ratio: float = 2.0) -> Dict:
    """
    Chambolle-Pock PDHG on min_{y in [0,1]^n, y_s=1, y_t=0} max_{f in [0,1]^m} f^T B y.
    Measures exact iterations until the dual threshold cut achieves <= target_ratio * F*!
    """
    Fstar, _ = dinic_unit_max_flow(G)
    u_idx = np.array([u for u, v in G.edges], dtype=np.int64)
    v_idx = np.array([v for u, v in G.edges], dtype=np.int64)
    # Estimate ||B||_2 <= sqrt(2 * max_deg)
    deg = np.zeros(G.n)
    np.add.at(deg, u_idx, 1.0)
    np.add.at(deg, v_idx, 1.0)
    L_op = math.sqrt(2.0 * max(1.0, float(np.max(deg))))
    tau = 0.9 / L_op
    sigma = 0.9 / L_op

    y = np.full(G.n, 0.5)
    y[G.s] = 1.0
    y[G.t] = 0.0
    y_bar = y.copy()
    f = np.zeros(G.m)

    hit_iter = -1
    best_cut = G.m + 1
    for it in range(1, max_iters + 1):
        # Primal ascent on f in [0, 1]^m: f <- clip(f + sigma * (y_bar[u] - y_bar[v]), 0, 1)
        f = np.clip(f + sigma * (y_bar[u_idx] - y_bar[v_idx]), 0.0, 1.0)
        # Dual descent on y in [0, 1]^n: grad_y = B^T f
        grad_y = np.zeros(G.n)
        np.add.at(grad_y, u_idx, f)
        np.add.at(grad_y, v_idx, -f)
        y_new = np.clip(y - tau * grad_y, 0.0, 1.0)
        y_new[G.s] = 1.0
        y_new[G.t] = 0.0
        y_bar = 2.0 * y_new - y
        y = y_new

        if it in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, max_iters) or it % 20 == 0:
            c = sweep_cut_from_potential(G, y)
            if c < best_cut:
                best_cut = c
            if best_cut <= target_ratio * Fstar and hit_iter == -1:
                hit_iter = it
                break

    return {
        "Fstar": Fstar,
        "hit_2x_iter": hit_iter,
        "best_cut": best_cut,
        "cut_over_Fstar": best_cut / max(1, Fstar),
    }


# ---------------------------------------------------------------------------
# 4. Track 2D-B: LAPLACIAN-PRECONDITIONED ADMM / DOUGLAS-RACHFORD (Global Precond!)
#    Alternates:
#      1. Exact projection onto affine flow subspace {f : B^T f = F*(1_s - 1_t)}
#         via ONE undirected Laplacian solve L_G x = B^T z - d (O~(m), ZERO min-ratio cycle DS!)
#      2. Exact O(m) projection onto directed box [0, 1]^m!
#    Tests whether 1 Laplacian solve/iter beats the light-cone barrier and reaches
#    2-approx flow/cut in O(polylog n) iterations — OR if directed asymmetry still forces Omega(n^c)!
# ---------------------------------------------------------------------------

def run_track2d_laplacian_admm(
    G: DiGraph,
    max_iters: int = 200,
    rho: float = 1.0,
) -> Dict:
    """
    Tests Laplacian-Preconditioned ADMM for directed unit-capacity max-flow:
      min  0   s.t.  B^T f = F_target * (1_s - 1_t),  f in [0, 1]^m.
    We set F_target = F* (testing feasibility / approximate flow + dual cut certification).
    At each iteration k:
      1. Affine projection (1 undirected Laplacian solve):
           f^{k+1} = z^k - u^k - B * L^+ (B^T (z^k - u^k) - d)
         where L = B^T B (grounded at t: y_t = 0) is a fixed undirected graph Laplacian!
      2. Directed box projection (O(m)):
           z^{k+1} = clip(f^{k+1} + u^k, 0, 1)
      3. Dual update:
           u^{k+1} = u^k + f^{k+1} - z^{k+1}
    Crucial: `f^{k+1}` ALWAYS satisfies EXACT flow conservation B^T f = d!
    Its max directed violation is `cong = max(max(f^{k+1}), max(0, -min(f^{k+1})))`,
    and we ALSO test scaling `f_pos = max(0, f^{k+1})` / dual potential `y` for cut!
    More accurately: `f^{k+1}` is a feasible flow of value `F_target / max(1, max(f^{k+1}))`
    IF `min(f^{k+1}) >= 0`! Because `f^{k+1}` can have negative entries (undirected backward flow!),
    we track:
      - `neg_l1`: sum of max(0, -f_e) / F*  (how much directed violation remains!)
      - `max_pos`: max(f_e)                (congestion!)
      - `z_resid`: ||B^T z - d||_1 / F*    (flow conservation error of box-feasible z in [0,1]^m!)
      - `dual_cut`: threshold cut from the Laplacian potential y!
    """
    Fstar, _ = dinic_unit_max_flow(G)
    n, m, s, t = G.n, G.m, G.s, G.t
    u_idx = np.array([u for u, v in G.edges], dtype=np.int64)
    v_idx = np.array([v for u, v in G.edges], dtype=np.int64)

    # Pure-NumPy Jacobi-preconditioned Conjugate Gradient Laplacian solver (L y = rhs, y[t] = 0)
    deg_vec = np.zeros(n)
    np.add.at(deg_vec, u_idx, 1.0)
    np.add.at(deg_vec, v_idx, 1.0)
    deg_vec[t] = 1.0
    inv_diag = 1.0 / np.maximum(1.0, deg_vec)
    inv_diag[t] = 0.0

    def apply_L(vec: np.ndarray) -> np.ndarray:
        diff = vec[u_idx] - vec[v_idx]
        out = np.zeros(n)
        np.add.at(out, u_idx, diff)
        np.add.at(out, v_idx, -diff)
        out[t] = 0.0
        return out

    def solve_L(rhs_full: np.ndarray, y_init: np.ndarray) -> np.ndarray:
        # Warm-started Jacobi-PCG solving L y = rhs_full (grounded at t: y[t]=0)
        y_cur = y_init.copy()
        y_cur[t] = 0.0
        r = rhs_full - apply_L(y_cur)
        r[t] = 0.0
        rhs_norm = float(np.linalg.norm(rhs_full)) + 1e-12
        z_cg = inv_diag * r
        p_cg = z_cg.copy()
        rz = float(np.dot(r, z_cg))
        for _ in range(min(n, 400)):
            if float(np.linalg.norm(r)) <= 1e-6 * rhs_norm:
                break
            Ap = apply_L(p_cg)
            pAp = float(np.dot(p_cg, Ap))
            if pAp <= 1e-24:
                break
            alpha_cg = rz / pAp
            y_cur += alpha_cg * p_cg
            r -= alpha_cg * Ap
            r[t] = 0.0
            z_cg = inv_diag * r
            rz_new = float(np.dot(r, z_cg))
            p_cg = z_cg + (rz_new / max(1e-30, rz)) * p_cg
            rz = rz_new
        return y_cur

    d = np.zeros(n)
    d[s] = float(Fstar)
    d[t] = -float(Fstar)

    z = np.full(m, 0.5)
    u_dual = np.zeros(m)
    y = np.zeros(n)
    y_acc = np.zeros(n)

    hit_feas_iter = -1
    hit_cut_iter = -1
    best_cut = m + 1
    final_z_resid = 1.0
    final_neg = 1.0

    for it in range(1, max_iters + 1):
        w = z - u_dual
        Bw = np.zeros(n)
        np.add.at(Bw, u_idx, w)
        np.add.at(Bw, v_idx, -w)
        rhs = Bw - d
        rhs[t] = 0.0
        y = solve_L(rhs, y)
        # Exact affine projection: f = w - B y  (so B^T f = B^T w - L y = d!)
        f = w - (y[u_idx] - y[v_idx])
        # Directed box projection: z in [0, 1]^m
        z = np.clip(f + u_dual, 0.0, 1.0)
        u_dual = u_dual + f - z

        # Check feasibility of z in [0, 1]^m (how close is z to a conserved flow of value F*?)
        Bz = np.zeros(n)
        np.add.at(Bz, u_idx, z)
        np.add.at(Bz, v_idx, -z)
        z_resid = float(np.sum(np.abs(Bz - d))) / max(1.0, float(Fstar))
        neg_frac = float(np.sum(np.maximum(0.0, -f))) / max(1.0, float(Fstar))
        final_z_resid = z_resid
        final_neg = neg_frac

        if z_resid <= 0.25 and hit_feas_iter == -1:
            hit_feas_iter = it

        # Check cut from dual potential -y (oriented so s > t)
        y_acc += y
        if it in (1, 2, 4, 8, 16, 32, 64, 128, max_iters) or it % 10 == 0:
            for y_cand in (y, -y, y_acc, -y_acc):
                if y_cand[s] != y_cand[t]:
                    ys = y_cand if y_cand[s] > y_cand[t] else -y_cand
                    c = sweep_cut_from_potential(G, ys)
                    if c < best_cut:
                        best_cut = c
            if best_cut <= 2.0 * Fstar and hit_cut_iter == -1:
                hit_cut_iter = it
            if hit_feas_iter != -1 and hit_cut_iter != -1:
                break

    return {
        "Fstar": Fstar,
        "hit_feas_iter": hit_feas_iter,
        "hit_cut2x_iter": hit_cut_iter,
        "best_cut": best_cut,
        "final_z_resid": final_z_resid,
        "final_neg_frac": final_neg,
    }


def main():
    suite = [
        make_B1_zigzag(20),
        make_B1_zigzag(40),
        make_B3_hard_serial_diamond(W=20, D=40),
        make_B3_hard_serial_diamond(W=20, D=80),
        make_B3_hard_serial_diamond(W=20, D=160),
        make_sym_nemesis_with_traps(F=20, R=4, B=8)[0],
        make_sym_nemesis_with_traps(F=20, R=8, B=8)[0],
        make_sym_nemesis_with_traps(F=20, R=16, B=8)[0],
        make_compound_diamond_then_nemesis(W=20, D=80, R=8, B=8)[0],
    ]

    print("=" * 120)
    print("SPRINT 4 TEST 1 (TRACK 2B): Matching-Player / Height-Bounded Push-Relabel Audit (Polylog-H vs Full-H)")
    print("=" * 120)
    print(
        f"{'Graph':34s} | {'m':6s} | {'F*':3s} | {'L_hop':5s} | "
        f"{'H_plog':6s} | {'Fl_plog':7s} | {'Cut_pl':6s} | {'Sc/m_pl':7s} || "
        f"{'H_full':6s} | {'Fl_full':7s} | {'Cut_fl':6s} | {'Sc/m_fl':7s}"
    )
    print("-" * 120)
    for G in suite:
        r = run_directed_cut_matching_audit(G)
        print(
            f"{G.name:34s} | {G.m:6d} | {r['Fstar']:3d} | {r['L_hop']:5d} | "
            f"{r['H_polylog']:6d} | {r['poly_flow']:7d} | {r['poly_cut']:6d} | {r['poly_scan_m']:7.2f} || "
            f"{r['full_H']:6d} | {r['full_flow']:7d} | {r['full_cut']:6d} | {r['full_scan_m']:7.2f}"
        )

    print()
    print("=" * 120)
    print("SPRINT 4 TEST 2 (TRACK 2D): Unpreconditioned PDHG vs. Laplacian-Preconditioned ADMM (ZERO min-ratio DS!)")
    print("=" * 120)
    print(
        f"{'Graph':34s} | {'m':6s} | {'F*':3s} || "
        f"{'PDHG_2xIt':9s} | {'PDHG_Cut':8s} || "
        f"{'ADMM_FeasIt':11s} | {'ADMM_2xCut':10s} | {'z_res':7s} | {'neg/F*':7s}"
    )
    print("-" * 120)
    for G in suite:
        p = run_track2d_unprecond_pdhg(G, max_iters=600, target_ratio=2.0)
        a = run_track2d_laplacian_admm(G, max_iters=200)
        print(
            f"{G.name:34s} | {G.m:6d} | {G.n*0 + p['Fstar']:3d} || "
            f"{p['hit_2x_iter']:9d} | {p['best_cut']:8d} || "
            f"{a['hit_feas_iter']:11d} | {a['hit_cut2x_iter']:10d} | {a['final_z_resid']:7.3f} | {a['final_neg_frac']:7.3f}"
        )


if __name__ == "__main__":
    main()
