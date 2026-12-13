"""
exp2_anti_dinic.py — Primitive 2: Anti-Dinic Persistent Dead-End Pruning.

Measures EXACT Total Edge Scans / m (NOT just phases!) across all 6 Gauntlet families,
verifying exact max-flow = F*, flow conservation, and capacity constraints on every run:
  - Dinic:             Standard Dinic (BFS stopped at level[t] + current-arc DFS)
  - JumpDinic (AD-1):  Persistent exact dist_t + immediate relabel + O(1) gap-bound pruning
                       + retreat-to-bottleneck (ZERO BFS resets after initial reverse BFS!)
  - BiDir-Memo (AD-2): Bidirectional smaller-frontier lazy BFS + persistent dead-end
                       memoization + exact corridor DFS
  - ExpBucket (AD-3):  Exponentially-bucketed length <= 2^j blocking flow with monotonic
                       dead_budget pruning, tested with Det / Rand / LowDeg DFS ordering.
"""
import math
import random
from collections import deque
import numpy as np

from benchmarks import get_full_gauntlet, exact_max_flow_nx


class FlowNetwork:
    """Residual graph with exact edge-scan instrumentation and flow verification."""

    def __init__(self, n, edges, s, t):
        self.n = n
        self.m = len(edges)
        self.s = s
        self.t = t
        self.orig_edges = edges
        # adj[u] stores [v, cap, rev_idx, orig_cap]
        self.adj = [[] for _ in range(n)]
        for u, v, c in edges:
            c = float(c)
            fwd_idx = len(self.adj[u])
            rev_idx = len(self.adj[v])
            self.adj[u].append([v, c, rev_idx, c])
            self.adj[v].append([u, 0.0, fwd_idx, 0.0])
        self.scans = 0
        self.aug_len = 0
        self.phases = 0

    def verify_solution(self, flow_val, F_star, alg_name=""):
        assert abs(flow_val - F_star) < 1e-6, (
            f"[{alg_name}] Wrong max flow: got {flow_val}, expected {F_star}"
        )
        bal = [0.0] * self.n
        for u in range(self.n):
            for v, cap, rev_idx, orig_cap in self.adj[u]:
                if orig_cap > 0.0:
                    f = orig_cap - cap
                    assert -1e-7 <= f <= orig_cap + 1e-7, (
                        f"[{alg_name}] Capacity violation on ({u},{v}): f={f}, cap={orig_cap}"
                    )
                    bal[u] -= f
                    bal[v] += f
        assert abs(bal[self.s] + flow_val) < 1e-6, f"[{alg_name}] Source balance err"
        assert abs(bal[self.t] - flow_val) < 1e-6, f"[{alg_name}] Sink balance err"
        for u in range(self.n):
            if u != self.s and u != self.t:
                assert abs(bal[u]) < 1e-6, f"[{alg_name}] Conservation err at {u}: {bal[u]}"


# ---------------------------------------------------------------------------
# Baseline: Standard Dinic (BFS stopped at level[t] + Iterative Current-Arc DFS)
# ---------------------------------------------------------------------------
def run_dinic(n, edges, s, t, F_star):
    net = FlowNetwork(n, edges, s, t)
    adj = net.adj
    total_flow = 0.0
    INF = 10**9

    while True:
        level = [-1] * n
        level[s] = 0
        q = deque([s])
        t_level = INF
        while q:
            u = q.popleft()
            du = level[u]
            if du >= t_level:
                break
            for e in adj[u]:
                net.scans += 1
                if e[1] > 1e-12:
                    v = e[0]
                    if level[v] == -1:
                        level[v] = du + 1
                        if v == t:
                            t_level = du + 1
                        q.append(v)
        if level[t] == -1:
            break
        net.phases += 1
        ptr = [0] * n

        # Iterative blocking-flow DFS with current-arc pointers
        path_u = [s]
        path_e = []
        while path_u:
            u = path_u[-1]
            if u == t:
                # Find bottleneck
                bottleneck = float("inf")
                for pu, pe in zip(path_u[:-1], path_e):
                    c = adj[pu][pe][1]
                    if c < bottleneck:
                        bottleneck = c
                total_flow += bottleneck
                net.aug_len += len(path_e)
                # Augment and find first saturated edge to retreat to
                retreat_idx = len(path_e)
                for idx, (pu, pe) in enumerate(zip(path_u[:-1], path_e)):
                    e = adj[pu][pe]
                    e[1] -= bottleneck
                    adj[e[0]][e[2]][1] += bottleneck
                    if e[1] <= 1e-12 and retreat_idx == len(path_e):
                        retreat_idx = idx
                del path_u[retreat_idx + 1:]
                del path_e[retreat_idx:]
                continue

            au = adj[u]
            deg = len(au)
            du = level[u]
            found = False
            while ptr[u] < deg:
                i = ptr[u]
                e = au[i]
                net.scans += 1
                if e[1] > 1e-12 and level[e[0]] == du + 1:
                    path_e.append(i)
                    path_u.append(e[0])
                    found = True
                    break
                ptr[u] += 1
            if not found:
                level[u] = -1  # Dead in this phase
                path_u.pop()
                if path_e:
                    path_e.pop()
                    ptr[path_u[-1]] += 1

    net.verify_solution(total_flow, F_star, "Dinic")
    return {
        "flow": total_flow,
        "scans": net.scans,
        "scans_per_m": net.scans / max(net.m, 1),
        "aug_per_m": net.aug_len / max(net.m, 1),
        "phases": net.phases,
    }


# ---------------------------------------------------------------------------
# (AD-1) JumpDinic: Persistent dist_t + Immediate Relabel + O(1) Gap Bound
# ---------------------------------------------------------------------------
def run_jump_dinic(n, edges, s, t, F_star, global_relabel_mult=None, max_scan_budget=None):
    """
    Persistent Dead-End Caching + Incremental Distance Repair (Ahuja-Orlin SAP +
    exact initial reverse BFS + O(1) gap-bound pruning + retreat-to-bottleneck).
    If global_relabel_mult is set (e.g. 4), performs a reverse BFS repair whenever
    relabel work exceeds global_relabel_mult * m.
    """
    net = FlowNetwork(n, edges, s, t)
    adj = net.adj
    INF = n + 1

    dist = [INF] * n
    count = [0] * (n + 2)
    ptr = [0] * n
    gap_bound = n
    global_relabels = 0

    def do_global_relabel():
        nonlocal gap_bound, global_relabels
        global_relabels += 1
        for i in range(n):
            dist[i] = INF
            ptr[i] = 0
        for i in range(n + 2):
            count[i] = 0
        dist[t] = 0
        count[0] = 1
        q = deque([t])
        while q:
            v = q.popleft()
            dv = dist[v]
            for e in adj[v]:
                net.scans += 1
                u = e[0]
                if dist[u] == INF and adj[u][e[2]][1] > 1e-12:
                    dist[u] = dv + 1
                    count[dv + 1] += 1
                    q.append(u)
        gap_bound = n

    do_global_relabel()
    if dist[s] >= INF:
        net.verify_solution(0.0, F_star, "JumpDinic")
        return {"flow": 0.0, "scans": net.scans, "scans_per_m": net.scans / max(net.m, 1), "aug_per_m": 0.0, "phases": 0, "aborted": False}

    total_flow = 0.0
    relabels = 0
    work_since_gr = 0
    gr_thresh = int(global_relabel_mult * max(net.m, 1)) if global_relabel_mult is not None else None
    aborted = False

    path_u = [s]
    path_e = []

    while dist[s] < gap_bound:
        if max_scan_budget is not None and net.scans > max_scan_budget:
            aborted = True
            break
        u = path_u[-1]
        if u == t:
            bottleneck = float("inf")
            for pu, pe in zip(path_u[:-1], path_e):
                c = adj[pu][pe][1]
                if c < bottleneck:
                    bottleneck = c
            total_flow += bottleneck
            net.aug_len += len(path_e)
            retreat_idx = len(path_e)
            for idx, (pu, pe) in enumerate(zip(path_u[:-1], path_e)):
                e = adj[pu][pe]
                e[1] -= bottleneck
                adj[e[0]][e[2]][1] += bottleneck
                if e[1] <= 1e-12 and retreat_idx == len(path_e):
                    retreat_idx = idx
            del path_u[retreat_idx + 1:]
            del path_e[retreat_idx:]
            continue

        au = adj[u]
        deg = len(au)
        du = dist[u]
        found = False
        while ptr[u] < deg:
            i = ptr[u]
            e = au[i]
            net.scans += 1
            work_since_gr += 1
            if e[1] > 1e-12 and dist[e[0]] == du - 1:
                path_e.append(i)
                path_u.append(e[0])
                found = True
                break
            ptr[u] += 1

        if not found:
            relabels += 1
            old_d = du
            count[old_d] -= 1
            if count[old_d] == 0:
                if old_d < gap_bound:
                    gap_bound = old_d
                if dist[s] >= gap_bound:
                    break

            min_d = gap_bound
            for e in au:
                net.scans += 1
                work_since_gr += 1
                if e[1] > 1e-12:
                    dv = dist[e[0]]
                    if dv + 1 < min_d:
                        min_d = dv + 1
            dist[u] = min_d
            ptr[u] = 0
            if min_d < gap_bound:
                count[min_d] += 1

            if gr_thresh is not None and work_since_gr >= gr_thresh:
                do_global_relabel()
                work_since_gr = 0
                path_u = [s]
                path_e = []
                if dist[s] >= gap_bound:
                    break
                continue

            if len(path_u) > 1:
                path_u.pop()
                path_e.pop()
            else:
                if dist[s] >= gap_bound:
                    break

    if not aborted:
        net.verify_solution(total_flow, F_star, "JumpDinic")
    return {
        "flow": total_flow,
        "scans": net.scans,
        "scans_per_m": net.scans / max(net.m, 1),
        "aug_per_m": net.aug_len / max(net.m, 1),
        "phases": global_relabels if global_relabel_mult is not None else relabels,
        "aborted": aborted,
    }


# ---------------------------------------------------------------------------
# (AD-2) BiDir-Memo-Dinic: Bidirectional Lazy Frontier + Dead-End Memoization
# ---------------------------------------------------------------------------
def run_bidir_memo_dinic(n, edges, s, t, F_star):
    """
    Bidirectional Meet-in-the-Middle Lazy Frontier Dinic with Persistent Dead-End
    Memoization:
      - Always expands the smaller frontier (|F_s| vs |F_t|), skipping permanently dead
        vertices (proved unreachable from s or unable to reach t).
      - Runs iterative current-arc DFS strictly inside the exact meeting corridor
        (S-tree -> meet boundary -> T-tree).
    """
    net = FlowNetwork(n, edges, s, t)
    adj = net.adj
    total_flow = 0.0

    # Permanently dead sets (monotonically growing by reachability invariance!)
    perm_dead_s = [False] * n
    perm_dead_t = [False] * n

    # Phase timestamp arrays to avoid O(n) clearing per phase!
    ds_stamp = [0] * n
    dt_stamp = [0] * n
    ds = [0] * n
    dt = [0] * n
    dead_stamp = [0] * n
    ptr_stamp = [0] * n
    ptr = [0] * n
    stamp = 0

    while True:
        stamp += 1
        cur_stamp = stamp
        ds_stamp[s] = cur_stamp; ds[s] = 0
        dt_stamp[t] = cur_stamp; dt[t] = 0
        F_s = [s]
        F_t = [t]
        depth_s = 0
        depth_t = 0
        met = False
        meet_mode = None  # "vertex" (ds[v]==depth_s & dt[v]==depth_t) or "edge" (u in F_s -> v in F_t)

        while F_s and F_t and not met:
            if len(F_s) <= len(F_t):
                next_Fs = []
                nd = depth_s + 1
                for u in F_s:
                    for e in adj[u]:
                        net.scans += 1
                        if e[1] > 1e-12:
                            v = e[0]
                            if perm_dead_t[v]:
                                continue
                            if dt_stamp[v] == cur_stamp and dt[v] == depth_t:
                                met = True
                                meet_mode = "edge_s_to_t"
                            if ds_stamp[v] != cur_stamp:
                                ds_stamp[v] = cur_stamp
                                ds[v] = nd
                                next_Fs.append(v)
                if met:
                    # Shortest path length D = depth_s + 1 + depth_t
                    D = depth_s + 1 + depth_t
                    break
                depth_s = nd
                F_s = next_Fs
            else:
                next_Ft = []
                nd = depth_t + 1
                for v in F_t:
                    for e in adj[v]:
                        net.scans += 1
                        u = e[0]
                        if perm_dead_s[u]:
                            continue
                        if adj[u][e[2]][1] > 1e-12:
                            if ds_stamp[u] == cur_stamp and ds[u] == depth_s:
                                met = True
                                meet_mode = "edge_t_to_s"
                            if dt_stamp[u] != cur_stamp:
                                dt_stamp[u] = cur_stamp
                                dt[u] = nd
                                next_Ft.append(u)
                if met:
                    D = depth_s + 1 + depth_t
                    break
                depth_t = nd
                F_t = next_Ft

        if not met:
            break

        net.phases += 1
        # Exact corridor admissibility for paths of length D = depth_s + 1 + depth_t:
        # At current DFS depth `dep` (0 <= dep < D), from vertex u:
        #   - If dep < depth_s: v must have ds_stamp[v]==cur_stamp and ds[v] == dep + 1
        #   - If dep == depth_s: v must have dt_stamp[v]==cur_stamp and dt[v] == depth_t
        #   - If dep > depth_s: v must have dt_stamp[v]==cur_stamp and dt[v] == D - dep - 1
        path_u = [s]
        path_e = []

        while path_u:
            u = path_u[-1]
            dep = len(path_e)
            if u == t:
                bottleneck = float("inf")
                for pu, pe in zip(path_u[:-1], path_e):
                    c = adj[pu][pe][1]
                    if c < bottleneck:
                        bottleneck = c
                total_flow += bottleneck
                net.aug_len += len(path_e)
                retreat_idx = len(path_e)
                for idx, (pu, pe) in enumerate(zip(path_u[:-1], path_e)):
                    e = adj[pu][pe]
                    e[1] -= bottleneck
                    adj[e[0]][e[2]][1] += bottleneck
                    if e[1] <= 1e-12 and retreat_idx == len(path_e):
                        retreat_idx = idx
                del path_u[retreat_idx + 1:]
                del path_e[retreat_idx:]
                continue

            if ptr_stamp[u] != cur_stamp:
                ptr_stamp[u] = cur_stamp
                ptr[u] = 0

            au = adj[u]
            deg = len(au)
            found = False
            if dep < depth_s:
                target_ds = dep + 1
                while ptr[u] < deg:
                    i = ptr[u]
                    e = au[i]
                    net.scans += 1
                    v = e[0]
                    if e[1] > 1e-12 and ds_stamp[v] == cur_stamp and ds[v] == target_ds and dead_stamp[v] != cur_stamp:
                        path_e.append(i)
                        path_u.append(v)
                        found = True
                        break
                    ptr[u] += 1
            else:
                target_dt = D - dep - 1
                while ptr[u] < deg:
                    i = ptr[u]
                    e = au[i]
                    net.scans += 1
                    v = e[0]
                    if e[1] > 1e-12 and dt_stamp[v] == cur_stamp and dt[v] == target_dt and dead_stamp[v] != cur_stamp:
                        path_e.append(i)
                        path_u.append(v)
                        found = True
                        break
                    ptr[u] += 1

            if not found:
                dead_stamp[u] = cur_stamp
                path_u.pop()
                if path_e:
                    path_e.pop()
                    ptr[path_u[-1]] += 1

    net.verify_solution(total_flow, F_star, "BiDir-Memo-Dinic")
    return {
        "flow": total_flow,
        "scans": net.scans,
        "scans_per_m": net.scans / max(net.m, 1),
        "aug_per_m": net.aug_len / max(net.m, 1),
        "phases": net.phases,
    }


# ---------------------------------------------------------------------------
# (AD-3) ExpBucket-Dinic: Exponentially-Bucketed Length <= 2^j Blocking Flow
# ---------------------------------------------------------------------------
def run_exp_bucket_dinic(n, edges, s, t, F_star, mode="det", seed=42, max_scan_budget=None):
    """
    Allow all simple augmenting paths of length <= B = 2^ceil(log2(dist(s,t))) in each phase,
    disallowing newly created reverse edges within the same phase so dead_budget[u] is 100% sound.
    Modes:
      - "det":    deterministic adjacency order
      - "rand":   random edge order per vertex per phase
      - "lowdeg": lowest neighbor residual out-degree first
    """
    net = FlowNetwork(n, edges, s, t)
    adj = net.adj
    rng = random.Random(seed)
    total_flow = 0.0
    INF = 10**9

    # Track phase-active edges via timestamp to prohibit newly created reverse edges in same phase
    edge_active = [[0] * len(adj[u]) for u in range(n)]
    phase_id = 0
    aborted = False

    while True:
        # Reverse BFS from t to get dt[v], stopping once dt > B = next_pow2(dt[s])
        dt = [INF] * n
        dt[t] = 0
        q = deque([t])
        B = INF
        while q:
            v = q.popleft()
            dv = dt[v]
            if dv >= B:
                break
            for e in adj[v]:
                net.scans += 1
                u = e[0]
                if dt[u] == INF and adj[u][e[2]][1] > 1e-12:
                    dt[u] = dv + 1
                    if u == s:
                        # Smallest power of 2 >= dt[s]
                        d_s = dt[s]
                        B = 1 << (d_s - 1).bit_length()
                    q.append(u)

        if dt[s] == INF:
            break

        phase_id += 1
        net.phases += 1

        # Build phase edge ordering for vertices with dt[u] <= B (only edges active at phase start!)
        res_deg = None
        if mode == "lowdeg":
            res_deg = [0] * n
            for u in range(n):
                if dt[u] <= B:
                    cnt = 0
                    for e in adj[u]:
                        net.scans += 1
                        if e[1] > 1e-12 and dt[e[0]] < B:
                            cnt += 1
                    res_deg[u] = cnt

        order_cache = {}
        dead_budget = [-1] * n  # Max remaining budget `rem` proved dead for u in this phase
        on_stack = [False] * n

        def get_order(u):
            if u not in order_cache:
                au = adj[u]
                idxs = []
                for i, e in enumerate(au):
                    net.scans += 1
                    if e[1] > 1e-12 and dt[e[0]] < B:
                        edge_active[u][i] = phase_id
                        idxs.append(i)
                if mode == "rand":
                    rng.shuffle(idxs)
                elif mode == "lowdeg":
                    idxs.sort(key=lambda i: res_deg[au[i][0]])
                order_cache[u] = idxs
            return order_cache[u]

        # Iterative DFS from s with length budget B
        # Stack frame: [u, pos_in_order, rem, pushed_any_from_u]
        on_stack[s] = True
        stack = [[s, 0, B, False]]
        path_edges = []

        while stack:
            if max_scan_budget is not None and net.scans > max_scan_budget:
                aborted = True
                break
            frame = stack[-1]
            u, pos, rem, pushed = frame

            if u == t:
                # Augment along path_edges!
                bottleneck = float("inf")
                for idx_f, e_idx in enumerate(path_edges):
                    pu = stack[idx_f][0]
                    c = adj[pu][e_idx][1]
                    if c < bottleneck:
                        bottleneck = c
                total_flow += bottleneck
                net.aug_len += len(path_edges)

                retreat_idx = len(path_edges)
                for idx_f, e_idx in enumerate(path_edges):
                    pu = stack[idx_f][0]
                    e = adj[pu][e_idx]
                    e[1] -= bottleneck
                    adj[e[0]][e[2]][1] += bottleneck
                    if e[1] <= 1e-12:
                        edge_active[pu][e_idx] = 0
                        if retreat_idx == len(path_edges):
                            retreat_idx = idx_f

                # Mark all ancestors up to retreat_idx as having pushed flow
                for idx_f in range(retreat_idx + 1):
                    stack[idx_f][3] = True
                # Pop down to retreat_idx
                while len(stack) > retreat_idx + 1:
                    popped = stack.pop()
                    on_stack[popped[0]] = False
                    path_edges.pop()
                # Advance pos at retreat_idx so we don't re-try the saturated edge
                stack[-1][1] += 1
                continue

            ord_u = get_order(u)
            found = False
            while pos < len(ord_u):
                i = ord_u[pos]
                e = adj[u][i]
                net.scans += 1
                v = e[0]
                if (
                    edge_active[u][i] == phase_id
                    and e[1] > 1e-12
                    and not on_stack[v]
                    and 1 + dt[v] <= rem
                    and (rem - 1) > dead_budget[v]
                ):
                    frame[1] = pos
                    path_edges.append(i)
                    on_stack[v] = True
                    stack.append([v, 0, rem - 1, False])
                    found = True
                    break
                pos += 1

            if not found:
                # Exhausted all edges from u at remaining budget `rem`!
                # Soundness check: if NO ancestor on_stack blocked an edge out of u,
                # OR simply: if u failed WITHOUT on_stack pruning? Wait: on a general
                # cyclic residual graph, on_stack can hide a cycle; only set dead_budget
                # conservatively if we didn't skip any active edge due to on_stack.
                blocked_by_stack = False
                for i in ord_u:
                    e = adj[u][i]
                    if edge_active[u][i] == phase_id and e[1] > 1e-12 and on_stack[e[0]] and 1 + dt[e[0]] <= rem:
                        blocked_by_stack = True
                        break
                if not blocked_by_stack and rem > dead_budget[u]:
                    dead_budget[u] = rem
                stack.pop()
                on_stack[u] = False
                if path_edges:
                    path_edges.pop()
                    stack[-1][1] += 1

        if aborted:
            break

    if not aborted:
        net.verify_solution(total_flow, F_star, f"ExpBucket-{mode}")
    return {
        "flow": total_flow,
        "scans": net.scans,
        "scans_per_m": net.scans / max(net.m, 1),
        "aug_per_m": net.aug_len / max(net.m, 1),
        "phases": net.phases,
        "aborted": aborted,
    }


def run_all():
    print("=== PRIMITIVE 2: ANTI-DINIC EXACT EDGE-SCAN BENCHMARK (Metric: Total Edge Scans / m [phases]) ===")
    header = (
        f"{'Instance':20s} | {'m':>6s} | {'F*':>4s} | "
        f"{'Dinic':>14s} | {'JumpDinic':>14s} | {'JumpD-GR':>14s} | {'BiDirMemo':>14s} | "
        f"{'ExpB-Det':>14s} | {'ExpB-Rnd':>14s} | {'ExpB-LoD':>14s}"
    )
    print(header)
    print("-" * len(header))

    suite = get_full_gauntlet()
    for fam, param, name, (n, edges, s, t) in suite:
        fstar = exact_max_flow_nx(n, edges, s, t)
        m = len(edges)
        cap_budget_jmp = 30_000_000
        cap_budget_eb = max(5_000_000, 150 * m)

        r_din = run_dinic(n, edges, s, t, fstar)
        r_jmp = run_jump_dinic(n, edges, s, t, fstar, global_relabel_mult=None, max_scan_budget=cap_budget_jmp)
        r_jgr = run_jump_dinic(n, edges, s, t, fstar, global_relabel_mult=4.0, max_scan_budget=cap_budget_jmp)
        r_bid = run_bidir_memo_dinic(n, edges, s, t, fstar)
        r_ed = run_exp_bucket_dinic(n, edges, s, t, fstar, mode="det", max_scan_budget=cap_budget_eb)
        r_er = run_exp_bucket_dinic(n, edges, s, t, fstar, mode="rand", max_scan_budget=cap_budget_eb)
        r_el = run_exp_bucket_dinic(n, edges, s, t, fstar, mode="lowdeg", max_scan_budget=cap_budget_eb)

        def fmt(r):
            if r.get("aborted"):
                return f">{r['scans_per_m']:5.1f}x[{r['phases']:3d}]"
            ph = r["phases"]
            if ph > 9999:
                return f"{r['scans_per_m']:6.1f}x[{ph//1000:2d}k]"
            return f"{r['scans_per_m']:6.1f}x[{ph:4d}]"

        print(
            f"{name:20s} | {m:6d} | {fstar:4.0f} | "
            f"{fmt(r_din):>14s} | {fmt(r_jmp):>14s} | {fmt(r_jgr):>14s} | {fmt(r_bid):>14s} | "
            f"{fmt(r_ed):>14s} | {fmt(r_er):>14s} | {fmt(r_el):>14s}",
            flush=True,
        )


if __name__ == "__main__":
    run_all()
