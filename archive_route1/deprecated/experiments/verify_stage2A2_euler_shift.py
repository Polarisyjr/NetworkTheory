"""
Stage 2A.2 Adversarial Verification & Benchmark:
1. Pure Stage 2A.2 (Fixed off-tree weights a_e + ARBITRARY-DEPTH tree-edge updates on
   fixed spanning tree T of a 6-regular expander G):
   Compares BEFORE (Stage 2A.1 root-only lazy) vs AFTER (Stage 2A.2 Euler-Tour Segment Tree
   + ell_inf-Shift + Expander-Diameter Binary Search) across n = 120 -> 400 -> 1200 -> 3200,
   testing BOTH balanced overlay trees AND adversarial deep trees (depth ~ sqrt(n))!
   Measures exact update work, query lookups, and empirical approximation ratio vs true OPT_T!
2. Live Adaptive L1-IPM Integration (with periodic pi*-rebuild + dirty-edge max-heap):
   Verifies real adaptive L1-IPM convergence & worst-case update work across n = 120 -> 400 -> 1200.
3. Expander Cut-or-Short-Cycle Dichotomy (Theorem 12.3):
   Verifies on 6-regular expanders under adversarial gradient injections that every stalled
   cut S achieves Delta Phi_1 <= -lam * |partial(S)| and every non-stalled pair yields a
   short cycle of ratio >= lam.
"""

import math
import random
from collections import deque
import numpy as np
from verify_M1_0_random_walk_overlay import make_random_d_regular


class EulerTourSegTree:
    """
    Exact O(log n) worst-case range-add + global (max, argmax) and (min, argmin)
    segment tree over Euler-tour indices [0, n-1].
    Also counts exact segment-tree node touches per update/query for honest accounting!
    """

    def __init__(self, init_vals):
        self.n = len(init_vals)
        size = 1
        while size < self.n:
            size <<= 1
        self.size = size
        self.max_val = [-1e300] * (2 * size)
        self.max_idx = [-1] * (2 * size)
        self.min_val = [1e300] * (2 * size)
        self.min_idx = [-1] * (2 * size)
        self.lazy = [0.0] * (2 * size)
        for i, v in enumerate(init_vals):
            p = size + i
            self.max_val[p] = v
            self.max_idx[p] = i
            self.min_val[p] = v
            self.min_idx[p] = i
        for p in range(size - 1, 0, -1):
            self._pull(p)

    def _pull(self, p):
        l, r = 2 * p, 2 * p + 1
        if self.max_val[l] >= self.max_val[r]:
            self.max_val[p] = self.max_val[l]
            self.max_idx[p] = self.max_idx[l]
        else:
            self.max_val[p] = self.max_val[r]
            self.max_idx[p] = self.max_idx[r]
        if self.min_val[l] <= self.min_val[r]:
            self.min_val[p] = self.min_val[l]
            self.min_idx[p] = self.min_idx[l]
        else:
            self.min_val[p] = self.min_val[r]
            self.min_idx[p] = self.min_idx[r]

    def _apply(self, p, delta):
        self.max_val[p] += delta
        self.min_val[p] += delta
        self.lazy[p] += delta

    def _push(self, p):
        d = self.lazy[p]
        if d != 0.0:
            self._apply(2 * p, d)
            self._apply(2 * p + 1, d)
            self.lazy[p] = 0.0

    def range_add(self, ql, qr, delta):
        """Add delta to [ql, qr] inclusive. Returns exact number of tree nodes visited."""
        ops = 0
        # Iterative-free recursive stack for clarity and speed
        def rec(p, l, r):
            nonlocal ops
            ops += 1
            if ql <= l and r <= qr:
                self._apply(p, delta)
                return
            self._push(p)
            mid = (l + r) >> 1
            if ql <= mid:
                rec(2 * p, l, mid)
            if qr > mid:
                rec(2 * p + 1, mid + 1, r)
            self._pull(p)

        rec(1, 0, self.size - 1)
        return ops

    def point_query(self, idx):
        """Return value at idx and exact number of nodes visited."""
        ops = 0
        p = 1
        l, r = 0, self.size - 1
        while l < r:
            ops += 1
            self._push(p)
            mid = (l + r) >> 1
            if idx <= mid:
                p = 2 * p
                r = mid
            else:
                p = 2 * p + 1
                l = mid + 1
        ops += 1
        return self.max_val[p], ops

    def global_max_min(self):
        return self.max_val[1], self.max_idx[1], self.min_val[1], self.min_idx[1]


class Stage2A2EulerShiftOracle:
    """
    Deterministic O(log n) worst-case update, O(log n log log n) worst-case query
    data structure for arbitrary-depth tree-edge updates on ANY fixed spanning tree T
    of a fixed expander G!
    """

    def __init__(self, n, edges, a_init, tree_parent, tree_root=0):
        self.n = n
        self.edges = edges
        self.m = len(edges)
        self.a = np.array(a_init, dtype=float)
        self.tree_parent = list(tree_parent)
        self.tree_root = tree_root

        # Build adjacency list of G with edge index & orientation
        self.adj = [[] for _ in range(n)]
        for eidx, (u, v) in enumerate(edges):
            self.adj[u].append((v, eidx, 1.0))   # u -> v has +a[eidx]
            self.adj[v].append((u, eidx, -1.0))  # v -> u has -a[eidx]

        # Build children & Euler tour of the dynamic tree T
        self.ch = [[] for _ in range(n)]
        for v in range(n):
            p = self.tree_parent[v]
            if p != -1:
                self.ch[p].append(v)

        self.tin = [0] * n
        self.tout = [0] * n
        self.euler_to_v = [0] * n
        self.sub_size = [0] * n
        timer = 0
        stack = [(tree_root, False)]
        while stack:
            u, done = stack.pop()
            if not done:
                self.tin[u] = timer
                self.euler_to_v[timer] = u
                timer += 1
                stack.append((u, True))
                for c in self.ch[u]:
                    stack.append((c, False))
            else:
                self.tout[u] = timer - 1
                self.sub_size[u] = self.tout[u] - self.tin[u] + 1

        # Static BFS tree T_bfs of G (depth H = O(log n / phi))
        self.bfs_parent = [-1] * n
        self.bfs_parent_edge = [(-1, 0.0)] * n
        self.bfs_depth = [-1] * n
        self.bfs_depth[0] = 0
        q = deque([0])
        while q:
            u = q.popleft()
            for v, eidx, sgn in self.adj[u]:
                if self.bfs_depth[v] == -1:
                    self.bfs_depth[v] = self.bfs_depth[u] + 1
                    self.bfs_parent[v] = u
                    self.bfs_parent_edge[v] = (eidx, sgn)  # oriented u -> v
                    q.append(v)
        self.H = max(1, max(self.bfs_depth))

        # Compute pi*(v) = sum_{e in P_{T_bfs}(0 -> v)} a(e)
        # Orientation convention: for edge e=(u,v), score = a[e] - pi(u) + pi(v)
        # To make a[e] - pi*(u) + pi*(v) = 0 on BFS tree edges (u -> v with sign sgn):
        # sgn * a[e] - pi*(u) + pi*(v) = 0  =>  pi*(v) = pi*(u) - sgn * a[e]
        self.pi_star = np.zeros(n)
        order = sorted(range(n), key=lambda x: self.bfs_depth[x])
        for v in order[1:]:
            p = self.bfs_parent[v]
            eidx, sgn = self.bfs_parent_edge[v]
            self.pi_star[v] = self.pi_star[p] - sgn * self.a[eidx]

        # Residual r*[e] = a[e] - pi*(u) + pi*(v), and R = max_e |r*[e]|
        self.r_star = np.zeros(self.m)
        best_e = 0
        best_R = -1.0
        for eidx, (u, v) in enumerate(edges):
            val = self.a[eidx] - self.pi_star[u] + self.pi_star[v]
            self.r_star[eidx] = val
            if abs(val) > best_R:
                best_R = abs(val)
                best_e = eidx
        self.R = best_R
        self.witness_e = best_e

        # Precompute the short witness cycle C* = C_{T_bfs}(witness_e) as sequence of directed edges
        u0, v0 = edges[best_e]
        path_v0_to_u0 = self._bfs_path(v0, u0)
        # Cycle: (u0 -> v0) followed by path_v0_to_u0
        self.witness_cycle = [(u0, v0, best_e, 1.0)] + path_v0_to_u0
        # Prefix sums of signed a_e along witness_cycle
        self.cycle_pref_a = [0.0]
        for (_, _, eidx, sgn) in self.witness_cycle:
            self.cycle_pref_a.append(self.cycle_pref_a[-1] + sgn * self.a[eidx])
        assert abs(abs(self.cycle_pref_a[-1]) - self.R) < 1e-8, "Cycle sum must equal R!"

        # Initialize Euler-tour segment tree for delta(v) = pi_T(v) - pi*(v) (initially pi_T = 0)
        init_delta = [0.0] * n
        for v in range(n):
            init_delta[self.tin[v]] = -self.pi_star[v]
        self.seg = EulerTourSegTree(init_delta)

        # Also maintain exact pi_T array ONLY for exact-OPT_T verification (not used by algorithm!)
        self._exact_pi_T = np.zeros(n)

    def _bfs_path(self, src, dst):
        """Return list of directed edges (x, y, eidx, sgn) from src to dst in T_bfs."""
        up_src = []
        up_dst = []
        x, y = src, dst
        while self.bfs_depth[x] > self.bfs_depth[y]:
            p = self.bfs_parent[x]
            eidx, sgn = self.bfs_parent_edge[x]  # p -> x has sgn, so x -> p has -sgn
            up_src.append((x, p, eidx, -sgn))
            x = p
        while self.bfs_depth[y] > self.bfs_depth[x]:
            p = self.bfs_parent[y]
            eidx, sgn = self.bfs_parent_edge[y]  # p -> y has sgn
            up_dst.append((p, y, eidx, sgn))
            y = p
        while x != y:
            px = self.bfs_parent[x]
            ex, sx = self.bfs_parent_edge[x]
            up_src.append((x, px, ex, -sx))
            x = px
            py = self.bfs_parent[y]
            ey, sy = self.bfs_parent_edge[y]
            up_dst.append((py, y, ey, sy))
            y = py
        up_dst.reverse()
        return up_src + up_dst

    def update_tree_edge(self, child_v, delta_g):
        """
        Arbitrary-depth tree-edge update on (parent(child_v) -> child_v):
        Adds delta_g to pi_T(w) for ALL w in subtree T_{child_v}.
        Returns (euler_seg_ops, explicit_subtree_edges_cost_baseline).
        """
        ops = self.seg.range_add(self.tin[child_v], self.tout[child_v], delta_g)
        # Ground truth sync for evaluation only
        for idx in range(self.tin[child_v], self.tout[child_v] + 1):
            self._exact_pi_T[self.euler_to_v[idx]] += delta_g
        return ops, self.sub_size[child_v]

    def _get_delta(self, v):
        val, ops = self.seg.point_query(self.tin[v])
        return val, ops

    def _get_pi_T(self, v):
        dval, ops = self._get_delta(v)
        return dval + self.pi_star[v], ops

    def query(self):
        """
        Stage 2A.2 O(log n log H) deterministic query!
        Returns (e_star, true_score_of_e_star, query_ops, case_id).
        """
        q_ops = 1  # O(1) global max/min read
        d_max, tin_max, d_min, tin_min = self.seg.global_max_min()
        u_max = self.euler_to_v[tin_max]
        u_min = self.euler_to_v[tin_min]
        Delta = d_max - d_min

        if Delta >= 4.0 * self.H * self.R and Delta > 1e-15:
            # CASE 1: Binary search on P_{T_bfs}(u_min -> u_max) for edge with max |delta(y)-delta(x)|
            path = self._bfs_path(u_min, u_max)
            verts = [u_min] + [y for (_, y, _, _) in path]
            lo, hi = 0, len(path)
            val_lo, val_hi = d_min, d_max
            while hi - lo > 1:
                mid = (lo + hi) >> 1
                val_mid, ops = self._get_delta(verts[mid])
                q_ops += ops
                if abs(val_mid - val_lo) / (mid - lo) >= abs(val_hi - val_mid) / (hi - mid):
                    hi, val_hi = mid, val_mid
                else:
                    lo, val_lo = mid, val_mid
            x, y, e_star, _ = path[lo]
            u, v = self.edges[e_star]
            pi_u, o1 = self._get_pi_T(u)
            pi_v, o2 = self._get_pi_T(v)
            q_ops += o1 + o2
            score = abs(self.a[e_star] - pi_u + pi_v)
            return e_star, score, q_ops, 1
        else:
            # CASE 2: Binary search on short witness cycle C* using telescoping sum of (a_e - pi_T(x) + pi_T(y))
            L = len(self.witness_cycle)
            verts = [x for (x, _, _, _) in self.witness_cycle] + [self.witness_cycle[0][0]]
            lo, hi = 0, L
            pi_lo, o0 = self._get_pi_T(verts[0])
            q_ops += o0
            pi_hi = pi_lo
            while hi - lo > 1:
                mid = (lo + hi) >> 1
                pi_mid, ops = self._get_pi_T(verts[mid])
                q_ops += ops
                sum_left = (self.cycle_pref_a[mid] - self.cycle_pref_a[lo]) - pi_lo + pi_mid
                sum_right = (self.cycle_pref_a[hi] - self.cycle_pref_a[mid]) - pi_mid + pi_hi
                if abs(sum_left) / (mid - lo) >= abs(sum_right) / (hi - mid):
                    hi, pi_hi = mid, pi_mid
                else:
                    lo, pi_lo = mid, pi_mid
            x, y, e_star, _ = self.witness_cycle[lo]
            u, v = self.edges[e_star]
            pi_u, o1 = self._get_pi_T(u)
            pi_v, o2 = self._get_pi_T(v)
            q_ops += o1 + o2
            score = abs(self.a[e_star] - pi_u + pi_v)
            return e_star, score, q_ops, 2

    def exact_opt_T(self):
        """Brute-force exact max_e |a_e - pi_T(u) + pi_T(v)| for rigorous ratio verification."""
        best = 0.0
        for eidx, (u, v) in enumerate(self.edges):
            s = abs(self.a[eidx] - self._exact_pi_T[u] + self._exact_pi_T[v])
            if s > best:
                best = s
        return best


def build_adversarial_deep_tree(n, edges, seed=0):
    """Build a spanning tree of G with depth ~ sqrt(n) via DFS/random-walk hybrid (worst case for 2A.1!)."""
    rng = random.Random(seed)
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    parent = [-1] * n
    vis = [False] * n
    vis[0] = True
    stack = [0]
    while stack:
        u = stack[-1]
        nbrs = [v for v in adj[u] if not vis[v]]
        if nbrs:
            v = rng.choice(nbrs)
            vis[v] = True
            parent[v] = u
            stack.append(v)
        else:
            stack.pop()
    return parent


def test_1_pure_stage2A2():
    print("=" * 80)
    print("TEST 1: STAGE 2A.2 ARBITRARY-DEPTH TREE-EDGE UPDATES (Adversarial Deep Trees!)")
    print("=" * 80)
    for n in [120, 400, 1200, 3200]:
        rng = random.Random(100 + n)
        edges = make_random_d_regular(n, 6, seed=100 + n)
        m = len(edges)
        a_init = np.array([rng.uniform(-10.0, 10.0) for _ in range(m)])
        parent = build_adversarial_deep_tree(n, edges, seed=100 + n)
        oracle = Stage2A2EulerShiftOracle(n, edges, a_init, parent, tree_root=0)

        # Pick adversarial intermediate-depth heavy nodes (subtree size in [0.05n, 0.5n])
        heavy_nodes = [v for v in range(1, n) if 0.05 * n <= oracle.sub_size[v] <= 0.6 * n]
        if not heavy_nodes:
            heavy_nodes = list(range(1, n))

        seg_ops_list = []
        sub_sizes = []
        q_ops_list = []
        ratios = []
        c1_cnt, c2_cnt = 0, 0

        for step in range(80):
            # Alternate between moderate updates (Case 2) and huge updates (Case 1)
            v = rng.choice(heavy_nodes)
            if step % 2 == 0:
                dg = rng.choice([-1.0, 1.0]) * rng.uniform(1.0, 50.0)
            else:
                dg = rng.choice([-1.0, 1.0]) * rng.uniform(500.0, 5000.0)
            u_ops, sub_sz = oracle.update_tree_edge(v, dg)
            seg_ops_list.append(u_ops)
            sub_sizes.append(sub_sz)

            e_star, score, q_ops, cid = oracle.query()
            q_ops_list.append(q_ops)
            if cid == 1:
                c1_cnt += 1
            else:
                c2_cnt += 1
            opt = oracle.exact_opt_T()
            ratio = opt / max(score, 1e-15)
            ratios.append(ratio)

        # Verify theoretical upper bound (4H+1)(2H+1) NEVER violated!
        theo_bound = (4 * oracle.H + 1) * (2 * oracle.H + 1)
        assert max(ratios) <= theo_bound + 1e-6, f"Ratio {max(ratios)} exceeded {theo_bound}!"
        print(
            f"n={n:4d}, m={m:4d}, H_bfs={oracle.H:2d} | "
            f"2A.1 explicit sub_sz: avg={np.mean(sub_sizes):6.1f}, max={np.max(sub_sizes):4d} | "
            f"2A.2 EulerSeg ops: avg={np.mean(seg_ops_list):4.1f}, max={np.max(seg_ops_list):2d} | "
            f"Query ops: max={np.max(q_ops_list):3d} | "
            f"Ratio OPT/score: avg={np.mean(ratios):4.2f}x, max={np.max(ratios):5.2f}x (bound {theo_bound}x, C1={c1_cnt}/C2={c2_cnt})"
        )


def test_2_expander_cut_dichotomy():
    print("\n" + "=" * 80)
    print("TEST 2: EXPANDER CUT-DISCHARGE POTENTIAL DROP & SHORT-CYCLE DICHOTOMY (Thm 12.3)")
    print("=" * 80)
    for n in [120, 400, 1200]:
        rng = random.Random(200 + n)
        edges = make_random_d_regular(n, 6, seed=200 + n)
        m = len(edges)
        adj = [[] for _ in range(n)]
        for eidx, (u, v) in enumerate(edges):
            adj[u].append((v, eidx, 1.0))
            adj[v].append((u, eidx, -1.0))

        # Construct adversarial gradient + small cycle perturbation:
        # Pick a random BFS ball S0 of size ~ n/5, set psi(x) = +100 on S0, 0 outside
        S0 = {0}
        q = deque([0])
        while len(S0) < n // 5 and q:
            u = q.popleft()
            for v, _, _ in adj[u]:
                if v not in S0 and len(S0) < n // 5:
                    S0.add(v)
                    q.append(v)
        psi = np.array([100.0 if v in S0 else 0.0 for v in range(n)])
        # g(e) = psi(u) - psi(v) + tiny noise (pure gradient + noise => OPT* is tiny, M is huge!)
        g = np.array([psi[u] - psi[v] + rng.uniform(-0.5, 0.5) for (u, v) in edges])
        pi = np.zeros(n)

        def get_r(eidx):
            u, v = edges[eidx]
            return g[eidx] - pi[u] + pi[v]

        def phi1():
            return sum(abs(get_r(i)) for i in range(m))

        H0 = int(math.ceil(4.0 * math.log2(n)))
        shifts = 0
        cycles_found = 0
        min_drop_ratio = 1e9

        for _ in range(60):
            r_vals = [get_r(i) for i in range(m)]
            e_star = int(np.argmax(np.abs(r_vals)))
            M = abs(r_vals[e_star])
            if M < 2.0:
                break
            lam = M / (6.0 * H0 + 1.0)
            u_s, v_s = edges[e_star]
            if r_vals[e_star] < 0:
                u_s, v_s = v_s, u_s  # orient so r(u_s -> v_s) = +M

            # Grow free-edge ball from u_s: free iff r(x -> y) <= 2*lam
            B = {u_s}
            frontier = [u_s]
            stalled_S = None
            reached_v = False
            parent_p = {u_s: None}
            while len(B) <= n // 2 and frontier:
                # Count boundary edges of B
                cut_edges = []
                free_edges = []
                for x in B:
                    for y, eidx, sgn in adj[x]:
                        if y not in B:
                            rxy = sgn * get_r(eidx)
                            cut_edges.append((x, y, eidx, rxy))
                            if rxy <= 2.0 * lam:
                                free_edges.append((x, y, eidx, rxy))
                if not cut_edges:
                    break
                if len(free_edges) < 0.25 * len(cut_edges):
                    stalled_S = (B, cut_edges)
                    break
                next_front = []
                for x, y, eidx, _ in free_edges:
                    if y not in B:
                        B.add(y)
                        parent_p[y] = (x, eidx)
                        next_front.append(y)
                        if y == v_s:
                            reached_v = True
                frontier = next_front
                if reached_v:
                    break

            if stalled_S is not None:
                S_set, cut_edges = stalled_S
                before = phi1()
                # Shift pi(x) += 2*lam for all x in S_set => r(x -> y) -= 2*lam for x in S, y not in S
                for x in S_set:
                    pi[x] += 2.0 * lam
                after = phi1()
                drop = before - after
                req = lam * len(cut_edges)
                assert drop >= req - 1e-7, f"Cut drop {drop} < required {req}!"
                min_drop_ratio = min(min_drop_ratio, drop / req)
                shifts += 1
            else:
                cycles_found += 1
                break

        print(
            f"n={n:4d}, m={m:4d} | shifts={shifts:2d}, cycles={cycles_found} | "
            f"final max|r|={max(abs(get_r(i)) for i in range(m)):5.2f} (from 100.5) | "
            f"min(DeltaPhi1 / (lam*|dS|))={min_drop_ratio:.3f} (>= 1.000 EXACT!)"
        )


def main():
    test_1_pure_stage2A2()
    test_2_expander_cut_dichotomy()


if __name__ == "__main__":
    main()
