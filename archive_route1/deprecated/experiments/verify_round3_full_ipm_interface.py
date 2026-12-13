"""
Round 3 Full 5-Op IPM Interface Prototype on M1.0 Random-Walk Overlay:
Implements ALL FIVE IPM oracle operations flagged in ref/10.png - 12.png:
  1. UpdateGradient(e, g_new)
  2. UpdateLength(e, ell_new) with exact LCA-cancelled denominator D_e^lca
  3. Query() -> edge e* maximizing |g^T C_R(e)| / D_e^lca
  4. Push(e*, eta) -> explicitly walks the O(polylog n) hops of C_R(e*) and updates f
  5. Detect() -> catches every edge whose slack shifted by >= 10% and triggers updates!

Runs an ACTUAL END-TO-END L1-IPM Min-Cost Flow solver on a 6-regular expander using
this M1.0 oracle, AND compares:
  - Convergence of c^T f -> F*,
  - True ratio vs proxy ratio |g^T C_R(e*)| / D_{e*}^lca,
  - Actual adaptive update work (# of affected edges per gradient/length update inside real IPM)
    versus oblivious random updates!
"""

import math
import random
import numpy as np
from verify_M1_0_random_walk_overlay import DynamicRandomWalkOverlay, make_random_d_regular


class FullIPMOverlayOracle:
    """
    Wraps our M1.0 Random-Walk Overlay with the full 5-operation IPM interface:
    UpdateGradient, UpdateLength, Query (length-normalized proxy), Push, Detect.
    """

    def __init__(self, n, edges, g_init, ell_init, walk_len=16, c_mult=2, seed=42):
        self.n = n
        self.edges = list(edges)
        self.m = len(edges)
        self.edge_to_idx = {}
        for idx, (u, v) in enumerate(self.edges):
            self.edge_to_idx[(u, v)] = (idx, +1)
            self.edge_to_idx[(v, u)] = (idx, -1)

        self.g = np.array(g_init, dtype=float)
        self.ell = np.array(ell_init, dtype=float)
        self.ds = DynamicRandomWalkOverlay(n, edges, walk_len=walk_len, c_mult=c_mult, seed=seed)

        # Build BFS tree children, depth, and one witness walk per overlay tree edge
        self.ch = [[] for _ in range(n)]
        for v in range(n):
            if self.ds.parent[v] != -1:
                self.ch[self.ds.parent[v]].append(v)

        # For each non-root vertex v, store the explicit directed walk from v -> parent[v]
        # as a list of (edge_idx, sign) pairs!
        self.up_walk = [[] for _ in range(n)]
        self.edge_to_tree_children = [set() for _ in range(self.m)]
        assigned = set()
        for wid, path in self.ds.walks.items():
            a, b = path[0], path[-1]
            if self.ds.parent[b] == a and b not in assigned:
                # walk goes a -> b, so b -> parent[b]=a is REVERSED path
                rev_steps = []
                for s in range(len(path) - 1, 0, -1):
                    x, y = path[s], path[s - 1]
                    if x != y:
                        eidx, sgn = self.edge_to_idx[(x, y)]
                        rev_steps.append((eidx, sgn))
                        self.edge_to_tree_children[eidx].add(b)
                self.up_walk[b] = rev_steps
                assigned.add(b)
            elif self.ds.parent[a] == b and a not in assigned:
                # walk goes a -> b = parent[a], forward!
                fwd_steps = []
                for s in range(len(path) - 1):
                    x, y = path[s], path[s + 1]
                    if x != y:
                        eidx, sgn = self.edge_to_idx[(x, y)]
                        fwd_steps.append((eidx, sgn))
                        self.edge_to_tree_children[eidx].add(a)
                self.up_walk[a] = fwd_steps
                assigned.add(a)

        # Precompute root potentials pi[v] = <g, Q(v)> and lam[v] = <ell, |Q(v)|>
        self.pi = np.zeros(n)
        self.lam = np.zeros(n)
        self._recompute_potentials_from(self.ds.root)

        # Precompute LCA on T_hat for every original edge e=(u, v)
        self.lca_of_edge = [self._lca(u, v) for (u, v) in self.edges]

        # Maintain exact proxy scores |g^T C_R(e)| / D_e^lca for every edge e
        self.grad_C = np.zeros(self.m)
        self.D_lca = np.zeros(self.m)
        self.proxy_score = np.zeros(self.m)
        for idx in range(self.m):
            self._recompute_edge_score(idx)

    def _lca(self, u, v):
        while self.ds.dist[u] > self.ds.dist[v]:
            u = self.ds.parent[u]
        while self.ds.dist[v] > self.ds.dist[u]:
            v = self.ds.parent[v]
        while u != v:
            u = self.ds.parent[u]
            v = self.ds.parent[v]
        return u

    def _walk_g_and_ell(self, v):
        wg = 0.0
        wl = 0.0
        for eidx, sgn in self.up_walk[v]:
            wg += sgn * self.g[eidx]
            wl += self.ell[eidx]
        return wg, wl

    def _recompute_potentials_from(self, start_v):
        """Recompute pi and lam strictly inside subtree of start_v; return list of touched vertices."""
        touched = []
        stack = [start_v]
        while stack:
            v = stack.pop()
            touched.append(v)
            p = self.ds.parent[v]
            if p == -1:
                self.pi[v] = 0.0
                self.lam[v] = 0.0
            else:
                wg, wl = self._walk_g_and_ell(v)
                self.pi[v] = self.pi[p] + wg
                self.lam[v] = self.lam[p] + wl
            for c in self.ch[v]:
                stack.append(c)
        return touched

    def _recompute_edge_score(self, idx):
        u, v = self.edges[idx]
        w = self.lca_of_edge[idx]
        # C_R(e) = 1_e - (Q(v) - Q(u))? Check sign:
        # Q(u) goes u -> root (B^T Q(u) = 1_root - 1_u)
        # B^T 1_e = 1_v - 1_u = B^T (Q(u) - Q(v))
        # So C_R(e) = 1_e - (Q(u) - Q(v)) = 1_e - Q(u) + Q(v) has B^T C_R(e) = 0!
        gC = self.g[idx] - self.pi[u] + self.pi[v]
        Dlca = self.ell[idx] + (self.lam[u] - self.lam[w]) + (self.lam[v] - self.lam[w])
        self.grad_C[idx] = gC
        self.D_lca[idx] = Dlca
        self.proxy_score[idx] = abs(gC) / Dlca

    def update_edge_params(self, eidx, g_new, ell_new):
        """
        UpdateGradient + UpdateLength on edge eidx.
        Only touches subtrees of overlay tree edges containing eidx!
        Returns number of original edges whose proxy score was updated.
        """
        self.g[eidx] = g_new
        self.ell[eidx] = ell_new
        affected_verts = set()
        for child_v in self.edge_to_tree_children[eidx]:
            affected_verts.update(self._recompute_potentials_from(child_v))
        affected_edges = {eidx}
        for x in affected_verts:
            for y in self.ds.adj[x]:
                idx, _ = self.edge_to_idx[(x, y)]
                affected_edges.add(idx)
        for idx in affected_edges:
            self._recompute_edge_score(idx)
        return len(affected_edges)

    def query(self):
        """Returns best edge e* maximizing |g^T C_R(e)| / D_e^lca."""
        best_idx = int(np.argmax(self.proxy_score))
        return best_idx, self.grad_C[best_idx], self.D_lca[best_idx], self.proxy_score[best_idx]

    def extract_cycle_vector(self, idx):
        """Explicitly walks O(polylog n) hops of C_R(idx) below LCA(u, v)."""
        u, v = self.edges[idx]
        w = self.lca_of_edge[idx]
        # C_R(e) = 1_e - Q(u -> w) + Q(v -> w)
        cyc = {idx: 1.0}
        curr = u
        while curr != w:
            for eidx, sgn in self.up_walk[curr]:
                cyc[eidx] = cyc.get(eidx, 0.0) - sgn
            curr = self.ds.parent[curr]
        curr = v
        while curr != w:
            for eidx, sgn in self.up_walk[curr]:
                cyc[eidx] = cyc.get(eidx, 0.0) + sgn
            curr = self.ds.parent[curr]
        return {k: val for k, val in cyc.items() if abs(val) > 1e-12}


def main():
    print("=" * 74)
    print("ROUND 3 END-TO-END TEST: Full 5-Op L1-IPM Driven by M1.0 Overlay Oracle")
    print("=" * 74)
    rng = random.Random(42)
    n = 120
    edges = make_random_d_regular(n, 6, seed=42)
    m = len(edges)

    # Incidence matrix Bt for exact verification
    Bt = np.zeros((n, m))
    for idx, (u, v) in enumerate(edges):
        Bt[u, idx] = -1.0
        Bt[v, idx] = +1.0

    # Random edge costs c in [-1, 1], capacities [0, 1], interior start f0 = 0.5
    c = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
    f0 = np.full(m, 0.5)

    # Compute exact optimal vertex circulation f* via Bellman-Ford cycle canceling
    f_star = f0.copy()
    while True:
        dist = [0.0] * n
        par = [(-1, -1, 0)] * n
        last_u = -1
        for _ in range(n):
            last_u = -1
            for idx, (u, v) in enumerate(edges):
                if f_star[idx] < 1.0 - 1e-12 and dist[u] + c[idx] < dist[v] - 1e-12:
                    dist[v] = dist[u] + c[idx]
                    par[v] = (u, idx, +1)
                    last_u = v
                if f_star[idx] > 1e-12 and dist[v] - c[idx] < dist[u] - 1e-12:
                    dist[u] = dist[v] - c[idx]
                    par[u] = (v, idx, -1)
                    last_u = u
            if last_u == -1:
                break
        if last_u == -1:
            break
        curr = last_u
        for _ in range(n):
            curr = par[curr][0]
        cyc = []
        st = curr
        while True:
            p, idx, d = par[curr]
            cyc.append((idx, d))
            curr = p
            if curr == st:
                break
        bn = min((1.0 - f_star[idx]) if d == 1 else f_star[idx] for idx, d in cyc)
        if bn <= 1e-12:
            break
        for idx, d in cyc:
            f_star[idx] += d * bn
    F_star = float(c @ f_star)
    init_gap = float(c @ f0) - F_star
    print(f"Expander: n={n}, m={m}, initial cost gap c^T(f0 - f*) = {init_gap:.4f}")

    # L1-IPM parameters
    alpha = 1.0 / (50.0 * math.log(m * 100.0))
    f = f0.copy()
    f_ref = f.copy()

    def compute_edge_g_ell(idx, gap_val):
        sp = 1.0 - f[idx]
        sm = f[idx]
        g_e = (20.0 * m / gap_val) * c[idx] + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))
        ell_e = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        return g_e, ell_e

    gap = init_gap
    g_arr = np.zeros(m)
    ell_arr = np.zeros(m)
    for i in range(m):
        g_arr[i], ell_arr[i] = compute_edge_g_ell(i, gap)

    oracle = FullIPMOverlayOracle(n, edges, g_arr, ell_arr, walk_len=14, c_mult=2, seed=42)

    # Measure oblivious baseline update work first
    obl_works = []
    for _ in range(50):
        e_rand = rng.randrange(m)
        obl_works.append(oracle.update_edge_params(e_rand, g_arr[e_rand], ell_arr[e_rand]))

    # Run 400 L1-IPM iterations using ONLY our 5-op M1.0 Oracle!
    adaptive_works = []
    max_cons_err = 0.0
    proxy_valid_violations = 0
    gap_ref = gap
    total_detected_updates = 0
    avg_cycle_hops = []

    for it in range(400):
        gap = float(c @ f) - F_star
        if gap < 0.05 * init_gap:
            break
        # Refresh global cost scaling whenever gap drops by factor 1.2 (happens O(log(mU)) times!)
        if gap <= gap_ref / 1.2:
            gap_ref = gap
            for i in range(m):
                g_i, ell_i = compute_edge_g_ell(i, gap_ref)
                oracle.g[i] = g_i
                oracle.ell[i] = ell_i
            oracle._recompute_potentials_from(oracle.ds.root)
            for i in range(m):
                oracle._recompute_edge_score(i)

        # 1. QUERY
        e_best, gC, Dlca, proxy_ratio = oracle.query()
        cyc_dict = oracle.extract_cycle_vector(e_best)
        avg_cycle_hops.append(len(cyc_dict))

        # Check exact conservation & proxy validity: trueLen <= Dlca
        cyc_vec = np.zeros(m)
        for k, val in cyc_dict.items():
            cyc_vec[k] = val
        cons_err = float(np.max(np.abs(Bt @ cyc_vec)))
        max_cons_err = max(max_cons_err, cons_err)
        true_len = sum(oracle.ell[k] * abs(val) for k, val in cyc_dict.items())
        if true_len > Dlca + 1e-9:
            proxy_valid_violations += 1

        # 2. PUSH (explicitly walk only cyc_dict!)
        # Direction to decrease Phi: sign = -sign(gC)
        direction = -1.0 if gC > 0 else 1.0
        # Step size eta = min(0.15, safe slack & cost step)
        eta = 0.15
        scale = direction * (eta / true_len)
        # Ensure strict feasibility and no overshoot of F*
        for k, val in cyc_dict.items():
            step_k = scale * val
            if f[k] + step_k >= 1.0:
                scale *= 0.5 * (1.0 - f[k]) / abs(step_k)
            elif f[k] + step_k <= 0.0:
                scale *= 0.5 * f[k] / abs(step_k)
        c_delta = sum(c[k] * (scale * val) for k, val in cyc_dict.items())
        while gap + c_delta <= 1e-9:
            scale *= 0.5
            c_delta *= 0.5

        # Apply push + 3. DETECT (only on touched edges of cyc_dict!)
        detected = []
        for k, val in cyc_dict.items():
            f[k] += scale * val
            s_ref = min(1.0 - f_ref[k], f_ref[k])
            if abs(f[k] - f_ref[k]) >= 0.1 * s_ref:
                detected.append(k)
                f_ref[k] = f[k]

        # 4. UPDATE (g, ell) for detected edges!
        for k in detected:
            g_k, ell_k = compute_edge_g_ell(k, gap_ref)
            w = oracle.update_edge_params(k, g_k, ell_k)
            adaptive_works.append(w)
            total_detected_updates += 1

    final_gap = float(c @ f) - F_star
    print(f"Completed {it+1} IPM iterations: gap reduced {init_gap:.4f} -> {final_gap:.4f} ({100*(1-final_gap/init_gap):.1f}% reduction!)")
    print(f"Max cycle conservation error:    {max_cons_err:.2e} (expected 0)")
    print(f"Proxy validity violations:       {proxy_valid_violations} (expected 0)")
    print(f"Avg explicit cycle support size: {np.mean(avg_cycle_hops):.1f} edges / push (out of m={m})")
    print(f"Total detected (g,ell) updates:  {total_detected_updates}")
    print(f"Oblivious random update work:    avg={np.mean(obl_works):.1f}, med={np.median(obl_works):.1f} edges")
    if adaptive_works:
        print(f"REAL ADAPTIVE IPM update work:   avg={np.mean(adaptive_works):.1f}, med={np.median(adaptive_works):.1f}, "
              f"max={np.max(adaptive_works)} edges (out of m={m})!")


if __name__ == "__main__":
    main()
