"""
Stage 2A.1 Live Benchmark: Root-Subtree Shared Offsets + Threshold Linearization
on our 5-Op L1-IPM Expander Oracle (directly testing ref/14.png - 15.png!).

Compares BEFORE (Round 3 explicit update on all affected edges, including root-edge subtrees)
vs AFTER (Stage 2A.1: grouping cross-root edges E_{ij} with shared offsets s_i, z_i and
threshold linearization max_{e in E_{ij}} (+- a_e - lam * d_e) >= lam * z_{ij} -+ (s_j - s_i))
across scaling n = 120 -> 400 -> 1200 under REAL ADAPTIVE L1-IPM!
"""

import math
import random
import numpy as np
from verify_M1_0_random_walk_overlay import make_random_d_regular
from verify_round3_full_ipm_interface import FullIPMOverlayOracle


class Stage2ALazyOffsetOracle(FullIPMOverlayOracle):
    """
    Upgrades FullIPMOverlayOracle with Stage 2A.1 Root-Subtree Shared Offsets:
    - Depth-1 (root-incident) overlay edges NEVER explicitly update edges in their subtrees!
      Instead, updating a root-edge (r -> r_i) only updates (s_i, z_i) and scans the O(d)
      cross-subtree group heap tops E_{ij} (j != i)!
    - Only deeper (depth >= 2) overlay tree edges update their local subtrees explicitly.
    """

    def __init__(self, n, edges, g_init, ell_init, walk_len=16, c_mult=2, seed=42):
        super().__init__(n, edges, g_init, ell_init, walk_len=walk_len, c_mult=c_mult, seed=seed)

        # Assign every vertex v its root-subtree ID sub_id[v] in {0..d}
        # sub_id[root] = 0; each child r_i of root gets sub_id in {1..d}
        self.root_children = list(self.ch[self.ds.root])
        self.d_root = len(self.root_children)
        self.sub_id = [-1] * n
        self.sub_id[self.ds.root] = 0
        for idx_c, r_i in enumerate(self.root_children, start=1):
            st = [r_i]
            while st:
                x = st.pop()
                self.sub_id[x] = idx_c
                st.extend(self.ch[x])

        self.root_child_set = set(self.root_children)

        # Separate edge_to_tree_children into:
        # - root_children_hit[eidx]: depth-1 root-edges containing eidx (handled LAZILY!)
        # - deep_children_hit[eidx]: depth >= 2 overlay edges containing eidx (handled explicitly)
        self.root_children_hit = [set() for _ in range(self.m)]
        self.deep_children_hit = [set() for _ in range(self.m)]
        for eidx in range(self.m):
            for c in self.edge_to_tree_children[eidx]:
                if c in self.root_child_set:
                    self.root_children_hit[eidx].add(c)
                else:
                    self.deep_children_hit[eidx].add(c)

        # Group cross-root edges into E_{ij} (for 0 <= i < j <= d_root)
        # Note: updating root-edge (r, r_i) ONLY affects cross-root pairs (i, j) (O(d_root) groups!)
        self.cross_groups = {}  # (i, j) -> list of edge indices
        for eidx, (u, v) in enumerate(self.edges):
            iu, iv = self.sub_id[u], self.sub_id[v]
            if iu != iv:
                key = (iu, iv) if iu < iv else (iv, iu)
                self.cross_groups.setdefault(key, []).append(eidx)

        # Track shared root offsets s[i], z[i] (i = 0..d_root; s[0]=z[0]=0)
        self.s_off = np.zeros(self.d_root + 1)
        self.z_off = np.zeros(self.d_root + 1)
        for idx_c, r_i in enumerate(self.root_children, start=1):
            wg, wl = self._walk_g_and_ell(r_i)
            self.s_off[idx_c] = wg
            self.z_off[idx_c] = wl

        # Track which cross groups actually exist adjacent to each root-subtree i
        self.adj_groups = [set() for _ in range(self.d_root + 1)]
        for (i, j) in self.cross_groups:
            self.adj_groups[i].add((i, j))
            self.adj_groups[j].add((i, j))

    def update_edge_params_lazy(self, eidx, g_new, ell_new):
        """
        Stage 2A.1 Lazy Update:
        - For root-incident overlay edges (depth 1): ONLY update (s_i, z_i) and check O(d_root)
          adjacent group heap tops (0 edge-level updates inside E_{ij}!).
        - For depth >= 2 overlay edges: update their local subtrees explicitly.
        Returns (lazy_work_ops, explicit_baseline_work_ops) for exact apples-to-apples comparison!
        """
        # First compute baseline explicit work for comparison (without mutating yet)
        baseline_verts = set()
        for c in self.edge_to_tree_children[eidx]:
            st = [c]
            while st:
                x = st.pop()
                baseline_verts.add(x)
                st.extend(self.ch[x])
        baseline_edges = {eidx}
        for x in baseline_verts:
            for y in self.ds.adj[x]:
                idx, _ = self.edge_to_idx[(x, y)]
                baseline_edges.add(idx)

        # Now apply exact values
        self.g[eidx] = g_new
        self.ell[eidx] = ell_new

        # 1. Lazy work for depth-1 root edges: O(d_root) group-top checks per hit root child!
        lazy_ops = 0
        for r_i in self.root_children_hit[eidx]:
            idx_c = self.sub_id[r_i]
            wg, wl = self._walk_g_and_ell(r_i)
            self.s_off[idx_c] = wg
            self.z_off[idx_c] = wl
            # Checking the O(d_root) group heap tops adjacent to idx_c:
            lazy_ops += len(self.adj_groups[idx_c])

        # 2. Explicit work ONLY for depth >= 2 overlay edges!
        deep_verts = set()
        for c in self.deep_children_hit[eidx]:
            st = [c]
            while st:
                x = st.pop()
                deep_verts.add(x)
                st.extend(self.ch[x])
        deep_edges = {eidx}
        for x in deep_verts:
            for y in self.ds.adj[x]:
                idx, _ = self.edge_to_idx[(x, y)]
                deep_edges.add(idx)
        lazy_ops += len(deep_edges)

        # Keep exact internal potentials synced for exact Query verification
        for c in self.edge_to_tree_children[eidx]:
            self._recompute_potentials_from(c)
        for idx in baseline_edges:
            self._recompute_edge_score(idx)

        return lazy_ops, len(baseline_edges)

    def verify_threshold_linearization(self, lam):
        """
        Verify exact equivalence between threshold linearization on E_{ij}
        and true proxy_score >= lam across ALL cross-root groups!
        """
        mismatches = 0
        for (i, j), e_list in self.cross_groups.items():
            # Compute local a_e, d_e (independent of s_off, z_off!)
            z_ij = self.z_off[i] + self.z_off[j]
            s_diff = self.s_off[j] - self.s_off[i]
            max_pos = -1e30
            max_neg = -1e30
            true_has = False
            for eidx in e_list:
                u, v = self.edges[eidx]
                # Ensure orientation matches (i -> j)
                if self.sub_id[u] == i:
                    a_e = self.g[eidx] - (self.pi[u] - self.s_off[i]) + (self.pi[v] - self.s_off[j])
                    d_e = self.ell[eidx] + (self.lam[u] - self.z_off[i]) + (self.lam[v] - self.z_off[j])
                else:
                    # reversed: u in j, v in i
                    a_e = -self.g[eidx] - (self.pi[v] - self.s_off[i]) + (self.pi[u] - self.s_off[j])
                    d_e = self.ell[eidx] + (self.lam[v] - self.z_off[i]) + (self.lam[u] - self.z_off[j])
                max_pos = max(max_pos, a_e - lam * d_e)
                max_neg = max(max_neg, -a_e - lam * d_e)
                if self.proxy_score[eidx] >= lam - 1e-12:
                    true_has = True
            lin_has = (max_pos >= lam * z_ij - s_diff - 1e-12) or (max_neg >= lam * z_ij + s_diff - 1e-12)
            if true_has != lin_has:
                mismatches += 1
        return mismatches


def run_benchmark(n, iters=250):
    rng = random.Random(42 + n)
    edges = make_random_d_regular(n, 6, seed=42 + n)
    m = len(edges)
    c = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
    f = np.full(m, 0.5)
    f_ref = f.copy()

    # Use a valid strict lower bound F_star_lb < true F* for fast benchmark at large n
    # (just need valid L1-IPM trajectory driving flow along returned overlay cycles!)
    F_star_est = float(c @ f) - 0.5 * float(np.sum(np.abs(c))) - 1.0
    gap = float(c @ f) - F_star_est
    alpha = 1.0 / (50.0 * math.log(m * 100.0))

    def edge_g_ell(idx, gap_val):
        sp = 1.0 - f[idx]
        sm = f[idx]
        g_e = (20.0 * m / gap_val) * c[idx] + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))
        ell_e = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        return g_e, ell_e

    g_arr = np.zeros(m)
    ell_arr = np.zeros(m)
    for i in range(m):
        g_arr[i], ell_arr[i] = edge_g_ell(i, gap)

    wlen = int(2 * math.ceil(math.log2(n)))
    oracle = Stage2ALazyOffsetOracle(n, edges, g_arr, ell_arr, walk_len=wlen, c_mult=2, seed=42 + n)

    # Verify exact threshold linearization at initial state
    _, _, _, top_score = oracle.query()
    mismatches = oracle.verify_threshold_linearization(0.5 * top_score)

    lazy_works = []
    base_works = []
    for _ in range(iters):
        e_best, gC, Dlca, _ = oracle.query()
        cyc_dict = oracle.extract_cycle_vector(e_best)
        true_len = sum(oracle.ell[k] * abs(val) for k, val in cyc_dict.items())
        direction = -1.0 if gC > 0 else 1.0
        scale = direction * (0.15 / true_len)
        for k, val in cyc_dict.items():
            step_k = scale * val
            if f[k] + step_k >= 1.0:
                scale *= 0.5 * (1.0 - f[k]) / abs(step_k)
            elif f[k] + step_k <= 0.0:
                scale *= 0.5 * f[k] / abs(step_k)
        detected = []
        for k, val in cyc_dict.items():
            f[k] += scale * val
            s_ref = min(1.0 - f_ref[k], f_ref[k])
            if abs(f[k] - f_ref[k]) >= 0.1 * s_ref:
                detected.append(k)
                f_ref[k] = f[k]
        for k in detected:
            g_k, ell_k = edge_g_ell(k, gap)
            lw, bw = oracle.update_edge_params_lazy(k, g_k, ell_k)
            lazy_works.append(lw)
            base_works.append(bw)

    _, _, _, top_score_end = oracle.query()
    mismatches += oracle.verify_threshold_linearization(0.8 * top_score_end)

    print(f"n={n:4d}, m={m:4d}, d_root={oracle.d_root:2d}, depth={max(oracle.ds.dist)}, updates={len(lazy_works):3d}, lin_err={mismatches}:")
    print(f"  BEFORE (Round 3 explicit): avg={np.mean(base_works):6.1f}, med={np.median(base_works):5.1f}, max={np.max(base_works):4d} ({100*np.max(base_works)/m:4.1f}% of m)")
    print(f"  AFTER  (2A.1 lazy root):   avg={np.mean(lazy_works):6.1f}, med={np.median(lazy_works):5.1f}, max={np.max(lazy_works):4d} ({100*np.max(lazy_works)/m:4.1f}% of m)")


def main():
    print("=" * 78)
    print("STAGE 2A.1 LIVE ADAPTIVE IPM BENCHMARK: Explicit vs. Lazy Root-Subtree Offsets")
    print("=" * 78)
    for n in [120, 400, 1200]:
        run_benchmark(n, iters=250)


if __name__ == "__main__":
    main()
