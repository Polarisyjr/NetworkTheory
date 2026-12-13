"""
Brutal Deep-Saturation Stress Test of Pure Dynamic MSF Swaps (Pushing max_ell > 1000 & >100 swaps!):
Directly tests whether real L1-IPM trajectories trigger the exponential cascade blowup
(1 + kappa)^k (Module 21 Thm 21.1) on:
1. 6-Regular phi-Expander (n=120, m=357),
2. 10x10 and 15x15 2D Grids (starting from Quadtree LSST)!
Compares:
- Pure Dynamic MSF Swaps (ZERO rebuilds), vs
- Periodic Multiscale Union-Tree Rebuild (every m/4 length-doubling events — amortized O(log n)!)
"""

import math
import random
import numpy as np
from verify_M1_0_random_walk_overlay import make_random_d_regular
from verify_stage2B_multiscale_dense_ipm import build_multiscale_union_tree
from verify_stage2B_full_dynamic_ipm_engine import build_quadtree_lsst_2d_grid, DynamicMSFSwapIPM


def run_deep_stress(name, n, edges, init_tree, steps=3500, rebuild_every_events=0):
    rng = random.Random(101 + n)
    m = len(edges)
    c_vec = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
    eng = DynamicMSFSwapIPM(n, edges, init_tree, c_vec, seed=101 + n)
    gap = 0.2 * float(np.sum(np.abs(c_vec))) + 1.0
    cost0 = float(eng.c @ eng.f)
    eng.g = eng._grad(eng.f, gap)
    eng._rebuild_tree_potentials()
    st0 = eng.measure_stretches()

    rebuilds = 0
    events_since_rebuild = 0
    max_avg_st = st0[0]

    for step in range(steps):
        best_e, best_rat, best_gC, best_lenC = -1, -1.0, 0.0, 1.0
        for i, (u, v) in enumerate(edges):
            if i in eng.tree_set:
                continue
            w = eng._lca(u, v)
            gC = eng.g[i] - eng.pi_T[v] + eng.pi_T[u]
            lenC = eng.ell[i] + eng.lam_T[u] + eng.lam_T[v] - 2.0 * eng.lam_T[w]
            rat = abs(gC) / max(lenC, 1e-12)
            if rat > best_rat:
                best_rat, best_e, best_gC, best_lenC = rat, i, gC, lenC

        u, v = edges[best_e]
        cyc = eng._path_edges(v, u)
        cyc[best_e] = cyc.get(best_e, 0.0) + 1.0

        direction = -1.0 if best_gC > 0 else 1.0
        # Aggressive interior step to push deep into saturation (ell > 1000)!
        scale = direction * (1.2 / max(best_lenC, 1e-12))
        for k, val in cyc.items():
            if abs(val) < 1e-12:
                continue
            si = scale * val
            if eng.f[k] + si >= 0.9999:
                scale *= 0.5 * (0.9999 - eng.f[k]) / abs(si)
            elif eng.f[k] + si <= 0.0001:
                scale *= 0.5 * (eng.f[k] - 0.0001) / abs(si)

        for k, val in cyc.items():
            if abs(val) < 1e-12:
                continue
            eng.f[k] += scale * val
            sp_k, sm_k = 1.0 - eng.f[k], eng.f[k]
            eng.ell[k] = sp_k ** (-1.0 - eng.alpha) + sm_k ** (-1.0 - eng.alpha)
            eng.g[k] = (20.0 * m / gap) * eng.c[k] + eng.alpha * (sp_k ** (-1.0 - eng.alpha) - sm_k ** (-1.0 - eng.alpha))
            if eng.ell[k] >= 2.0 * eng.ell_ref[k]:
                eng.length_events += 1
                events_since_rebuild += 1
                eng.ell_ref[k] = eng.ell[k]
                if k in eng.tree_set:
                    if eng._dynamic_msf_cut_replace(k):
                        eng._rebuild_tree_potentials()
            elif eng.ell[k] <= 0.5 * eng.ell_ref[k]:
                eng.length_events += 1
                events_since_rebuild += 1
                eng.ell_ref[k] = eng.ell[k]
                if k not in eng.tree_set:
                    if eng._dynamic_msf_insert_check(k):
                        eng._rebuild_tree_potentials()

        if rebuild_every_events > 0 and events_since_rebuild >= rebuild_every_events:
            new_tree, _, _ = build_multiscale_union_tree(n, edges, eng.ell, B=8.0)
            eng.tree_set = set(new_tree)
            eng.swap_cascade_depth = [0] * m
            events_since_rebuild = 0
            rebuilds += 1

        eng._rebuild_tree_potentials()
        if step % 200 == 199:
            max_avg_st = max(max_avg_st, eng.measure_stretches()[0])

    cost_end = float(eng.c @ eng.f)
    st_end = eng.measure_stretches()
    max_avg_st = max(max_avg_st, st_end[0])
    sat_cnt = int(np.sum(eng.ell > 100.0))
    tot_swaps = eng.swaps_up + eng.swaps_down
    print(
        f"  {name:28s} | sat(>100)={sat_cnt:3d}/{m}, max_ell={np.max(eng.ell):7.1f} | "
        f"drop={cost0-cost_end:6.2f} | ev={eng.length_events:4d}, swaps={tot_swaps:3d}, reb={rebuilds:2d}, casc={max(eng.swap_cascade_depth):2d} | "
        f"avg_st: {st0[0]:.2f}->{st_end[0]:.2f} (peak={max_avg_st:5.2f}, p95={st_end[1]:5.1f})"
    )


def main():
    print("=" * 105)
    print("BRUTAL DEEP-SATURATION DYNAMIC MSF STRESS TEST (max_ell > 1000, >200 length-doubling events!)")
    print("=" * 105)
    # 1. 6-Regular Expander n=120
    n = 120
    edges_exp = make_random_d_regular(n, 6, seed=101 + n)
    t_exp, _, _ = build_multiscale_union_tree(n, edges_exp, np.ones(len(edges_exp)), B=8.0)
    run_deep_stress("Expander n=120 (Pure MSF)", n, edges_exp, t_exp, steps=2500, rebuild_every_events=0)
    run_deep_stress("Expander n=120 (MSF+Reb m/4)", n, edges_exp, t_exp, steps=2500, rebuild_every_events=len(edges_exp)//4)

    # 2. 10x10 2D Grid
    n_g, edges_g, qt_g = build_quadtree_lsst_2d_grid(10)
    run_deep_stress("2D Grid 10x10 (Pure MSF)", n_g, edges_g, qt_g, steps=2500, rebuild_every_events=0)
    run_deep_stress("2D Grid 10x10 (MSF+Reb m/4)", n_g, edges_g, qt_g, steps=2500, rebuild_every_events=len(edges_g)//4)

    # 3. 15x15 2D Grid
    n_g2, edges_g2, qt_g2 = build_quadtree_lsst_2d_grid(15)
    run_deep_stress("2D Grid 15x15 (Pure MSF)", n_g2, edges_g2, qt_g2, steps=2500, rebuild_every_events=0)
    run_deep_stress("2D Grid 15x15 (MSF+Reb m/4)", n_g2, edges_g2, qt_g2, steps=2500, rebuild_every_events=len(edges_g2)//4)


if __name__ == "__main__":
    main()
