"""
Red-Team Degenerate s-t Max Flow Stress Test on 2D Grids (10x10, 15x15, 20x20):
Tests whether DEGENERATE s-t max flow (c_e = 0 on all grid edges, c_{(t,s)} = -1 on return arc!)
causes Pure Dynamic MSF Swaps (starting from Quadtree LSST) to suffer stretch cascade blowup!
"""

import math
import random
import numpy as np
from verify_stage2B_full_dynamic_ipm_engine import build_quadtree_lsst_2d_grid, DynamicMSFSwapIPM
from verify_stage2B_multiscale_dense_ipm import build_multiscale_union_tree


def run_degenerate_st_grid(k, steps=2000, rebuild_every_events=0):
    n, edges, qtree = build_quadtree_lsst_2d_grid(k)
    # Add return arc (t = n-1, s = 0) with cost -1, all grid edges cost 0!
    edges = edges + [(0, n - 1)]
    m = len(edges)
    c_vec = np.zeros(m)
    c_vec[-1] = -1.0  # maximize flow along return arc (0, n-1) <=> s-t max flow!

    eng = DynamicMSFSwapIPM(n, edges, qtree, c_vec, seed=777 + k)
    # Start feasible circulation f = 0.5 on ALL edges? Wait: f=0.5 isn't a circulation if degrees differ,
    # for s-t flow we only need B^T Delta = 0 on every step (any interior f in (0,1)^m is valid for min-cost circulation!).
    gap = 10.0
    cost0 = float(eng.c @ eng.f)
    eng.g = eng._grad(eng.f, gap)
    eng._rebuild_tree_potentials()
    st0 = eng.measure_stretches()
    max_avg_st = st0[0]
    rebuilds = 0
    ev_since = 0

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
        scale = direction * (1.2 / max(best_lenC, 1e-12))
        for j, val in cyc.items():
            if abs(val) < 1e-12:
                continue
            si = scale * val
            if eng.f[j] + si >= 0.9999:
                scale *= 0.5 * (0.9999 - eng.f[j]) / abs(si)
            elif eng.f[j] + si <= 0.0001:
                scale *= 0.5 * (eng.f[j] - 0.0001) / abs(si)

        for j, val in cyc.items():
            if abs(val) < 1e-12:
                continue
            eng.f[j] += scale * val
            sp_j, sm_j = 1.0 - eng.f[j], eng.f[j]
            eng.ell[j] = sp_j ** (-1.0 - eng.alpha) + sm_j ** (-1.0 - eng.alpha)
            eng.g[j] = (20.0 * m / gap) * eng.c[j] + eng.alpha * (sp_j ** (-1.0 - eng.alpha) - sm_j ** (-1.0 - eng.alpha))
            if eng.ell[j] >= 2.0 * eng.ell_ref[j]:
                eng.length_events += 1
                ev_since += 1
                eng.ell_ref[j] = eng.ell[j]
                if j in eng.tree_set:
                    if eng._dynamic_msf_cut_replace(j):
                        eng._rebuild_tree_potentials()
            elif eng.ell[j] <= 0.5 * eng.ell_ref[j]:
                eng.length_events += 1
                ev_since += 1
                eng.ell_ref[j] = eng.ell[j]
                if j not in eng.tree_set:
                    if eng._dynamic_msf_insert_check(j):
                        eng._rebuild_tree_potentials()

        if rebuild_every_events > 0 and ev_since >= rebuild_every_events:
            new_t, _, _ = build_multiscale_union_tree(n, edges, eng.ell, B=8.0)
            eng.tree_set = set(new_t)
            eng.swap_cascade_depth = [0] * m
            ev_since = 0
            rebuilds += 1

        eng._rebuild_tree_potentials()
        if step % 100 == 99:
            max_avg_st = max(max_avg_st, eng.measure_stretches()[0])

    st_end = eng.measure_stretches()
    max_avg_st = max(max_avg_st, st_end[0])
    tot_swaps = eng.swaps_up + eng.swaps_down
    print(
        f"  Degenerate s-t {k:2d}x{k:2d} ({'Pure MSF' if rebuild_every_events==0 else 'MSF+Reb '}) | "
        f"f[t->s]={eng.f[-1]:.4f}, max_ell={np.max(eng.ell):7.1f} | "
        f"ev={eng.length_events:3d}, swaps={tot_swaps:3d}, reb={rebuilds:2d}, casc={max(eng.swap_cascade_depth):2d} | "
        f"avg_st: {st0[0]:.2f}->{st_end[0]:.2f} (peak={max_avg_st:5.2f}, p95={st_end[1]:5.1f}, max={st_end[2]:6.1f})"
    )


def main():
    print("=" * 105)
    print("RED-TEAM DEGENERATE s-t MAX FLOW ON 2D GRIDS (Testing Pure Dynamic MSF Cascade!)")
    print("=" * 105)
    for k in [10, 15, 20]:
        run_degenerate_st_grid(k, steps=1200, rebuild_every_events=0)
        run_degenerate_st_grid(k, steps=1200, rebuild_every_events=max(20, k * k // 2))


if __name__ == "__main__":
    main()
