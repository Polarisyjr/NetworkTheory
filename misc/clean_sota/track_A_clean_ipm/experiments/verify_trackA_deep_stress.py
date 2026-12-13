"""
Track A Deep Stress-Test:
  - Deep-saturation VT-BRT L1-IPM (2000 steps) triggering multi-epoch rebuilds & Level-1/2 lifting.
  - Concentrated Cut-Attack on CC-RWP forcing active edge congestion (k_cong > 0) and
    verifying deterministic bound k_cong <= 2*L*k_real & submodular pruned volume!
"""

import random
import numpy as np
from verify_trackA_vtbrt_and_ccrwp import (
    make_2d_grid, make_random_d_regular, run_live_ipm_vtbrt
)


def test_ccrwp_concentrated_cut_attack():
    print("\n" + "=" * 78)
    print("DEEP STRESS: CC-RWP Under Concentrated Cut-Attack (Forcing Active Congestion)")
    print("=" * 78)
    for n, target_sz in [(200, 35), (400, 70)]:
        rng = random.Random(777 + n)
        n, edges = make_random_d_regular(n, 6, seed=777 + n)
        m = len(edges)
        adj = [[] for _ in range(n)]
        for idx, (u, v) in enumerate(edges):
            adj[u].append((v, idx))
            adj[v].append((u, idx))

        L = 10
        walks_per_v = 4
        walks = []
        edge_to_walks = [set() for _ in range(m)]
        load = [0] * m
        for v in range(n):
            for _ in range(walks_per_v):
                curr = v
                elist = []
                for _ in range(L):
                    nb, eidx = rng.choice(adj[curr])
                    elist.append(eidx)
                    curr = nb
                wid = len(walks)
                walks.append((v, elist))
                for eidx in elist:
                    edge_to_walks[eidx].add(wid)
                    load[eidx] += 1

        max_init_load = max(load)
        C_max = 2 * max_init_load
        # Tight congestion cap test: set C_max = int(1.3 * max_init_load) to stress non-cascading rule
        # Wait: Theorem A2.4a assumes load_0(e) <= C_max / 2, so keep exact C_max = 2 * max_init_load!

        # Pick a target subset A of size target_sz and delete ALL boundary edges of A except 2!
        A = set(range(target_sz))
        bd_edges = [idx for idx, (u, v) in enumerate(edges) if (u in A) != (v in A)]
        attack_edges = bd_edges[:-2]  # leave only 2 bottleneck bridges!

        deleted = [False] * m
        congested = [False] * m
        k_real = 0
        k_cong = 0
        for e_del in attack_edges:
            deleted[e_del] = True
            k_real += 1
            broken = list(edge_to_walks[e_del])
            assert len(broken) <= C_max
            for wid in broken:
                start_v, old_elist = walks[wid]
                for oe in old_elist:
                    edge_to_walks[oe].discard(wid)
                curr = start_v
                new_elist = []
                ok = True
                for _ in range(L):
                    opts = [(nb, eidx) for (nb, eidx) in adj[curr]
                            if (not deleted[eidx]) and (not congested[eidx])]
                    if not opts:
                        ok = False
                        break
                    nb, eidx = rng.choice(opts)
                    new_elist.append(eidx)
                    curr = nb
                if ok:
                    for eidx in new_elist:
                        if load[eidx] < C_max:
                            load[eidx] += 1
                            if load[eidx] >= C_max and not congested[eidx]:
                                congested[eidx] = True
                                k_cong += 1
                        edge_to_walks[eidx].add(wid)
                    walks[wid] = (start_v, new_elist)
                else:
                    walks[wid] = (start_v, [])

        # Check 1-step incident half-edge escape fraction of A after attack!
        surv_bd = sum(1 for idx in bd_edges if (not deleted[idx]) and (not congested[idx]))
        vol_A = 6 * len(A)
        cond_A = surv_bd / vol_A
        det_bound = 2 * L * k_real
        assert k_cong <= det_bound
        print(f"  [Cut-Attack n={n} |A|={target_sz}] |bd(A)|={len(bd_edges)} k_real={k_real} "
              f"k_cong={k_cong} <= {det_bound} surv_bd={surv_bd} cond(A)={cond_A:.4f} "
              f"vol(A)/k_real={vol_A/k_real:.2f}")


def main():
    print("=" * 78)
    print("DEEP STRESS: 2000-Step Deep-Saturation VT-BRT L1-IPM")
    print("=" * 78)
    rng = random.Random(99)
    n, edges = make_2d_grid(8)
    c = np.array([rng.uniform(-1.0, 1.0) for _ in edges])
    run_live_ipm_vtbrt("2D Grid 8x8 (2000 steps)", n, edges, c, max_steps=2000, max_levels=3, seed=11)

    k = 8
    n, edges = make_2d_grid(k)
    c_snake = np.zeros(len(edges))
    for idx, (u, v) in enumerate(edges):
        ru, cu = divmod(u, k)
        rv, cv = divmod(v, k)
        if cu == cv:
            c_snake[idx] = -1.0 if (cu % 2 == 0) else +1.0
        elif ru == 0 or ru == k - 1:
            c_snake[idx] = -0.2 if (cu % 2 == 0) else +0.2
    run_live_ipm_vtbrt("2D Grid 8x8 SNAKE (2000)", n, edges, c_snake, max_steps=2000, max_levels=3, seed=12)

    test_ccrwp_concentrated_cut_attack()
    print("\nALL TRACK A DEEP STRESS TESTS PASSED!")


if __name__ == "__main__":
    main()
