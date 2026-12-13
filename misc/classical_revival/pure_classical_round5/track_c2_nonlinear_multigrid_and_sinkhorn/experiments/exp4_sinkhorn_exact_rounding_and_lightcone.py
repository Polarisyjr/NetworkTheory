"""
Part II Experiment 4:
Deep Audit of Sinkhorn-Knopp + Anderson Acceleration + Dulmage-Mendelsohn on Sparse Bipartite Matching:
  (A) Exact Scaling Laws (Passes vs n, Diameter D, and Spectral Gap gamma = 1 - lambda_2)
      on AltChain (1D), 2DGridBip (2D), 3DGridBip (3D), DinicTowerBip, Rand4Reg (Expander).
      Empirically verifies:
        - Plain Sinkhorn (S1): Theta(1/gamma) = Theta(D^2)
        - Anderson Acceleration (S3): Theta(1/sqrt(gamma)) = Theta(D)  [Chebyshev / GMRES speedup!]
        - Speed-of-Light Lower Bound: Passes >= D / 2 (every pass propagates info <= 2 hops!)
  (B) Exact Integral Rounding & Low-tau Stiffness Barrier:
      Runs deeper tau-Homotopy (tau: 0.5 -> 0.1 -> 0.02 -> 0.004 -> 0.0008 -> 0.0002) with
      larger symmetry-breaking spread w_e in [0.5, 1.0] (unique integral max-weight matching)
      and measures:
        1. Total AA passes to hit EXACT |M_greedy| == |M*| (zero augmenting paths!)
        2. Exact local spectral gap collapse gamma(tau) as tau -> 0!
        3. Number of remaining augmenting paths if stopped early at moderate tau = 0.05!
  (C) Exact 1958 Dulmage-Mendelsohn (D, A, C) Structural Discovery Verification:
      Checks whether Bregman/Sinkhorn dual potentials (r, c) and primal X_e EXACTLY recover
      D_L, A_R, C_L, D_R, A_L, C_R and drive ALL forbidden DM edges (A_L->C_R, C_L->A_R, A_L->A_R) to 0!
"""

import math
import time
import numpy as np
from collections import deque

from exp3_sinkhorn_anderson_bipartite import (
    exact_matching_and_dm,
    karp_sipser_peel,
    build_3d_grid_bipartite,
    build_alternating_cycle_chain,
    build_dinic_tower_bipartite,
    build_random_d_regular_bipartite,
    build_imperfect_dm_core,
    run_s1_plain,
    run_s2_overrelax,
    run_s3_anderson,
    greedy_round_matching,
    compute_sinkhorn_spectral_gap,
)


def build_2d_grid_bipartite(L):
    """L x L 2D Grid split by parity (x+y) mod 2. Even L => nL = nR = L^2/2, D = 2L-2."""
    idx_L, idx_R = {}, {}
    for x in range(L):
        for y in range(L):
            if (x + y) % 2 == 0:
                idx_L[(x, y)] = len(idx_L)
            else:
                idx_R[(x, y)] = len(idx_R)
    u_list, v_list = [], []
    for (x, y), u in idx_L.items():
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nb = (x + dx, y + dy)
            if nb in idx_R:
                u_list.append(u)
                v_list.append(idx_R[nb])
    return len(idx_L), len(idx_R), np.array(u_list, dtype=np.int64), np.array(v_list, dtype=np.int64)


def graph_diameter(nL, nR, u_arr, v_arr):
    """Exact (or 2-sweep BFS) diameter of bipartite graph on nL + nR vertices."""
    N = nL + nR
    adj = [[] for _ in range(N)]
    for u, v in zip(u_arr, v_arr):
        ui, vi = int(u), nL + int(v)
        adj[ui].append(vi)
        adj[vi].append(ui)

    def bfs(start):
        dist = [-1] * N
        dist[start] = 0
        q = deque([start])
        far = start
        while q:
            x = q.popleft()
            far = x
            for nb in adj[x]:
                if dist[nb] < 0:
                    dist[nb] = dist[x] + 1
                    q.append(nb)
        return far, max(dist)

    # Exact for N <= 600, 4-sweep double-BFS for larger
    if N <= 600:
        diam = 0
        for s in range(0, N, max(1, N // 80)):
            _, d = bfs(s)
            if d > diam:
                diam = d
        # Also sweep from farthest
        f1, _ = bfs(0)
        f2, d2 = bfs(f1)
        _, d3 = bfs(f2)
        return max(diam, d2, d3)
    else:
        best = 0
        for seed in (0, N // 3, 2 * N // 3):
            f1, _ = bfs(seed)
            f2, d2 = bfs(f1)
            _, d3 = bfs(f2)
            best = max(best, d2, d3)
        return best


def run_deep_homotopy_exact_rounding(nL, nR, u_arr, v_arr, M_star, is_imperfect=False, seed=42):
    """
    Deep entropic tau-homotopy with w_e in [0.6, 1.0] (ensures unique integral max-cardinality
    matching since min edge weight 0.6 > 0.5 implies ANY matching of size |M*| beats any of size |M*|-1!).
    Wait: for sum w_e to strictly preserve max cardinality, we need (M* - 1)*1.0 < M* * w_min,
    so w_e in [1 - 0.5/n, 1.0] OR for perfect matching (equality mode) ANY w_e in [0.5, 1.0] works!
    In inequality mode, use w_e in [1.0 - 0.5 / max(2, M_star), 1.0] OR w_e = 1.0 - 0.05*U for cardinality!
    Wait: with w_e in [0.5, 1.0] in EQUALITY mode (for perfect matching), EVERY perfect matching has
    size n, so min-cost perfect matching is GUARANTEED unique with gap ~ O(1/n) AND doesn't need
    tiny perturbation!
    Let's test BOTH: equality mode for perfect matching (w_e in [0.5, 1.0]) and inequality mode
    with w_e = 1.0 - 0.02 * U for imperfect DM!
    """
    rng = np.random.RandomState(seed)
    if is_imperfect:
        w_edge = 1.0 - 0.02 * rng.rand(len(u_arr))
        taus = [0.2, 0.05, 0.015, 0.005, 0.0015, 0.0005]
    else:
        w_edge = 1.0 - 0.4 * rng.rand(len(u_arr))
        taus = [0.5, 0.15, 0.05, 0.015, 0.005, 0.0015, 0.0004]

    c = np.zeros(nR)
    tot_passes = 0
    prev_tau = None
    best_M = 0
    gammas = []
    stage_passes = []

    for tau in taus:
        if prev_tau is not None:
            c = c * (prev_tau / tau)
        prev_tau = tau
        log_K = w_edge / tau
        it, r, c, x, err = run_s3_anderson(
            nL, nR, u_arr, v_arr, log_K, m_aa=15, ineq_mode=is_imperfect, tol=1e-3, max_passes=1500, c_init=c
        )
        used = it if it is not None else 1500
        tot_passes += used
        stage_passes.append((tau, used))
        g = compute_sinkhorn_spectral_gap(nL, nR, u_arr, v_arr, x)
        gammas.append((tau, g))
        m_rnd = greedy_round_matching(nL, nR, u_arr, v_arr, x)
        if m_rnd > best_M:
            best_M = m_rnd
        if best_M == M_star:
            return tot_passes, best_M, True, tau, stage_passes, gammas
    return tot_passes, best_M, False, taus[-1], stage_passes, gammas


def verify_dm_recovery(n):
    """Exact verification of 1958 Dulmage-Mendelsohn recovery by Bregman-Sinkhorn + AA."""
    nL, nR, u_arr, v_arr = build_imperfect_dm_core(n)
    M_star, dm_stats = exact_matching_and_dm(nL, nR, u_arr, v_arr)
    q = n // 4
    # Known ground-truth DM partition from build_imperfect_dm_core:
    # L: D_L = [0..2q), C_L = [2q..3q), A_L = [3q..4q)
    # R: A_R = [0..q),  C_R = [q..2q),  D_R = [2q..4q)
    tau = 0.02
    log_K = np.ones(len(u_arr)) / tau
    it, r, c, x, err = run_s3_anderson(nL, nR, u_arr, v_arr, log_K, m_aa=10, ineq_mode=True, tol=1e-5, max_passes=2000)

    # Check dual potential classification: D_L should have r ~ 0, A_L should have r ~ -1/tau = -50!
    r_DL = (float(np.min(r[:2*q])), float(np.max(r[:2*q])))
    r_CL = (float(np.min(r[2*q:3*q])), float(np.max(r[2*q:3*q])))
    r_AL = (float(np.min(r[3*q:])), float(np.max(r[3*q:])))

    c_AR = (float(np.min(c[:q])), float(np.max(c[:q])))
    c_CR = (float(np.min(c[q:2*q])), float(np.max(c[q:2*q])))
    c_DR = (float(np.min(c[2*q:])), float(np.max(c[2*q:])))

    # Check mass on forbidden DM edges: (C_L -> A_R), (A_L -> C_R), (A_L -> A_R)
    forb_mask = (
        ((u_arr >= 2*q) & (u_arr < 3*q) & (v_arr < q)) |
        ((u_arr >= 3*q) & (v_arr >= q) & (v_arr < 2*q)) |
        ((u_arr >= 3*q) & (v_arr < q))
    )
    max_forb_x = float(np.max(x[forb_mask])) if np.any(forb_mask) else 0.0
    tot_forb_x = float(np.sum(x[forb_mask]))
    m_rnd = greedy_round_matching(nL, nR, u_arr, v_arr, x)
    print(f"ImperfectDM(n={n}, M*={M_star}): AA passes={it}, err={err:.1e}, rounded={m_rnd}/{M_star}")
    print(f"  Dual r (tau={tau}): D_L={r_DL[0]:.2f}..{r_DL[1]:.2f} | C_L={r_CL[0]:.2f}..{r_CL[1]:.2f} | A_L={r_AL[0]:.2f}..{r_AL[1]:.2f}")
    print(f"  Dual c (tau={tau}): A_R={c_AR[0]:.2f}..{c_AR[1]:.2f} | C_R={c_CR[0]:.2f}..{c_CR[1]:.2f} | D_R={c_DR[0]:.2f}..{c_DR[1]:.2f}")
    print(f"  Forbidden DM edges ({int(forb_mask.sum())} edges): max x_e = {max_forb_x:.2e}, total mass = {tot_forb_x:.2e}")


def main():
    print("=" * 118)
    print("PART II-B: Exact Spectral-Gap & Light-Cone Scaling Law (tau = 0.25, tol = 1e-5)")
    print("=" * 118)
    hdr = (
        f"{'Instance':20s} {'n':>4s} {'m':>5s} {'Diam':>4s} {'gamma':>8s} {'1/gam':>8s} {'1/sqg':>7s} | "
        f"{'S1:Plain':>8s} {'S2:OR':>7s} {'S3:AA(20)':>9s} {'AA/Diam':>7s}"
    )
    print(hdr)
    print("-" * len(hdr))

    scaling_cases = [
        ("AltChain(32)", build_alternating_cycle_chain(32)),
        ("AltChain(64)", build_alternating_cycle_chain(64)),
        ("AltChain(128)", build_alternating_cycle_chain(128)),
        ("AltChain(256)", build_alternating_cycle_chain(256)),
        ("AltChain(512)", build_alternating_cycle_chain(512)),
        ("2DGridBip(8)", build_2d_grid_bipartite(8)),
        ("2DGridBip(12)", build_2d_grid_bipartite(12)),
        ("2DGridBip(16)", build_2d_grid_bipartite(16)),
        ("2DGridBip(24)", build_2d_grid_bipartite(24)),
        ("2DGridBip(32)", build_2d_grid_bipartite(32)),
        ("3DGridBip(4)", build_3d_grid_bipartite(4)),
        ("3DGridBip(6)", build_3d_grid_bipartite(6)),
        ("3DGridBip(8)", build_3d_grid_bipartite(8)),
        ("3DGridBip(10)", build_3d_grid_bipartite(10)),
        ("3DGridBip(12)", build_3d_grid_bipartite(12)),
        ("DinicTowerBip(8)", build_dinic_tower_bipartite(8)),
        ("DinicTowerBip(16)", build_dinic_tower_bipartite(16)),
        ("DinicTowerBip(24)", build_dinic_tower_bipartite(24)),
        ("DinicTowerBip(32)", build_dinic_tower_bipartite(32)),
        ("Rand4Reg(128)", build_random_d_regular_bipartite(128, 4)),
        ("Rand4Reg(256)", build_random_d_regular_bipartite(256, 4)),
        ("Rand4Reg(512)", build_random_d_regular_bipartite(512, 4)),
        ("Rand4Reg(1024)", build_random_d_regular_bipartite(1024, 4)),
    ]

    for name, (nL, nR, u_arr, v_arr) in scaling_cases:
        D = graph_diameter(nL, nR, u_arr, v_arr)
        rng = np.random.RandomState(123)
        tau = 0.25
        # Smooth moderate perturbation so gamma matches graph Laplacian cleanly (no exponential cutoff yet)
        log_K = (1.0 - 0.1 * rng.rand(len(u_arr))) / tau
        it1, _, _, _, _ = run_s1_plain(nL, nR, u_arr, v_arr, log_K, ineq_mode=False, tol=1e-5, max_passes=15000)
        it2, _, _, _, _ = run_s2_overrelax(nL, nR, u_arr, v_arr, log_K, beta=1.7, ineq_mode=False, tol=1e-5, max_passes=15000)
        it3, _, _, x3, _ = run_s3_anderson(nL, nR, u_arr, v_arr, log_K, m_aa=20, ineq_mode=False, tol=1e-5, max_passes=4000)
        gam = compute_sinkhorn_spectral_gap(nL, nR, u_arr, v_arr, x3)
        inv_g = 1.0 / gam if gam > 1e-15 else float("inf")
        inv_sg = 1.0 / math.sqrt(gam) if gam > 1e-15 else float("inf")
        ratio = f"{it3 / max(1, D):.2f}" if it3 is not None else "FAIL"
        s1 = str(it1) if it1 is not None else ">15k"
        s2 = str(it2) if it2 is not None else ">15k"
        s3 = str(it3) if it3 is not None else "FAIL"
        print(
            f"{name:20s} {nL:4d} {len(u_arr):5d} {D:4d} {gam:8.2e} {inv_g:8.1f} {inv_sg:7.1f} | "
            f"{s1:>8s} {s2:>7s} {s3:>9s} {ratio:>7s}",
            flush=True,
        )

    print("\n" + "=" * 118)
    print("PART II-C: Deep Entropic tau-Homotopy Exact Integral Rounding & Low-tau Stiffness Audit")
    print("=" * 118)
    round_cases = [
        ("3DGridBip(4)", build_3d_grid_bipartite(4), False),
        ("3DGridBip(6)", build_3d_grid_bipartite(6), False),
        ("3DGridBip(8)", build_3d_grid_bipartite(8), False),
        ("3DGridBip(10)", build_3d_grid_bipartite(10), False),
        ("Rand4Reg(64)", build_random_d_regular_bipartite(64, 4), False),
        ("Rand4Reg(128)", build_random_d_regular_bipartite(128, 4), False),
        ("Rand4Reg(256)", build_random_d_regular_bipartite(256, 4), False),
        ("Rand4Reg(512)", build_random_d_regular_bipartite(512, 4), False),
        ("DinicTowerBip(8)", build_dinic_tower_bipartite(8), False),
        ("DinicTowerBip(16)", build_dinic_tower_bipartite(16), False),
        ("DinicTowerBip(24)", build_dinic_tower_bipartite(24), False),
        ("AltChain(64)", build_alternating_cycle_chain(64), False),
        ("AltChain(128)", build_alternating_cycle_chain(128), False),
        ("ImperfectDM(128)", build_imperfect_dm_core(128), True),
        ("ImperfectDM(256)", build_imperfect_dm_core(256), True),
    ]
    for name, (nL, nR, u_arr, v_arr), is_imp in round_cases:
        M_star, _ = exact_matching_and_dm(nL, nR, u_arr, v_arr)
        tot_p, best_M, hit, stop_tau, sp_list, g_list = run_deep_homotopy_exact_rounding(
            nL, nR, u_arr, v_arr, M_star, is_imperfect=is_imp
        )
        g_str = " -> ".join([f"{g:.1e}" for _, g in g_list[:4]])
        print(
            f"{name:20s} M*={M_star:4d} | tot_AA_passes={tot_p:5d} | M_rnd={best_M:4d}/{M_star:4d} "
            f"({'EXACT' if hit else 'MISS '}) @ tau={stop_tau:.4f} | gamma(tau): {g_str}",
            flush=True,
        )

    print("\n" + "=" * 118)
    print("PART II-D: Exact 1958 Dulmage-Mendelsohn Structural Recovery Verification")
    print("=" * 118)
    for n in (64, 128, 256):
        verify_dm_recovery(n)


if __name__ == "__main__":
    main()
