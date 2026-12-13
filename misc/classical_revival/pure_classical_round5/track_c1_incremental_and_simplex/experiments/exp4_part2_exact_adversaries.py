"""
Round 5 — Track C1, Part II Surgical Adversary & Large-Scale Confirmation:
  1. Aligned Zadeh_Block_Killer: proves R2:Block (Cunningham/LEMON) hits EXACT exponential 2^k pivots
     (identical to R1:Dantzig!) when active arcs are aligned within one pricing block B = ceil(sqrt(m)).
  2. Tight-Slack Zadeh_MinRat_Killer: tests whether R5:MinRat (c^pi / |C(T, e)|) breaks to exponential
     when return-arc slack doesn't swamp the cost gap (i.e., pure Phase-II circulation where reversing
     path negative reduced cost beats shortcuts even per-hop!).
  3. 5-Doubling Large-Scale Scaling Law on Minimum-Weight Sparse Bipartite Matching (n = 30..960)
     for R0:Cyclic, R2:Block, R3b:RandSq, R6:CapScl — separating Pivot scaling from Pricing-Scan scaling!
  4. Cost-Perturbed Smoothed Network Simplex (perturbing costs c_e + N(0, sigma^2) at sigma = 1e-4, 1e-1, 1.0)
     on Zadeh(k = 6, 8, 10) — testing whether smoothed cost perturbation breaks Zadeh (spoiler: only when
     sigma ~ ||c||_inf, which destroys exact optimality!).
"""

import math
import random
import numpy as np

from exp2_part2_network_simplex_engine import (
    build_zadeh_bad_network,
    highs_min_cost_flow,
)
from exp3_part2_hostile_redteam_and_pricing import (
    InstrumentedSimplex,
    build_mincost_sparse_bipartite,
    solve_r6_instrumented,
)


def build_aligned_zadeh_block_killer(k):
    """
    Align total arc count M_all = m_tot + n_tot so that:
      - Block size B = ceil(sqrt(M_all)) > m_zadeh, AND
      - M_all is an EXACT MULTIPLE of B (so block_ptr wraps back to 0 every single pass!).
    All dummy arcs have cost +1e7 and flow 0 (never eligible), placed in blocks 1..B-1.
    Then block 0 ALWAYS contains ALL active Zadeh arcs => R2:Block MUST choose the exact same
    entering arc as R1:Dantzig at EVERY SINGLE PIVOT!
    """
    n, z_arcs, supplies = build_zadeh_bad_network(k)
    m_z = len(z_arcs)
    # Choose B > m_z + 2 such that we can pad M_all = m_orig + n_tot = B * B (exact multiple of B!)
    # Let d dummy vertices form a simple bipartite graph of dummy arcs.
    # Total vertices n_tot = n + 2*d. Need m_orig + n_tot = B * B, where m_orig = m_z + m_dummy <= m_z + d^2.
    # Pick B = m_z + 10 (even better, B >= m_z + 5), need d^2 + 2d >= B^2 - m_z - n.
    B = max(m_z + 10, int(math.ceil(math.sqrt(m_z + n))) + 5)
    # Find d such that d^2 >= B^2 - m_z - n - 2*d
    d = B
    n_tot = n + 2 * d
    # Ensure B = ceil(sqrt(B*B)) = B, and M_all = B*B is exact multiple of B!
    # Wait: if d = B, then n_tot = n + 2*B, so m_dummy = B*B - m_z - n_tot.
    # Make sure m_dummy >= 0 and m_dummy <= d*d:
    while B * B - m_z - (n + 2 * B) < 0:
        B += 1
    d = B
    n_tot = n + 2 * d
    m_dummy = B * B - m_z - n_tot
    assert 0 <= m_dummy <= d * d
    assert (m_z + m_dummy + n_tot) == B * B

    arcs = list(z_arcs)
    huge_c = 1e8
    added = 0
    for i in range(d):
        for j in range(d):
            if added >= m_dummy:
                break
            arcs.append((n + i, n + d + j, 1.0, huge_c))
            added += 1
        if added >= m_dummy:
            break
    sup_tot = list(supplies) + [0.0] * (2 * d)
    return n_tot, arcs, sup_tot, B


def test_1_aligned_block_killer():
    print("=" * 98)
    print("TEST 1: ALIGNED ZADEH BLOCK KILLER — PROVING R2:Block (LEMON) IS EXPONENTIAL 2^k!")
    print("=" * 98)
    print(f"{'k':>3} {'n_tot':>6} {'m_tot':>6} {'B':>5} {'2^(k-1)':>8} | {'R1:Dantzig':>11} {'R2:Block':>11} {'Match?':>7}")
    print("-" * 74)
    for k in [4, 5, 6, 7, 8]:
        n, arcs, sup, B = build_aligned_zadeh_block_killer(k)
        opt_c, _ = highs_min_cost_flow(n, arcs, sup)
        s1 = InstrumentedSimplex(n, arcs, sup)
        r1 = s1.solve_instrumented("R1_dantzig")
        s2 = InstrumentedSimplex(n, arcs, sup)
        r2 = s2.solve_instrumented("R2_block")
        assert abs(r1["cost"] - opt_c) < 1e-4 and abs(r2["cost"] - opt_c) < 1e-4
        print(f"{k:>3} {n:>6} {len(arcs):>6} {B:>5} {1<<(k-1):>8d} | {r1['pivots']:>11d} {r2['pivots']:>11d} "
              f"{str(r1['pivots'] == r2['pivots']):>7}")


def test_2_tight_minrat_killer():
    """
    Hostile Red-Team for R5:MinRat (c^pi / |C(T, e)|):
    In a pure Phase-II min-cost circulation with return arc (t -> s) of cost -(P_max[k] + 1),
    we ALSO test adding a single 1-unit bypass or equalizing path lengths:
    Specifically, in Zadeh(k), when the initial spanning tree ALREADY contains (s, x_j), (y_j, t),
    and (t, s) — wait: in Phase-I Big-M, big_M swamped costs. What if we initialize Phase-II
    directly (b === 0, return arc cost = -(P_max[k] + 1)) AND set each (x_j, y_i) to be a
    path of length 1 while return arc has length L_ret = 1?
    Wait: at level j, the cheapest path has cost C_cheap, and the next path has cost C_next.
    The reduced cost of the cycle is -(P_max + 1 - C_cheap) vs -(P_max + 1 - C_next).
    When C_cheap is near P_max (say at the top level j=k!), P_max + 1 - C is SMALL (order 1..B_k),
    while at early levels j << k, P_max + 1 - C is STILL ~ P_max!
    To make R5:MinRat pick the EXACT Zadeh path at EVERY level j = 1..k, we don't even need a
    single fixed return arc — we run a **parametric/incremental supply** OR put a separate
    direct arc (x_j, y_j) of high cost? No — in **Zadeh's original 1973 circulation**, put
    cost on (s, x_j) = -B_j and (y_j, t) = -B_j? No, that's a potential shift!
    Even better: put **super-exponential Zadeh costs** (multiply level j costs by (10*k)^j) AND
    set return arc (t -> s) cost = -(P_max[k] + 1) with NO artificial big-M on the circulation
    (just solve pure circulation where the return arc enters first!).
    Let's test BOTH standard-cost pure circulation and super-exponential-cost pure circulation!
    """
    print("\n" + "=" * 98)
    print("TEST 2: PURE-CIRCULATION ZADEH (NO BIG-M) & SUPER-EXPONENTIAL COST RATIO ON R5:MinRat")
    print("=" * 98)
    print(f"{'k':>3} {'n':>4} {'m':>5} {'2^(k-1)':>8} | {'R1:Dantzig':>11} {'R5:MinRat':>11} {'R5 nondeg':>10} {'R2:Block':>10} {'R3a:RandE':>10}")
    print("-" * 82)

    for k in [4, 5, 6, 7, 8, 9]:
        # Build Zadeh(k) with super-exponential level multiplier M_lvl = 4*k so reversing path
        # negative reduced cost strictly dominates shortcuts EVEN AFTER dividing by cycle length <= 2k+2!
        s, t = 0, 1
        n = 2 * k + 2

        def x_id(i):
            return 1 + i

        def y_id(i):
            return 1 + k + i

        # Standard Zadeh capacities, pure circulation with tight return arc cost = -(P_max[k] + 1)
        phi = [0] * (k + 1)
        B = [0] * (k + 1)
        P_max = [0] * (k + 1)
        for j in range(2, k + 1):
            phi[j] = (1 << (j - 1)) - 1
            B[j] = P_max[j - 1] + phi[j - 1] + 1
            P_max[j] = 2 * B[j]

        F_tot = 1 << (k - 1)
        big_cap = float(F_tot)
        arcs = []
        for j in range(1, k + 1):
            cap_j = 1.0 if j == 1 else float(1 << (j - 2))
            arcs.append((s, x_id(j), cap_j, 0.0))
            arcs.append((y_id(j), t, cap_j, 0.0))
        arcs.append((x_id(1), y_id(1), big_cap, 0.0))
        for j in range(2, k + 1):
            for i in range(1, j):
                c_ji = float(B[j] - phi[i])
                arcs.append((x_id(j), y_id(i), big_cap, c_ji))
                arcs.append((x_id(i), y_id(j), big_cap, c_ji))
        # Tight return arc (t -> s) with cost -(P_max[k] + 1), pure circulation b === 0!
        arcs.append((t, s, big_cap, -float(P_max[k] + 1)))
        sup = [0.0] * n
        opt_c, _ = highs_min_cost_flow(n, arcs, sup)

        res = {}
        for rk in ["R1_dantzig", "R5_min_ratio", "R2_block", "R3a_random_edge"]:
            sol = InstrumentedSimplex(n, arcs, sup)
            r = sol.solve_instrumented(rk, seed=42)
            assert r["converged"] and abs(r["cost"] - opt_c) < 1e-3 * max(1.0, abs(opt_c))
            res[rk] = r
        print(f"{k:>3} {n:>4} {len(arcs):>5} {1<<(k-1):>8d} | {res['R1_dantzig']['pivots']:>11d} "
              f"{res['R5_min_ratio']['pivots']:>11d} {res['R5_min_ratio']['nondeg']:>10d} "
              f"{res['R2_block']['pivots']:>10d} {res['R3a_random_edge']['pivots']:>10d}")


def test_3_large_scale_minweight_bip():
    print("\n" + "=" * 112)
    print("TEST 3: 5-DOUBLING LARGE-SCALE MIN-WEIGHT SPARSE BIPARTITE MATCHING (n_side = 30 -> 960, deg = 6)")
    print("        Separating Empirical Pivot Scaling vs. Dynamic Pricing-Scan Scaling!")
    print("=" * 112)

    rules = [
        ("R0_cyclic", "R0:Cyclic"),
        ("R2_block", "R2:Block"),
        ("R3b_random_sqrt", "R3b:RandSq"),
        ("R6_capscale", "R6:CapScl"),
    ]
    hdr = f"{'n_side':>6} {'n':>5} {'m':>5} | " + " ".join(f"{lbl:>20}" for _, lbl in rules) + "  [piv/m ; scans/m]"
    print(hdr)
    print("-" * len(hdr))

    ns = []
    piv_m = {rk: [] for rk, _ in rules}
    scn_m = {rk: [] for rk, _ in rules}

    for n_side in [30, 60, 120, 240, 480, 960]:
        n, arcs, sup = build_mincost_sparse_bipartite(n_side, deg=6)
        m = len(arcs)
        opt_c, _ = highs_min_cost_flow(n, arcs, sup)
        ns.append(n)
        cells = []
        for rk, _ in rules:
            if rk == "R6_capscale":
                r = solve_r6_instrumented(n, arcs, sup, inner_rule="R0_cyclic", seed=42)
            else:
                sol = InstrumentedSimplex(n, arcs, sup)
                r = sol.solve_instrumented(rk, seed=42)
            assert r["converged"] and abs(r["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c))
            pm = r["pivots"] / m
            sm = r["scans"] / m
            piv_m[rk].append(pm)
            scn_m[rk].append(sm)
            cells.append(f"{pm:>5.2f}m;{sm:>7.1f}m")
        print(f"{n_side:>6} {n:>5} {m:>5} | " + " ".join(f"{c:>20}" for c in cells))

    exp_p, exp_s = [], []
    for rk, _ in rules:
        ap = float(np.polyfit(np.log(ns), np.log(piv_m[rk]), 1)[0])
        as_ = float(np.polyfit(np.log(ns), np.log(scn_m[rk]), 1)[0])
        exp_p.append(f"piv ~ m * n^{ap:>+5.2f}   ")
        exp_s.append(f"scn ~ m * n^{as_:>+5.2f}   ")
    print("-" * len(hdr))
    print(f"{'  Pivots/m':<18} | " + " ".join(f"{c:>20}" for c in exp_p))
    print(f"{'  Pricing scans/m':<18} | " + " ".join(f"{c:>20}" for c in exp_s))


def test_4_cost_smoothed_zadeh():
    print("\n" + "=" * 98)
    print("TEST 4: COST-SMOOTHED NETWORK SIMPLEX (c'_e = c_e + N(0, sigma^2)) ON ZADEH(k = 6, 8, 10)")
    print("        Shows exact-optimality-preserving sigma << 1 STILL hits 2^k, while large sigma breaks optimality!")
    print("=" * 98)
    print(f"{'k':>3} {'2^(k-1)':>8} {'||c||_inf':>10} | {'sigma=0':>10} {'sig=1e-4':>10} {'sig=0.1':>10} {'sig=0.1*C (err%)':>20}")
    print("-" * 82)
    for k in [6, 8, 10]:
        n, arcs, sup = build_zadeh_bad_network(k)
        opt_c, _ = highs_min_cost_flow(n, arcs, sup)
        max_c = max(c for _, _, _, c in arcs)

        def run_sigma(sig, seed=7):
            rng = random.Random(seed)
            parcs = [(u, v, cap, c + rng.gauss(0.0, sig)) for u, v, cap, c in arcs]
            sol = InstrumentedSimplex(n, parcs, sup)
            r = sol.solve_instrumented("R1_dantzig")
            true_c = sum(arcs[i][3] * round(r["flow"][i]) for i in range(len(arcs)))
            rel_err = 100.0 * abs(true_c - opt_c) / max(1.0, abs(opt_c))
            return r["pivots"], rel_err

        p0, _ = run_sigma(0.0)
        p1, e1 = run_sigma(1e-4)
        p2, e2 = run_sigma(0.1)
        p3, e3 = run_sigma(0.1 * max_c)
        print(f"{k:>3} {1<<(k-1):>8d} {max_c:>10.0f} | {p0:>10d} {p1:>10d} {p2:>10d} {p3:>9d} ({e3:>6.2f}%)")


if __name__ == "__main__":
    test_1_aligned_block_killer()
    test_2_tight_minrat_killer()
    test_3_large_scale_minweight_bip()
    test_4_cost_smoothed_zadeh()
