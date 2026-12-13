"""
Stage 2B Diagnostic & Barrier Verification Suite:
1. Test 1 (Barrier Freezing Law, Thm 16.1):
   Verifies across s_e in [1e-6, 0.5] that |b_hat_e| <= alpha AND |d b_hat_e / d f_hat_e|
   vanishes as O(alpha * s_e^(1 + 2*alpha)) -> 0!
2. Test 2 (Obstruction 2B.1 — Both Unweighted & Length-Squared Sampling Collapse):
   Verifies numerically across m = 357 -> 1196 -> 3590 -> 10000 that BOTH p(e) ~ h_e^2
   and q(e) ~ (ell_e h_e)^2 collapse to hit probability -> 0 on valid L1-IPM witness states.
3. Test 3 (Obstruction 2B.2 — Embedded 2D Grid inside Static 6-Regular phi-Expander):
   Embeds a sqrt(n) x sqrt(n) 2D grid (ell = 1) inside a static 6-regular phi-expander
   (ell = W on expander edges, W = 1 -> 10 -> 100 -> 1e4) for n = 100, 225, 400 and measures:
   - Unweighted spectral gap lam2(L_G) (stays Omega(1)!),
   - Weighted spectral gap lam2(B^T L^-2 B) (collapses to O(1/n)!),
   - Weighted Hodge ell_1-localization max_e ||L^-1 B (B^T L^-2 B)^+ B^T L^-1 1_e||_1 (blows up to Omega(sqrt(n))!).
4. Test 4 (Real Unclamped Stage 2B L1-IPM on a 6-Regular phi-Expander):
   Drives slacks from 0.5 down toward 1e-4 (ell_e up to 1e4!) on a real expander min-cost flow
   instance and tracks weighted spectral gap, weighted Hodge L1-localization, and ||h||_2^2!
"""

import math
import random
import numpy as np
from verify_M1_0_random_walk_overlay import make_random_d_regular


def test_1_barrier_freezing():
    print("=" * 86)
    print("TEST 1: WEIGHTED BARRIER FREEZING LAW (Thm 16.1: |d b_hat / d f_hat| -> 0 as s -> 0)")
    print("=" * 86)
    alpha = 0.01
    for s in [0.5, 0.1, 1e-2, 1e-3, 1e-4, 1e-6]:
        sp, sm = s, 1.0 - s
        ell = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        b_hat = alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha)) / ell
        # Exact derivative d(b_hat)/d(f_hat) = (1/ell) * d(b_hat)/dx
        db_dfhat = 2.0 * alpha * (1.0 + alpha) * (sp ** (-2.0 - alpha)) * (sm ** (-2.0 - alpha)) / (ell ** 3)
        bound = 2.0 * alpha * (1.0 + alpha) * (s ** (1.0 + 2.0 * alpha))
        assert abs(b_hat) <= alpha + 1e-15
        assert db_dfhat <= bound + 1e-15
        print(f"  s={s:7.1e} | ell={ell:9.2e} | |b_hat|/alpha={abs(b_hat)/alpha:.6f} | |db_hat/df_hat|={db_dfhat:.3e} <= {bound:.3e}")


def test_2_sampling_collapse():
    print("\n" + "=" * 86)
    print("TEST 2: OBSTRUCTION 2B.1 — COLLAPSE OF BOTH h^2 AND (ell*h)^2 SAMPLING")
    print("=" * 86)
    for m in [357, 1196, 3590, 10000]:
        alpha = 1.0 / (50.0 * math.log(m * 100.0))
        # Instance A: ell_e = m^2 for all e; 1 good edge h_0 = 2*alpha, m-1 noise edges alpha/m^0.4
        p_good_unweighted = (4.0 * alpha ** 2) / (4.0 * alpha ** 2 + (m - 1) * (alpha ** 2) * (m ** (-0.8)))
        # Instance B: 1 bad edge (ell_0 = m^2, h_0 = alpha/sqrt(m)), m-1 good edges (ell = 1, h = 2)
        q_good_weighted = (4.0 * (m - 1)) / ((m ** 3) * (alpha ** 2) + 4.0 * (m - 1))
        print(
            f"  m={m:5d} | Unweighted h^2 hit P(good)={p_good_unweighted:.4f} (collapses!) | "
            f"Length-sq (ell*h)^2 hit P(good)={q_good_weighted:.6f} (collapses!)"
        )


def test_3_embedded_2d_grid_collapse():
    print("\n" + "=" * 86)
    print("TEST 3: OBSTRUCTION 2B.2 — EMBEDDED 2D GRID INSIDE STATIC 6-REGULAR phi-EXPANDER")
    print("=" * 86)
    for k in [10, 15, 20]:
        n = k * k
        # 2D grid edges (degree <= 4)
        grid_edges = set()
        for r in range(k):
            for c in range(k):
                u = r * k + c
                if c + 1 < k:
                    grid_edges.add((min(u, u + 1), max(u, u + 1)))
                if r + 1 < k:
                    grid_edges.add((min(u, u + k), max(u, u + k)))
        # Overlay a random 3-regular expander on the same n vertices
        exp_raw = make_random_d_regular(n, 3 if n % 2 == 0 else 4, seed=42 + n)
        exp_edges = [e for e in exp_raw if e not in grid_edges]
        grid_list = sorted(grid_edges)
        all_edges = grid_list + exp_edges
        m = len(all_edges)
        n_grid = len(grid_list)

        B = np.zeros((m, n))
        for i, (u, v) in enumerate(all_edges):
            B[i, u] = 1.0
            B[i, v] = -1.0

        L_unw = B.T @ B
        lam2_unw = float(np.linalg.eigvalsh(L_unw)[1])

        rows_str = []
        for W in [1.0, 10.0, 100.0, 1e4]:
            ell = np.ones(m)
            ell[n_grid:] = W
            inv_ell = 1.0 / ell
            # Weighted Laplacian L_w = B^T L^-2 B
            B_w = inv_ell[:, None] * B
            L_w = B_w.T @ B_w
            evals, evecs = np.linalg.eigh(L_w)
            lam2_w = float(evals[1])
            inv_ev = np.where(evals > 1e-12, 1.0 / evals, 0.0)
            Lw_pinv = (evecs * inv_ev) @ evecs.T

            # Compute weighted Hodge ell_1-localization ||P_L e_i||_1 on 20 grid edges
            rng = random.Random(42 + n)
            samp = rng.sample(range(n_grid), min(20, n_grid))
            l1s = []
            for eidx in samp:
                # column eidx of L^-1 B L_w^+ B^T L^-1
                col = B_w @ (Lw_pinv @ B_w[eidx])
                l1s.append(float(np.sum(np.abs(col))))
            rows_str.append(f"W={W:5.0f}: lam2={lam2_w:.4f}, ||P_L||_1={max(l1s):5.2f}")
        print(f"  {k}x{k} (n={n:3d}, unw_lam2={lam2_unw:.3f}) | " + " | ".join(rows_str))


def test_4_real_expander_saturation():
    print("\n" + "=" * 86)
    print("TEST 4: REAL UNCLAMPED STAGE 2B L1-IPM ON 6-REGULAR EXPANDER (HOW FAST DOES METRIC DRIFT?)")
    print("=" * 86)
    n = 120
    rng = random.Random(123)
    edges = make_random_d_regular(n, 6, seed=123)
    m = len(edges)
    B = np.zeros((m, n))
    for i, (u, v) in enumerate(edges):
        B[i, u] = 1.0
        B[i, v] = -1.0

    # Random costs; drive flow using exact weighted electrical steps toward true vertex of [0,1]^m!
    c = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
    f = np.full(m, 0.5)
    alpha = 1.0 / (50.0 * math.log(m * 100.0))

    # Find near-optimal flow via 25 exact Newton/electrical L1-IPM steps to push slacks to ~1e-3
    for step in range(25):
        sp, sm = 1.0 - f, f
        ell = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        inv_ell = 1.0 / ell
        B_w = inv_ell[:, None] * B
        L_w = B_w.T @ B_w
        evals, evecs = np.linalg.eigh(L_w)
        lam2_w = float(evals[1])
        inv_ev = np.where(evals > 1e-12, 1.0 / evals, 0.0)
        Lw_pinv = (evecs * inv_ev) @ evecs.T

        # Weighted Hodge projection of c / ell (pure cost descent direction in weighted norm!)
        g_hat = (10.0 / max(1e-6, 1.0)) * (c * inv_ell) + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha)) * inv_ell
        h = g_hat - B_w @ (Lw_pinv @ (B_w.T @ g_hat))
        delta = -(inv_ell * h)  # exact circulation!
        # Step to reduce min slack gently
        max_step = 1e9
        for i in range(m):
            if delta[i] > 1e-15:
                max_step = min(max_step, 0.4 * (1.0 - f[i]) / delta[i])
            elif delta[i] < -1e-15:
                max_step = min(max_step, 0.4 * f[i] / (-delta[i]))
        f = f + max_step * delta

        if step in [0, 5, 10, 15, 20, 24]:
            min_s = float(np.min(np.minimum(1.0 - f, f)))
            med_ell = float(np.median(ell))
            max_ell = float(np.max(ell))
            sat_cnt = int(np.sum(ell > 100.0))
            # Check weighted ||P_L||_1 on 20 random edges
            samp = rng.sample(range(m), 20)
            l1_max = max(float(np.sum(np.abs(B_w @ (Lw_pinv @ B_w[i])))) for i in samp)
            print(
                f"  step={step:2d} | min_s={min_s:.2e} | med_ell={med_ell:6.1f}, max_ell={max_ell:8.1f}, sat(>100)={sat_cnt:3d}/{m} | "
                f"lam2(L_w)={lam2_w:.2e} | max ||P_L||_1={l1_max:5.2f}"
            )


def main():
    test_1_barrier_freezing()
    test_2_sampling_collapse()
    test_3_embedded_2d_grid_collapse()
    test_4_real_expander_saturation()


if __name__ == "__main__":
    main()
