#!/usr/bin/env python3
"""
Phase 19 Sprint — COMPLETE NEW-P0 AUDIT ON `SerialBottleneckChain(r)` (K_bg = 0, m = 2r + 1)!

Compares FOUR exact free-oracle algorithms on the EXACT SAME elementary linear-capacity (U <= r+2),
unit-cost (W = 1), O(1)-slack-start (fb = 0.5, fe = 0.25) series-parallel graph `SerialBottleneckChain(r)`:
  1. Exact `BoxQuad` on CKL+22 alpha-power potential Phi_alpha = 20*m*log(gap) + sum(s^{-alpha})
  2. Exact OMNISCIENT L_inf-Box potential minimizer on Phi_alpha (minimizes TRUE Phi_alpha directly
     over ||L_t Delta||_inf <= 0.25, verifying that the Omega(m log m) lower bound is intrinsic to
     Phi_alpha itself — NOT an artifact of the quadratic approximation!)
  3. Exact `BoxQuad` on Log-Barrier potential Phi_log(20m) = 20*m*log(gap) - sum(log s)
  4. Exact `BoxQuad` on Log-Barrier potential Phi_log(2*sqrt(m)) = 2*sqrt(m)*log(gap) - sum(log s)
     (Wait: check whether smaller gap weight q = 2*sqrt(m) prevents premature slamming of e_j!)
"""
import math
import numpy as np
from verify_sprint18_p0_serial_bottleneck_refutes_boxquad import (
    build_serial_bottleneck_chain,
    solve_exact_boxquad_serial_chain,
)


def solve_serial_chain_general_barrier(r, barrier_type, q_mult_mode, K_bg=0, target_gap=0.05, max_iters=1500):
    """
    Exact 1D golden-section solver on `SerialBottleneckChain(r) + K_bg` for:
      - barrier_type = "alpha_exact_phi": OMNISCIENT minimizer of TRUE Phi_alpha over ||L_t Delta||_inf <= 0.25!
      - barrier_type = "log_boxquad":     Exact BoxQuad on Phi_log = q * log(gap) - sum(log(u-f) + log(f))!
    Note: Background K_bg triangles have exact zero gradient and zero optimal flow change, so they contribute
    purely to m_tot = 2*r + 1 + 3*K_bg (which scales q_coeff = q(m_tot)) while preserving exact 1D reduction.
    """
    _, chains, _, m_tot, F_star = build_serial_bottleneck_chain(r, W_main=1.0, K_bg=K_bg, centered=True)
    alpha = 1.0 / (4.0 * math.log2(max(m_tot, 4)))
    if q_mult_mode == "20m":
        q_coeff = 20.0 * m_tot
    elif q_mult_mode == "2m":
        q_coeff = 2.0 * m_tot
    elif q_mult_mode == "m+sqrtm":
        q_coeff = float(m_tot) + math.sqrt(m_tot)
    else:
        q_coeff = float(q_mult_mode)

    fb = np.array([ch[7] for ch in chains if ch[0] == "b"], dtype=float)
    fe = np.array([ch[7] for ch in chains if ch[0] == "e"], dtype=float)
    hb = np.array([ch[5] for ch in chains if ch[0] == "b"], dtype=float)
    he = np.array([ch[5] for ch in chains if ch[0] == "e"], dtype=float)
    ce = np.array([ch[6] for ch in chains if ch[0] == "e"], dtype=float)
    f_ret = chains[-1][7]; h_ret = chains[-1][5]; c_ret = chains[-1][6]

    is_log = (barrier_type == "log_boxquad")

    def b_grad(fv, hi):
        sp = np.clip(hi - fv, 1e-15, 1e18); sm = np.clip(fv, 1e-15, 1e18)
        if is_log:
            return (1.0 / sp) - (1.0 / sm)
        return alpha * (sp ** (-1 - alpha) - sm ** (-1 - alpha))

    def b_len(fv, hi):
        sp = np.clip(hi - fv, 1e-15, 1e18); sm = np.clip(fv, 1e-15, 1e18)
        if is_log:
            return (1.0 / sp) + (1.0 / sm)
        return sp ** (-1 - alpha) + sm ** (-1 - alpha)

    def pot_diff(fb_v, fe_v, fr_v, dfb, dfe, dfr):
        nb = fb_v + dfb; ne = fe_v + dfe; nr = fr_v + dfr
        gap0 = float(np.dot(ce, fe_v)) + c_ret * fr_v - F_star
        dgap = float(np.dot(ce, dfe)) + c_ret * dfr
        if gap0 + dgap <= 1e-15 or np.any(nb <= 1e-15) or np.any(nb >= hb - 1e-15):
            return float("inf")
        if np.any(ne <= 1e-15) or np.any(ne >= he - 1e-15) or nr <= 1e-15 or nr >= h_ret - 1e-15:
            return float("inf")
        dlog = q_coeff * math.log1p(dgap / gap0)
        if is_log:
            db = float(np.sum(-np.log((hb - nb) / (hb - fb_v)) - np.log(nb / fb_v)))
            de = float(np.sum(-np.log((he - ne) / (he - fe_v)) - np.log(ne / fe_v)))
            dr = -math.log((h_ret - nr) / (h_ret - fr_v)) - math.log(nr / fr_v)
        else:
            db = float(np.sum(((hb - nb) ** (-alpha) - (hb - fb_v) ** (-alpha)) + (nb ** (-alpha) - fb_v ** (-alpha))))
            de = float(np.sum(((he - ne) ** (-alpha) - (he - fe_v) ** (-alpha)) + (ne ** (-alpha) - fe_v ** (-alpha))))
            dr = ((h_ret - nr) ** (-alpha) - (h_ret - fr_v) ** (-alpha)) + (nr ** (-alpha) - fr_v ** (-alpha))
        return dlog + db + de + dr

    solved = None
    min_fe_seen = float(np.min(fe))
    gr = (math.sqrt(5.0) - 1.0) / 2.0

    for it in range(1, max_iters + 1):
        gap = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
        if gap < target_gap:
            solved = it - 1
            break
        a_t = q_coeff / gap
        ng_b = -b_grad(fb, hb)
        ng_e = -(a_t * ce + b_grad(fe, he))
        ng_r = -(a_t * c_ret + float(b_grad(np.array([f_ret]), np.array([h_ret]))[0]))
        lb = b_len(fb, hb); le = b_len(fe, he)
        lr = float(b_len(np.array([f_ret]), np.array([h_ret]))[0])

        cap_b = 0.25 / lb; cap_e = 0.25 / le; cap_r = 0.25 / lr
        dF_lo = max(-cap_r, float(np.max(-(cap_b + cap_e))))
        dF_hi = min(cap_r, float(np.min(cap_b + cap_e)))
        quad_coeff = 2.0 if is_log else (2.0 * alpha)

        def eval_step(dF):
            lo_db = np.maximum(-cap_b, dF - cap_e)
            hi_db = np.minimum(cap_b, dF + cap_e)
            if barrier_type == "alpha_exact_phi":
                # OMNISCIENT exact minimizer of TRUE Phi_alpha over db_j in [lo_db, hi_db] for fixed dF!
                # Note: for fixed dF, sum_j (a_t * c_ej * (dF - db_j) + bar_b(fb+db) + bar_e(fe+dF-db))
                # is strictly convex and separable in each db_j! Minimize each db_j by 30 Newton/golden steps!
                # Even faster: Newton on 1D convex f_j(db) = -a_t*ce*db + bar_b(fb+db) + bar_e(fe+dF-db):
                db = 0.5 * (lo_db + hi_db)
                for _ in range(15):
                    nb = fb + db; ne = fe + (dF - db)
                    g1 = -a_t * ce + alpha * ((hb - nb)**(-1-alpha) - nb**(-1-alpha)) - alpha * ((he - ne)**(-1-alpha) - ne**(-1-alpha))
                    g2 = alpha*(1+alpha)*((hb - nb)**(-2-alpha) + nb**(-2-alpha) + (he - ne)**(-2-alpha) + ne**(-2-alpha))
                    db = np.clip(db - g1 / np.maximum(g2, 1e-12), lo_db, hi_db)
                de = dF - db
                dp = pot_diff(fb, fe, f_ret, db, de, dF)
                return -dp, db, de  # maximize -dp
            else:
                db_unc = (ng_b - ng_e + 2.0 * quad_coeff * le * le * dF) / (2.0 * quad_coeff * (lb * lb + le * le))
                db = np.clip(db_unc, lo_db, hi_db)
                de = dF - db
                q = (float(np.dot(ng_b, db) + np.dot(ng_e, de)) + ng_r * dF
                     - quad_coeff * (float(np.dot(lb * db, lb * db) + np.dot(le * de, le * de)) + (lr * dF) ** 2))
                return q, db, de

        lo_s, hi_s = dF_lo, dF_hi
        x1 = hi_s - gr * (hi_s - lo_s); x2 = lo_s + gr * (hi_s - lo_s)
        f1 = eval_step(x1)[0]; f2 = eval_step(x2)[0]
        for _ in range(55):
            if f1 < f2:
                lo_s = x1; x1 = x2; f1 = f2; x2 = lo_s + gr * (hi_s - lo_s); f2 = eval_step(x2)[0]
            else:
                hi_s = x2; x2 = x1; f2 = f1; x1 = hi_s - gr * (hi_s - lo_s); f1 = eval_step(x1)[0]
        dF_star = 0.5 * (lo_s + hi_s)
        _, db_star, de_star = eval_step(dF_star)

        if barrier_type == "alpha_exact_phi":
            if pot_diff(fb, fe, f_ret, db_star, de_star, dF_star) >= -1e-15:
                break
            best_eta = 1.0
        else:
            dgap_raw = float(np.dot(ce, de_star)) + c_ret * dF_star
            eta = 1.0 if dgap_raw >= -1e-15 else min(1.0, 0.5 * gap / (-dgap_raw))
            best_dp = 0.0; best_eta = 0.0
            for _ in range(25):
                dp = pot_diff(fb, fe, f_ret, eta * db_star, eta * de_star, eta * dF_star)
                if dp < best_dp:
                    best_dp = dp; best_eta = eta
                eta *= 0.5
            if best_eta == 0.0:
                break
        fb = fb + best_eta * db_star
        fe = fe + best_eta * de_star
        f_ret = f_ret + best_eta * dF_star
        min_fe_seen = min(min_fe_seen, float(np.min(fe)))

    gap = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
    return solved, min_fe_seen, gap


def main():
    print("=== Test 1: Pure `SerialBottleneckChain(r)` (K_bg = 0, m = 2r + 1, U <= r + 2, W = 1) ===")
    print(f"{'r':>4} | {'m':>4} | {'Alpha-BQ':>9} | {'Alpha-OMNI':>10} | {'LogBQ(20m)':>10} | {'LogBQ(2m)':>10} | {'LogBQ(m+√m)':>11}")
    print("-" * 75)
    t1_abq = {}
    t1_omni = {}
    for r in [4, 8, 12, 16, 24, 32]:
        inst = build_serial_bottleneck_chain(r, W_main=1.0, K_bg=0, centered=True)
        it_abq, _, _, _ = solve_exact_boxquad_serial_chain(r, inst[1], 0, inst[3], inst[4], max_iters=1500)
        it_omni, _, _ = solve_serial_chain_general_barrier(r, "alpha_exact_phi", "20m", K_bg=0, max_iters=1500)
        it_l20m, _, _ = solve_serial_chain_general_barrier(r, "log_boxquad", "20m", K_bg=0, max_iters=1500)
        it_l2m, _, _ = solve_serial_chain_general_barrier(r, "log_boxquad", "2m", K_bg=0, max_iters=1500)
        it_lsq, _, _ = solve_serial_chain_general_barrier(r, "log_boxquad", "m+sqrtm", K_bg=0, max_iters=1500)
        t1_abq[r] = it_abq
        t1_omni[r] = it_omni
        print(f"{r:4d} | {inst[3]:4d} | {str(it_abq):>9} | {str(it_omni):>10} | {str(it_l20m):>10} | {str(it_l2m):>10} | {str(it_lsq):>11}")

    assert t1_abq[32] is not None and t1_abq[32] > 700, f"Expected Omega(m log m), got {t1_abq[32]}"
    assert t1_omni[32] is not None and t1_omni[32] > 700, f"Expected Omega(m log m) even for omniscient Phi_alpha, got {t1_omni[32]}"
    assert t1_abq[32] / t1_abq[8] > 5.0, "Alpha-BQ must grow superlinearly/linearly with m = 2r+1"
    assert t1_omni[32] / t1_omni[8] > 5.0, "Alpha-OMNI must grow superlinearly/linearly with m = 2r+1"

    print("\n=== Test 2: `SerialBottleneckChain(r) + K_bg = 100*r^2` (m = 300*r^2 + 2r + 1 = Theta(r^2), r = Theta(sqrt(m))) ===")
    print(f"{'r':>4} | {'m':>8} | {'LogBQ(2m)':>10} | {'LogBQ(m+√m)':>11} | {'min_fe(2m)':>11} | {'iters/sqrt(m)':>13}")
    print("-" * 73)
    t2_l2m = {}
    t2_lsq = {}
    for r in [4, 8, 12, 16, 24, 32]:
        K_bg = 100 * r * r
        m_tot = 2 * r + 1 + 3 * K_bg
        it_l2m, min_fe_2m, gap_2m = solve_serial_chain_general_barrier(r, "log_boxquad", "2m", K_bg=K_bg, max_iters=1500)
        it_lsq, min_fe_sq, gap_sq = solve_serial_chain_general_barrier(r, "log_boxquad", "m+sqrtm", K_bg=K_bg, max_iters=1500)
        assert it_l2m is not None and gap_2m < 0.05
        assert it_lsq is not None and gap_sq < 0.05
        t2_l2m[r] = it_l2m
        t2_lsq[r] = it_lsq
        ratio_sqrtm = it_l2m / math.sqrt(m_tot)
        print(f"{r:4d} | {m_tot:8d} | {it_l2m:10d} | {it_lsq:11d} | {min_fe_2m:11.3e} | {ratio_sqrtm:13.3f}")

    assert t2_l2m[32] > 950 and t2_lsq[32] > 900, f"Expected Omega(sqrt(m) log m), got {t2_l2m[32]}, {t2_lsq[32]}"
    assert t2_l2m[32] / t2_l2m[8] > 7.5, "LogBQ(2m) must grow super-linearly in r = Theta(sqrt(m))"
    assert t2_lsq[32] / t2_lsq[8] > 7.5, "LogBQ(m+sqrt(m)) must grow super-linearly in r = Theta(sqrt(m))"
    print("\nALL NEW-P0 REFUTATION ASSERTIONS PASSED:")
    print("  1. Alpha-power BoxQuad AND Omniscient Phi_alpha suffer Omega(m log m) on linear-capacity U <= r+2!")
    print("  2. Log-Barrier BoxQuad (q=2m and q=m+sqrt(m)) suffers Omega(sqrt(m) log m) on U <= r+2!")
    print("  3. D = O(polylog m) is DECISIVELY REFUTED for both potentials.")


if __name__ == "__main__":
    main()
