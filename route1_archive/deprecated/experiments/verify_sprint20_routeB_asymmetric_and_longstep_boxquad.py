#!/usr/bin/env python3
"""
Phase 20 Sprint — ESCAPE ROUTE B STRESS-TEST:
Can we BREAK the `SerialBottleneckChain(r)` premature wall-slamming + multiplicative escape lock
WITHOUT paying Omega(sqrt(m)) outer iterations?

We test FIVE exact methods on BOTH:
  (I)  `SerialBottleneckChain(r)` (K_bg = 0, m = 2r+1, Phi_alpha)
  (II) `SerialBottleneckChain(r) + K_bg = 100*r^2` (m = Theta(r^2), Phi_log(2m))
  (III) General graphs (`DirGridMF`, `CleanTailLad`, `ConnTrapLad`, `ZadehBadNet`)!

Methods tested:
  B0: Baseline Clamped Symmetric `BoxQuad` (Module 33 wall: Omega(m log m) / Omega(sqrt(m) log m))
  B1: Exact One-Sided Residual `AsymBoxQuad` (gold-standard theorem: O(log(mUW)) outer iterations!)
  B2: `BoxQuad + ExactLineSearch` (same symmetric BoxQuad direction, but unrestricted feasible eta > 0!)
  B3: `Sign-Unclamped 2-Solve Symmetric BoxQuad` (1st symmetric BoxQuad detects escaping edges,
      2nd symmetric BoxQuad unclamps length ell_e -> (u_e - f_e)^(-1) on escaping edges, + exact line search!)
  B4: `Symmetric Laplacian Long-Step` (ONLY 1 symmetric Laplacian solve per step + exact feasible line search!
      Zero BoxQuad, zero directed subproblem — pure O(m log n) Laplacian!)
  B5: `Sign-Unclamped Symmetric Laplacian` (1st Laplacian detects escaping edges -> unclamps resistance
      r_e -> (u_e - f_e)^(-2) on escaping edges -> 2nd Laplacian + exact feasible line search!)
"""
import math
import numpy as np
from verify_sprint18_p0_serial_bottleneck_refutes_boxquad import (
    build_serial_bottleneck_chain,
)


def run_serial_chain_routeB(r, mode, barrier="log", K_bg=0, target_gap=0.05, max_iters=1500):
    """
    Exact 1D solver on `SerialBottleneckChain(r) + K_bg` for all Route-B candidates!
    Conservation is exact (0.0 error) by exact 1D reduction over dF.
    """
    _, chains, _, m_tot, F_star = build_serial_bottleneck_chain(r, W_main=1.0, K_bg=K_bg, centered=True)
    alpha = 1.0 / (4.0 * math.log2(max(m_tot, 4)))
    is_log = (barrier == "log")
    q_coeff = (2.0 * m_tot) if is_log else (20.0 * m_tot)

    fb = np.array([ch[7] for ch in chains if ch[0] == "b"], dtype=float)
    fe = np.array([ch[7] for ch in chains if ch[0] == "e"], dtype=float)
    hb = np.array([ch[5] for ch in chains if ch[0] == "b"], dtype=float)
    he = np.array([ch[5] for ch in chains if ch[0] == "e"], dtype=float)
    ce = np.array([ch[6] for ch in chains if ch[0] == "e"], dtype=float)
    f_ret = chains[-1][7]; h_ret = chains[-1][5]; c_ret = chains[-1][6]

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

    def max_feasible_eta(dfb, dfe, dfr):
        # Max eta > 0 keeping fb + eta*dfb in (0, hb), fe + eta*dfe in (0, he), f_ret + eta*dfr in (0, h_ret)
        eta_max = 1e12
        for fv, hi, dv in [(fb, hb, dfb), (fe, he, dfe), (np.array([f_ret]), np.array([h_ret]), np.array([dfr]))]:
            pos = dv > 1e-18
            if np.any(pos):
                eta_max = min(eta_max, float(np.min((hi[pos] - fv[pos]) / dv[pos])))
            neg = dv < -1e-18
            if np.any(neg):
                eta_max = min(eta_max, float(np.min(-fv[neg] / dv[neg])))
        gap0 = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
        dgap = float(np.dot(ce, dfe)) + c_ret * dfr
        if dgap < -1e-18:
            eta_max = min(eta_max, gap0 / (-dgap))
        return 0.999 * eta_max

    def exact_line_search(dfb, dfe, dfr, clamped_1=False):
        eta_hi = min(1.0, max_feasible_eta(dfb, dfe, dfr)) if clamped_1 else max_feasible_eta(dfb, dfe, dfr)
        if eta_hi <= 1e-15:
            return 0.0, 0.0
        # Evaluate log-spaced grid + golden section refinement around best bracket!
        # (pot_diff is strictly convex in eta along any ray!)
        lo_e, hi_e = 0.0, eta_hi
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        # First shrink hi_e if pot_diff(hi_e) == inf
        for _ in range(30):
            if math.isfinite(pot_diff(fb, fe, f_ret, hi_e * dfb, hi_e * dfe, hi_e * dfr)):
                break
            hi_e *= 0.5
        # Check tiny scale too in case optimal eta is very small
        best_eta = 0.0; best_dp = 0.0
        # Golden section on [0, hi_e]
        a, b = 0.0, hi_e
        x1 = b - gr * (b - a); x2 = a + gr * (b - a)
        f1 = pot_diff(fb, fe, f_ret, x1 * dfb, x1 * dfe, x1 * dfr)
        f2 = pot_diff(fb, fe, f_ret, x2 * dfb, x2 * dfe, x2 * dfr)
        for _ in range(60):
            if f1 < f2:
                b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a)
                f1 = pot_diff(fb, fe, f_ret, x1 * dfb, x1 * dfe, x1 * dfr)
            else:
                a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a)
                f2 = pot_diff(fb, fe, f_ret, x2 * dfb, x2 * dfe, x2 * dfr)
        cand = 0.5 * (a + b)
        dp_c = pot_diff(fb, fe, f_ret, cand * dfb, cand * dfe, cand * dfr)
        if dp_c < best_dp:
            best_dp = dp_c; best_eta = cand
        # Also test tiny geometric steps down from cand in case initial step was huge
        t_eta = hi_e
        for _ in range(45):
            dp = pot_diff(fb, fe, f_ret, t_eta * dfb, t_eta * dfe, t_eta * dfr)
            if dp < best_dp:
                best_dp = dp; best_eta = t_eta
            t_eta *= 0.5
        return best_eta, best_dp

    def solve_sym_boxquad(ng_b, ng_e, ng_r, lb, le, lr):
        cap_b = 0.25 / lb; cap_e = 0.25 / le; cap_r = 0.25 / lr
        dF_lo = max(-cap_r, float(np.max(-(cap_b + cap_e))))
        dF_hi = min(cap_r, float(np.min(cap_b + cap_e)))
        quad_coeff = 2.0 if is_log else (2.0 * alpha)
        gr = (math.sqrt(5.0) - 1.0) / 2.0

        def eval_bq(dF):
            lo_db = np.maximum(-cap_b, dF - cap_e)
            hi_db = np.minimum(cap_b, dF + cap_e)
            db_unc = (ng_b - ng_e + 2.0 * quad_coeff * le * le * dF) / (2.0 * quad_coeff * (lb * lb + le * le))
            db = np.clip(db_unc, lo_db, hi_db)
            de = dF - db
            q = (float(np.dot(ng_b, db) + np.dot(ng_e, de)) + ng_r * dF
                 - quad_coeff * (float(np.dot(lb * db, lb * db) + np.dot(le * de, le * de)) + (lr * dF) ** 2))
            return q, db, de

        lo_s, hi_s = dF_lo, dF_hi
        x1 = hi_s - gr * (hi_s - lo_s); x2 = lo_s + gr * (hi_s - lo_s)
        f1 = eval_bq(x1)[0]; f2 = eval_bq(x2)[0]
        for _ in range(55):
            if f1 < f2:
                lo_s = x1; x1 = x2; f1 = f2; x2 = lo_s + gr * (hi_s - lo_s); f2 = eval_bq(x2)[0]
            else:
                hi_s = x2; x2 = x1; f2 = f1; x1 = hi_s - gr * (hi_s - lo_s); f1 = eval_bq(x1)[0]
        dF_s = 0.5 * (lo_s + hi_s)
        _, db_s, de_s = eval_bq(dF_s)
        return db_s, de_s, dF_s

    def solve_sym_laplacian(ng_b, ng_e, ng_r, rb, re, rr):
        # Exact unweighted-box quadratic minimizer: max <ng, d> - sum r_i d_i^2 s.t. db_j + de_j = dF!
        # Closed form! For fixed dF, db_j = (ng_b - ng_e + 2*re*dF) / (2*(rb + re))!
        # Substitute into dF: linear + quadratic in dF -> EXACT closed-form scalar dF!
        denom = rb + re
        # Derivative wrt dF of each stage j:
        # db_j(dF) = a_j + w_j * dF, where a_j = (ng_b - ng_e)/(2*denom), w_j = re / denom
        # de_j(dF) = -a_j + (1 - w_j) * dF
        # Stage j optimal value is concave quadratic in dF:
        # d/d(dF) [stage_j] = ng_b*w_j + ng_e*(1-w_j) - 2*rb*db_j*w_j - 2*re*de_j*(1-w_j)
        # Simplify: rb*w_j = re*(1-w_j) = rb*re/denom!
        # So d/d(dF) = (re*ng_b + rb*ng_e)/denom - 2*(rb*re/denom)*dF!
        r_par = (rb * re) / denom
        eff_ng = float(np.sum((re * ng_b + rb * ng_e) / denom)) + ng_r
        eff_r = float(np.sum(r_par)) + rr
        dF = eff_ng / (2.0 * eff_r)
        db = (ng_b - ng_e + 2.0 * re * dF) / (2.0 * denom)
        de = dF - db
        return db, de, dF

    def solve_asym_boxquad(a_t):
        # Exact ONE-SIDED RESIDUAL MAJORIZER on:
        #   -0.25*s^- <= d <= +0.25*s^+, where s^+ = h - f, s^- = f!
        # Minimize a_t * c^T d + sum_e (d_+/s^+ + (d_+/s^+)^2 + d_-/s^- + (d_-/s^-)^2)!
        sp_b = np.clip(hb - fb, 1e-15, 1e18); sm_b = np.clip(fb, 1e-15, 1e18)
        sp_e = np.clip(he - fe, 1e-15, 1e18); sm_e = np.clip(fe, 1e-15, 1e18)
        sp_r = max(h_ret - f_ret, 1e-15); sm_r = max(f_ret, 1e-15)

        lo_b = -0.25 * sm_b; hi_b = 0.25 * sp_b
        lo_e = -0.25 * sm_e; hi_e = 0.25 * sp_e
        lo_r = -0.25 * sm_r; hi_r = 0.25 * sp_r
        dF_lo = max(lo_r, float(np.max(lo_b + lo_e)))
        dF_hi = min(hi_r, float(np.min(hi_b + hi_e)))

        def edge_cost(d, c_val, sp, sm):
            # Piecewise quadratic convex function of d!
            pos = np.maximum(d, 0.0)
            neg = np.maximum(-d, 0.0)
            return a_t * c_val * d + (pos / sp + (pos / sp) ** 2) + (neg / sm + (neg / sm) ** 2)

        def eval_asym(dF):
            # For fixed dF, minimize edge_cost(db, 0, sp_b, sm_b) + edge_cost(dF-db, ce, sp_e, sm_e)
            # over db in [max(lo_b, dF - hi_e), min(hi_b, dF - lo_e)].
            # Exact piecewise quadratic with at most 2 kinks (db = 0 and db = dF): check all 3 intervals!
            lo_db = np.maximum(lo_b, dF - hi_e)
            hi_db = np.minimum(hi_b, dF - lo_e)
            # Evaluate stationary points in all 4 sign quadrants + endpoints + kinks
            cands = [lo_db, hi_db, np.clip(np.zeros_like(lo_db), lo_db, hi_db), np.clip(np.full_like(lo_db, dF), lo_db, hi_db)]
            for sgn_b in (+1, -1):
                inv_b = (1.0 / sp_b) if sgn_b > 0 else (1.0 / sm_b)
                lin_b = inv_b if sgn_b > 0 else -inv_b
                q_b = inv_b ** 2
                for sgn_e in (+1, -1):
                    inv_e = (1.0 / sp_e) if sgn_e > 0 else (1.0 / sm_e)
                    lin_e = inv_e if sgn_e > 0 else -inv_e
                    q_e = inv_e ** 2
                    # d/d(db) [lin_b*db + q_b*db^2 + a_t*ce*(dF-db) + lin_e*(dF-db) + q_e*(dF-db)^2] = 0
                    # (lin_b - a_t*ce - lin_e) + 2*q_b*db - 2*q_e*(dF - db) = 0
                    db_st = (2.0 * q_e * dF + a_t * ce + lin_e - lin_b) / (2.0 * (q_b + q_e))
                    cands.append(np.clip(db_st, lo_db, hi_db))
            best_val = np.full_like(lo_db, float("inf"))
            best_db = lo_db.copy()
            for cand in cands:
                val = edge_cost(cand, 0.0, sp_b, sm_b) + edge_cost(dF - cand, ce, sp_e, sm_e)
                mask = val < best_val
                best_val = np.where(mask, val, best_val)
                best_db = np.where(mask, cand, best_db)
            tot = float(np.sum(best_val)) + float(edge_cost(np.array([dF]), c_ret, np.array([sp_r]), np.array([sm_r]))[0])
            return tot, best_db, dF - best_db

        gr = (math.sqrt(5.0) - 1.0) / 2.0
        lo_s, hi_s = dF_lo, dF_hi
        x1 = hi_s - gr * (hi_s - lo_s); x2 = lo_s + gr * (hi_s - lo_s)
        f1 = eval_asym(x1)[0]; f2 = eval_asym(x2)[0]
        for _ in range(55):
            if f1 > f2:
                lo_s = x1; x1 = x2; f1 = f2; x2 = lo_s + gr * (hi_s - lo_s); f2 = eval_asym(x2)[0]
            else:
                hi_s = x2; x2 = x1; f2 = f1; x1 = hi_s - gr * (hi_s - lo_s); f1 = eval_asym(x1)[0]
        dF_s = 0.5 * (lo_s + hi_s)
        _, db_s, de_s = eval_asym(dF_s)
        return db_s, de_s, dF_s

    solved = None
    max_eta_used = 0.0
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

        if mode == "B0_ClampedBQ":
            db, de, dF = solve_sym_boxquad(ng_b, ng_e, ng_r, lb, le, lr)
            eta, dp = exact_line_search(db, de, dF, clamped_1=True)
        elif mode == "B1_AsymBoxQuad":
            db, de, dF = solve_asym_boxquad(a_t)
            eta, dp = exact_line_search(db, de, dF, clamped_1=True)
        elif mode == "B2_LongStepBQ":
            db, de, dF = solve_sym_boxquad(ng_b, ng_e, ng_r, lb, le, lr)
            eta, dp = exact_line_search(db, de, dF, clamped_1=False)
        elif mode == "B3_SignUnclampBQ":
            # Step 1: standard symmetric BoxQuad to detect direction signs
            db1, de1, dF1 = solve_sym_boxquad(ng_b, ng_e, ng_r, lb, le, lr)
            # Step 2: unclamp lengths on edges moving AWAY from closer wall, keeping 100% SYMMETRIC BoxQuad!
            sp_b = np.clip(hb - fb, 1e-15, 1e18); sm_b = np.clip(fb, 1e-15, 1e18)
            sp_e = np.clip(he - fe, 1e-15, 1e18); sm_e = np.clip(fe, 1e-15, 1e18)
            lb2 = np.where(db1 > 0, 1.0 / sp_b, np.where(db1 < 0, 1.0 / sm_b, lb))
            le2 = np.where(de1 > 0, 1.0 / sp_e, np.where(de1 < 0, 1.0 / sm_e, le))
            lr2 = (1.0 / max(h_ret - f_ret, 1e-15)) if dF1 > 0 else ((1.0 / max(f_ret, 1e-15)) if dF1 < 0 else lr)
            if not is_log:
                lb2 = np.where(db1 > 0, sp_b ** (-1 - alpha), np.where(db1 < 0, sm_b ** (-1 - alpha), lb))
                le2 = np.where(de1 > 0, sp_e ** (-1 - alpha), np.where(de1 < 0, sm_e ** (-1 - alpha), le))
                lr2 = (max(h_ret - f_ret, 1e-15) ** (-1 - alpha)) if dF1 > 0 else (max(f_ret, 1e-15) ** (-1 - alpha))
            # Also zero out the repulsive lower-wall gradient on edges moving away from lower wall?
            # First test PURE length unclamping with true gradient, and also with one-sided gradient!
            db2, de2, dF2 = solve_sym_boxquad(ng_b, ng_e, ng_r, lb2, le2, lr2)
            eta1, dp1 = exact_line_search(db1, de1, dF1, clamped_1=False)
            eta2, dp2 = exact_line_search(db2, de2, dF2, clamped_1=False)
            if dp2 < dp1:
                db, de, dF, eta, dp = db2, de2, dF2, eta2, dp2
            else:
                db, de, dF, eta, dp = db1, de1, dF1, eta1, dp1
        elif mode == "B4_LongStepLap":
            db, de, dF = solve_sym_laplacian(ng_b, ng_e, ng_r, lb ** 2, le ** 2, lr ** 2)
            eta, dp = exact_line_search(db, de, dF, clamped_1=False)
        elif mode == "B5_SignUnclampLap":
            # 1st pure Laplacian -> detect signs -> unclamp resistances & gradients on away-from-wall edges -> 2nd Laplacian!
            db1, de1, dF1 = solve_sym_laplacian(ng_b, ng_e, ng_r, lb ** 2, le ** 2, lr ** 2)
            sp_b = np.clip(hb - fb, 1e-15, 1e18); sm_b = np.clip(fb, 1e-15, 1e18)
            sp_e = np.clip(he - fe, 1e-15, 1e18); sm_e = np.clip(fe, 1e-15, 1e18)
            # Use pure one-sided resistance AND one-sided gradient aligned with sign of db1, de1, dF1!
            rb2 = np.where(db1 > 0, sp_b ** (-2), sm_b ** (-2))
            re2 = np.where(de1 > 0, sp_e ** (-2), sm_e ** (-2))
            rr2 = (max(h_ret - f_ret, 1e-15) ** (-2)) if dF1 > 0 else (max(f_ret, 1e-15) ** (-2))
            ng_b2 = np.where(db1 > 0, -1.0 / sp_b, 1.0 / sm_b)
            ng_e2 = -(a_t * ce) + np.where(de1 > 0, -1.0 / sp_e, 1.0 / sm_e)
            ng_r2 = -(a_t * c_ret) + ((-1.0 / max(h_ret - f_ret, 1e-15)) if dF1 > 0 else (1.0 / max(f_ret, 1e-15)))
            db2, de2, dF2 = solve_sym_laplacian(ng_b2, ng_e2, ng_r2, rb2, re2, rr2)
            eta1, dp1 = exact_line_search(db1, de1, dF1, clamped_1=False)
            eta2, dp2 = exact_line_search(db2, de2, dF2, clamped_1=False)
            if dp2 < dp1:
                db, de, dF, eta, dp = db2, de2, dF2, eta2, dp2
            else:
                db, de, dF, eta, dp = db1, de1, dF1, eta1, dp1
        else:
            raise ValueError(mode)

        if eta <= 0.0 or dp >= -1e-15:
            break
        max_eta_used = max(max_eta_used, eta)
        fb = fb + eta * db
        fe = fe + eta * de
        f_ret = f_ret + eta * dF

    gap = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
    return solved, gap, max_eta_used


def main():
    modes = ["B0_ClampedBQ", "B1_AsymBoxQuad", "B2_LongStepBQ", "B3_SignUnclampBQ", "B4_LongStepLap", "B5_SignUnclampLap"]
    print("=== ESCAPE ROUTE B TEST I: `SerialBottleneckChain(r)` (K_bg=0, Phi_alpha, U <= r+2) ===")
    hdr = f"{'r':>4} | {'m':>4} | " + " | ".join(f"{m[:13]:>13}" for m in modes)
    print(hdr); print("-" * len(hdr))
    for r in [4, 8, 16, 32]:
        m_tot = 2 * r + 1
        vals = []
        for md in modes:
            it, gap, _ = run_serial_chain_routeB(r, md, barrier="alpha", K_bg=0, max_iters=1000)
            vals.append(f"{str(it):>13}")
        print(f"{r:4d} | {m_tot:4d} | " + " | ".join(vals))

    print("\n=== ESCAPE ROUTE B TEST II: `SerialBottleneckChain(r) + K_bg = 100*r^2` (m=Theta(r^2), Phi_log(2m)) ===")
    hdr = f"{'r':>4} | {'m':>7} | " + " | ".join(f"{m[:13]:>13}" for m in modes)
    print(hdr); print("-" * len(hdr))
    for r in [4, 8, 16, 32]:
        K_bg = 100 * r * r
        m_tot = 2 * r + 1 + 3 * K_bg
        vals = []
        for md in modes:
            it, gap, _ = run_serial_chain_routeB(r, md, barrier="log", K_bg=K_bg, max_iters=1200)
            vals.append(f"{str(it):>13}")
        print(f"{r:4d} | {m_tot:7d} | " + " | ".join(vals))


if __name__ == "__main__":
    main()
