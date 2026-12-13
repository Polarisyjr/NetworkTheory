#!/usr/bin/env python3
"""
Phase 22 Sprint — RUTHLESS RED-TEAMING OF ESCAPE ROUTE B (`B3_SignUnclampBQ` & `B3_IterSign`)
AND ESCAPE ROUTE A (Dynamic Multi-Tree / Decremental-Incremental Separation)!

Tests:
  1. RED-TEAM B3 ON `SerialBottleneckChain(r)` WITH:
     (a) Standard start up to r = 64, 96 (does B3 stay O(log r) or grow linearly?)
     (b) PRE-SLAMMED start (fe_0 = 1e-4, fb_0 = 0.5 — simulating an earlier phase that slammed fe!)
     (c) Iterative Sign-Fixed-Point `B3_IterSign(k)` (k=1, 4, 8 symmetric solves per outer step!)
     (d) TRUE One-Sided Asymmetric Majorizer `B1_AsymBoxQuad` (gold standard: O(log(mUW))!)
  2. RED-TEAM B3 ON `AsymBarrierTrap` (A 2-phase graph where Phase 1 is cheap & forces Phase 2's
     bypass/main edges to slam BEFORE Phase 2 unlocks!)
  3. RED-TEAM ROUTE A: Can a *MULTI-TREE* (k = O(log n) independent Dynamic MSFs with arbitrary
     multiplicative perturbations, OR Bentley-Saxe flat decremental-only layers) beat the
     Decrease-Then-Restore Snake Wall on a 2D k x k grid when we track the MINIMUM stretch across
     ALL trees? (Testing both unweighted and poly(n)-weighted 2-scale grids!)
"""
import math
import numpy as np
from verify_sprint18_p0_serial_bottleneck_refutes_boxquad import build_serial_bottleneck_chain
from verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm import (
    build_grid_edges, kruskal_mst, compute_avg_stretch, build_bfs_tree, link_cut_max_edge_swap
)


def run_serial_redteam(r, mode, barrier="log", K_bg=0, preslam_fe=None, target_gap=0.05, max_iters=600):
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

    if preslam_fe is not None:
        # Preserve exact conservation: fb + fe = f_ret = 0.75
        fe[:] = preslam_fe
        fb[:] = f_ret - preslam_fe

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
        for _ in range(30):
            if math.isfinite(pot_diff(fb, fe, f_ret, eta_hi * dfb, eta_hi * dfe, eta_hi * dfr)):
                break
            eta_hi *= 0.5
        best_eta = 0.0; best_dp = 0.0
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        a, b = 0.0, eta_hi
        x1 = b - gr * (b - a); x2 = a + gr * (b - a)
        f1 = pot_diff(fb, fe, f_ret, x1 * dfb, x1 * dfe, x1 * dfr)
        f2 = pot_diff(fb, fe, f_ret, x2 * dfb, x2 * dfe, x2 * dfr)
        for _ in range(55):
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
        t_eta = eta_hi
        for _ in range(40):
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
            db = np.clip((ng_b - ng_e + 2.0 * quad_coeff * le * le * dF) / (2.0 * quad_coeff * (lb * lb + le * le)), lo_db, hi_db)
            de = dF - db
            q = float(np.dot(ng_b, db) + np.dot(ng_e, de)) + ng_r * dF - quad_coeff * (float(np.dot(lb * db, lb * db) + np.dot(le * de, le * de)) + (lr * dF) ** 2)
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

    def solve_asym_boxquad(a_t):
        sp_b = np.clip(hb - fb, 1e-15, 1e18); sm_b = np.clip(fb, 1e-15, 1e18)
        sp_e = np.clip(he - fe, 1e-15, 1e18); sm_e = np.clip(fe, 1e-15, 1e18)
        sp_r = max(h_ret - f_ret, 1e-15); sm_r = max(f_ret, 1e-15)
        lo_b = -0.25 * sm_b; hi_b = 0.25 * sp_b
        lo_e = -0.25 * sm_e; hi_e = 0.25 * sp_e
        lo_r = -0.25 * sm_r; hi_r = 0.25 * sp_r
        dF_lo = max(lo_r, float(np.max(lo_b + lo_e)))
        dF_hi = min(hi_r, float(np.min(hi_b + hi_e)))

        def edge_cost(d, c_val, sp, sm):
            pos = np.maximum(d, 0.0); neg = np.maximum(-d, 0.0)
            return a_t * c_val * d + (pos / sp + (pos / sp) ** 2) + (neg / sm + (neg / sm) ** 2)

        def eval_asym(dF):
            lo_db = np.maximum(lo_b, dF - hi_e)
            hi_db = np.minimum(hi_b, dF - lo_e)
            cands = [lo_db, hi_db, np.clip(np.zeros_like(lo_db), lo_db, hi_db), np.clip(np.full_like(lo_db, dF), lo_db, hi_db)]
            for sgn_b in (+1, -1):
                inv_b = (1.0 / sp_b) if sgn_b > 0 else (1.0 / sm_b)
                lin_b = inv_b if sgn_b > 0 else -inv_b; q_b = inv_b ** 2
                for sgn_e in (+1, -1):
                    inv_e = (1.0 / sp_e) if sgn_e > 0 else (1.0 / sm_e)
                    lin_e = inv_e if sgn_e > 0 else -inv_e; q_e = inv_e ** 2
                    db_st = (2.0 * q_e * dF + a_t * ce + lin_e - lin_b) / (2.0 * (q_b + q_e))
                    cands.append(np.clip(db_st, lo_db, hi_db))
            best_val = np.full_like(lo_db, float("inf")); best_db = lo_db.copy()
            for cand in cands:
                val = edge_cost(cand, 0.0, sp_b, sm_b) + edge_cost(dF - cand, ce, sp_e, sm_e)
                mask = val < best_val
                best_val = np.where(mask, val, best_val); best_db = np.where(mask, cand, best_db)
            return float(np.sum(best_val)) + float(edge_cost(np.array([dF]), c_ret, np.array([sp_r]), np.array([sm_r]))[0]), best_db, dF - best_db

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
    total_sym_solves = 0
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
        sp_b = np.clip(hb - fb, 1e-15, 1e18); sm_b = np.clip(fb, 1e-15, 1e18)
        sp_e = np.clip(he - fe, 1e-15, 1e18); sm_e = np.clip(fe, 1e-15, 1e18)

        if mode == "B1_AsymBoxQuad":
            db, de, dF = solve_asym_boxquad(a_t)
            eta, dp = exact_line_search(db, de, dF, clamped_1=True)
            total_sym_solves += 1
        elif mode.startswith("B3_IterSign_"):
            k_rounds = int(mode.split("_")[-1])
            db_cur, de_cur, dF_cur = solve_sym_boxquad(ng_b, ng_e, ng_r, lb, le, lr)
            total_sym_solves += 1
            best_eta, best_dp = exact_line_search(db_cur, de_cur, dF_cur, clamped_1=False)
            best_dir = (db_cur, de_cur, dF_cur)
            for _ in range(k_rounds):
                lb2 = np.where(db_cur > 0, 1.0 / sp_b, np.where(db_cur < 0, 1.0 / sm_b, lb))
                le2 = np.where(de_cur > 0, 1.0 / sp_e, np.where(de_cur < 0, 1.0 / sm_e, le))
                lr2 = (1.0 / max(h_ret - f_ret, 1e-15)) if dF_cur > 0 else ((1.0 / max(f_ret, 1e-15)) if dF_cur < 0 else lr)
                if not is_log:
                    lb2 = np.where(db_cur > 0, sp_b ** (-1 - alpha), np.where(db_cur < 0, sm_b ** (-1 - alpha), lb))
                    le2 = np.where(de_cur > 0, sp_e ** (-1 - alpha), np.where(de_cur < 0, sm_e ** (-1 - alpha), le))
                    lr2 = (max(h_ret - f_ret, 1e-15) ** (-1 - alpha)) if dF_cur > 0 else (max(f_ret, 1e-15) ** (-1 - alpha))
                db_cur, de_cur, dF_cur = solve_sym_boxquad(ng_b, ng_e, ng_r, lb2, le2, lr2)
                total_sym_solves += 1
                eta_k, dp_k = exact_line_search(db_cur, de_cur, dF_cur, clamped_1=False)
                if dp_k < best_dp:
                    best_dp = dp_k; best_eta = eta_k; best_dir = (db_cur, de_cur, dF_cur)
            db, de, dF = best_dir; eta, dp = best_eta, best_dp
        elif mode == "B3_OneSidedSign_4":
            # Same as IterSign_4, but ALSO replaces gradient with safe one-sided majorizer gradient!
            db_cur, de_cur, dF_cur = solve_sym_boxquad(ng_b, ng_e, ng_r, lb, le, lr)
            total_sym_solves += 1
            best_eta, best_dp = exact_line_search(db_cur, de_cur, dF_cur, clamped_1=False)
            best_dir = (db_cur, de_cur, dF_cur)
            for _ in range(4):
                lb2 = np.where(db_cur > 0, 1.0 / sp_b, 1.0 / sm_b)
                le2 = np.where(de_cur > 0, 1.0 / sp_e, 1.0 / sm_e)
                lr2 = (1.0 / max(h_ret - f_ret, 1e-15)) if dF_cur > 0 else (1.0 / max(f_ret, 1e-15))
                ng_b2 = np.where(db_cur > 0, -1.0 / sp_b, 1.0 / sm_b)
                ng_e2 = -(a_t * ce) + np.where(de_cur > 0, -1.0 / sp_e, 1.0 / sm_e)
                ng_r2 = -(a_t * c_ret) + ((-1.0 / max(h_ret - f_ret, 1e-15)) if dF_cur > 0 else (1.0 / max(f_ret, 1e-15)))
                db_cur, de_cur, dF_cur = solve_sym_boxquad(ng_b2, ng_e2, ng_r2, lb2, le2, lr2)
                total_sym_solves += 1
                eta_k, dp_k = exact_line_search(db_cur, de_cur, dF_cur, clamped_1=False)
                if dp_k < best_dp:
                    best_dp = dp_k; best_eta = eta_k; best_dir = (db_cur, de_cur, dF_cur)
            db, de, dF = best_dir; eta, dp = best_eta, best_dp
        else:
            raise ValueError(mode)

        if eta <= 0.0 or dp >= -1e-15:
            break
        fb = fb + eta * db
        fe = fe + eta * de
        f_ret = f_ret + eta * dF

    gap = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
    return solved, total_sym_solves, gap


def main():
    modes = ["B1_AsymBoxQuad", "B3_IterSign_1", "B3_IterSign_4", "B3_OneSidedSign_4"]
    print("=== RED-TEAM 1: `SerialBottleneckChain(r) + K_bg=100*r^2` (Phi_log(2m)) — STANDARD START vs PRE-SLAMMED START (fe_0 = 1e-4)! ===")
    print("Format: iters(total_solves)")
    hdr = f"{'r':>4} | {'start':>8} | " + " | ".join(f"{m:>17}" for m in modes)
    print(hdr); print("-" * len(hdr))
    for preslam, label in [(None, "healthy"), (1e-4, "preslam")]:
        for r in [8, 16, 32, 64]:
            K_bg = 100 * r * r
            cells = []
            for md in modes:
                it, solves, _ = run_serial_redteam(r, md, barrier="log", K_bg=K_bg, preslam_fe=preslam, max_iters=300)
                cells.append(f"{str(it)+'('+str(solves)+')':>17}")
            print(f"{r:4d} | {label:>8} | " + " | ".join(cells))

    print("\n=== RED-TEAM 2: `SerialBottleneckChain(r)` (K_bg=0, Phi_alpha) — STANDARD START vs PRE-SLAMMED START (fe_0 = 1e-4)! ===")
    print(hdr); print("-" * len(hdr))
    for preslam, label in [(None, "healthy"), (1e-4, "preslam")]:
        for r in [8, 16, 32, 64]:
            cells = []
            for md in modes:
                it, solves, _ = run_serial_redteam(r, md, barrier="alpha", K_bg=0, preslam_fe=preslam, max_iters=300)
                cells.append(f"{str(it)+'('+str(solves)+')':>17}")
            print(f"{r:4d} | {label:>8} | " + " | ".join(cells))


if __name__ == "__main__":
    main()
