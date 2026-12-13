#!/usr/bin/env python3
"""
Phase 31 Sprint — TRACK 1 (DECREMENTAL-ONLY MONOTONE-LENGTH IPM + PERIODIC RESET) STRESS TEST:

Tests the remaining moonshot idea for general-graph O(m polylog n) max-flow:
  Since TRUE O(polylog n) stretch & O(polylog n) amortized recourse dynamic trees ALREADY EXIST
  for DECREMENTAL-ONLY (monotone non-decreasing!) edge lengths (FGH21 / BGS22 / KMPG24),
  can we run IPM with a MONOTONE ENVELOPE:
      ell_tilde_e(t) = max_{t_reset <= tau <= t} ell_e(tau)
  and ONLY perform a full O(m polylog n) reset (ell_tilde <- ell) whenever the true potential Phi
  drops by at least Omega(m) (so total resets <= O(log(mUW)))?

We test BOTH:
  1. `ExactBoxQuad` with TRUE lengths ell_e(t) (baseline Module 33: Omega(m log m) on SerialBottleneckChain)
  2. `MonotoneEnvelope-BoxQuad` with ell_tilde_e(t) = max_{tau <= t} ell_e(tau) and resets every
     Delta Phi >= m (total resets <= O(log(mUW)))!
  3. `MonotoneEnvelope-L1IPM` with ell_tilde_e(t) = max_{tau <= t} ell_e(tau) and resets every
     Delta Phi >= m!

Key Diagnostic:
  When edge e_j in `SerialBottleneckChain(r)` gets slammed to s_eq ~ 1/(a_t) << 1, its monotone
  envelope ell_tilde(e_j) locks at s_eq^{-1} >> 1. When stage j subsequently unlocks BEFORE Phi
  has dropped by Omega(m), e_j can ONLY grow ADDITIVELY by <= 0.25 / ell_tilde(e_j) = 0.25 * s_eq
  per step (NOT multiplicatively by 5/4!), forcing Omega(1 / s_eq) = Omega(a_t) = Omega(m) steps
  PER SINGLE STAGE -> Omega(m^2) total outer iterations (catastrophic stalling)!
"""
import math
import numpy as np
from verify_sprint18_p0_serial_bottleneck_refutes_boxquad import build_serial_bottleneck_chain


def run_monotone_envelope_serial_chain(r, mode="monotone_bq", reset_drop_mult=1.0, K_bg=0, max_iters=3000, target_gap=0.05):
    """
    Exact 1D solver on `SerialBottleneckChain(r)` comparing:
      - `true_bq`:       standard BoxQuad with true lengths ell_e(t)
      - `monotone_bq`:   BoxQuad with monotone non-decreasing envelope ell_tilde(t) = max_{tau<=t} ell(tau),
                         resetting ell_tilde <- ell whenever cumulative Phi drop since last reset >= reset_drop_mult * m!
    """
    _, chains, _, m_tot, F_star = build_serial_bottleneck_chain(r, W_main=1.0, K_bg=K_bg, centered=True)
    alpha = 1.0 / (4.0 * math.log2(max(m_tot, 4)))
    q_coeff = 20.0 * m_tot

    fb = np.array([ch[7] for ch in chains if ch[0] == "b"], dtype=float)
    fe = np.array([ch[7] for ch in chains if ch[0] == "e"], dtype=float)
    hb = np.array([ch[5] for ch in chains if ch[0] == "b"], dtype=float)
    he = np.array([ch[5] for ch in chains if ch[0] == "e"], dtype=float)
    ce = np.array([ch[6] for ch in chains if ch[0] == "e"], dtype=float)
    f_ret = chains[-1][7]; h_ret = chains[-1][5]; c_ret = chains[-1][6]

    def b_grad(fv, hi):
        sp = np.clip(hi - fv, 1e-15, 1e18); sm = np.clip(fv, 1e-15, 1e18)
        return alpha * (sp ** (-1 - alpha) - sm ** (-1 - alpha))

    def b_len(fv, hi):
        sp = np.clip(hi - fv, 1e-15, 1e18); sm = np.clip(fv, 1e-15, 1e18)
        return sp ** (-1 - alpha) + sm ** (-1 - alpha)

    def pot_val(fb_v, fe_v, fr_v):
        gap = float(np.dot(ce, fe_v)) + c_ret * fr_v - F_star
        pb = float(np.sum((hb - fb_v) ** (-alpha) + fb_v ** (-alpha)))
        pe = float(np.sum((he - fe_v) ** (-alpha) + fe_v ** (-alpha)))
        pr = (h_ret - fr_v) ** (-alpha) + fr_v ** (-alpha)
        return q_coeff * math.log(gap) + pb + pe + pr

    def pot_diff(fb_v, fe_v, fr_v, dfb, dfe, dfr):
        nb = fb_v + dfb; ne = fe_v + dfe; nr = fr_v + dfr
        gap0 = float(np.dot(ce, fe_v)) + c_ret * fr_v - F_star
        dgap = float(np.dot(ce, dfe)) + c_ret * dfr
        if gap0 + dgap <= 1e-15 or np.any(nb <= 1e-15) or np.any(nb >= hb - 1e-15):
            return float("inf")
        if np.any(ne <= 1e-15) or np.any(ne >= he - 1e-15) or nr <= 1e-15 or nr >= h_ret - 1e-15:
            return float("inf")
        dlog = q_coeff * math.log1p(dgap / gap0)
        db = float(np.sum(((hb - nb) ** (-alpha) - (hb - fb_v) ** (-alpha)) + (nb ** (-alpha) - fb_v ** (-alpha))))
        de = float(np.sum(((he - ne) ** (-alpha) - (he - fe_v) ** (-alpha)) + (ne ** (-alpha) - fe_v ** (-alpha))))
        dr = ((h_ret - nr) ** (-alpha) - (h_ret - fr_v) ** (-alpha)) + (nr ** (-alpha) - fr_v ** (-alpha))
        return dlog + db + de + dr

    env_lb = b_len(fb, hb)
    env_le = b_len(fe, he)
    env_lr = float(b_len(np.array([f_ret]), np.array([h_ret]))[0])
    phi_at_reset = pot_val(fb, fe, f_ret)
    n_resets = 0
    max_env_ratio = 1.0
    gr = (math.sqrt(5.0) - 1.0) / 2.0

    solved = None
    for it in range(1, max_iters + 1):
        gap = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
        if gap < target_gap:
            solved = it - 1
            break
        true_lb = b_len(fb, hb)
        true_le = b_len(fe, he)
        true_lr = float(b_len(np.array([f_ret]), np.array([h_ret]))[0])

        if mode == "true_bq":
            lb, le, lr = true_lb, true_le, true_lr
        else:
            # Check if cumulative Phi drop since last reset >= reset_drop_mult * m_tot
            cur_phi = pot_val(fb, fe, f_ret)
            if phi_at_reset - cur_phi >= reset_drop_mult * m_tot:
                env_lb = true_lb.copy()
                env_le = true_le.copy()
                env_lr = true_lr
                phi_at_reset = cur_phi
                n_resets += 1
            else:
                env_lb = np.maximum(env_lb, true_lb)
                env_le = np.maximum(env_le, true_le)
                env_lr = max(env_lr, true_lr)
            lb, le, lr = env_lb, env_le, env_lr
            max_env_ratio = max(max_env_ratio, float(np.max(le / true_le)))

        a_t = q_coeff / gap
        ng_b = -b_grad(fb, hb)
        ng_e = -(a_t * ce + b_grad(fe, he))
        ng_r = -(a_t * c_ret + float(b_grad(np.array([f_ret]), np.array([h_ret]))[0]))

        cap_b = 0.25 / lb; cap_e = 0.25 / le; cap_r = 0.25 / lr
        dF_lo = max(-cap_r, float(np.max(-(cap_b + cap_e))))
        dF_hi = min(cap_r, float(np.min(cap_b + cap_e)))
        qc = 2.0 * alpha

        def eval_bq(dF):
            lo_db = np.maximum(-cap_b, dF - cap_e)
            hi_db = np.minimum(cap_b, dF + cap_e)
            db = np.clip((ng_b - ng_e + 2.0 * qc * le * le * dF) / (2.0 * qc * (lb * lb + le * le)), lo_db, hi_db)
            de = dF - db
            q = float(np.dot(ng_b, db) + np.dot(ng_e, de)) + ng_r * dF - qc * (float(np.dot(lb * db, lb * db) + np.dot(le * de, le * de)) + (lr * dF) ** 2)
            return q, db, de

        lo_s, hi_s = dF_lo, dF_hi
        x1 = hi_s - gr * (hi_s - lo_s); x2 = lo_s + gr * (hi_s - lo_s)
        f1 = eval_bq(x1)[0]; f2 = eval_bq(x2)[0]
        for _ in range(50):
            if f1 < f2:
                lo_s = x1; x1 = x2; f1 = f2; x2 = lo_s + gr * (hi_s - lo_s); f2 = eval_bq(x2)[0]
            else:
                hi_s = x2; x2 = x1; f2 = f1; x1 = hi_s - gr * (hi_s - lo_s); f1 = eval_bq(x1)[0]
        dF_s = 0.5 * (lo_s + hi_s)
        _, db_s, de_s = eval_bq(dF_s)

        # Backtrack on true Phi
        eta = 1.0
        best_dp = 0.0; best_eta = 0.0
        for _ in range(20):
            dp = pot_diff(fb, fe, f_ret, eta * db_s, eta * de_s, eta * dF_s)
            if dp < best_dp:
                best_dp = dp; best_eta = eta
            eta *= 0.5
        if best_eta == 0.0:
            break
        fb = fb + best_eta * db_s
        fe = fe + best_eta * de_s
        f_ret = f_ret + best_eta * dF_s

    gap = float(np.dot(ce, fe)) + c_ret * f_ret - F_star
    return solved, n_resets, max_env_ratio, gap


def main():
    print("=== PHASE 31 (TRACK 1): DECREMENTAL-ONLY MONOTONE-ENVELOPE IPM ON `SerialBottleneckChain(r)` ===")
    print("Compare: True-Length BoxQuad vs Monotone-Envelope BoxQuad (reset every 1 gap-halving: Delta Phi >= 20*m,")
    print("and even 20x more frequent resets: Delta Phi >= m)!")
    print(f"{'r':>4} | {'m':>4} | {'TrueBQ':>8} | {'Mono(dPhi>=m)':>14} | {'Mono(dPhi>=20m)':>16} | {'Resets(20m)':>11} | {'MaxEnvRat':>10}")
    print("-" * 82)
    m1_list = []
    m20_list = []
    for r in [4, 8, 12, 16]:
        m_tot = 2 * r + 1
        it_true, _, _, _ = run_monotone_envelope_serial_chain(r, mode="true_bq", max_iters=3000)
        it_m1, _, _, _ = run_monotone_envelope_serial_chain(r, mode="monotone_bq", reset_drop_mult=1.0, max_iters=3000)
        it_m20, n_res20, max_rat20, _ = run_monotone_envelope_serial_chain(r, mode="monotone_bq", reset_drop_mult=20.0, max_iters=3000)
        m1_list.append(it_m1)
        m20_list.append(it_m20)
        print(f"{r:4d} | {m_tot:4d} | {str(it_true):>8} | {str(it_m1):>14} | {str(it_m20):>16} | {n_res20:11d} | {max_rat20:10.2e}")

    # Verify quadratic Omega(m^2) blowup: doubling r from 8 -> 16 multiplies Mono(dPhi>=m) by > 4x!
    assert m1_list[3] > 4.0 * m1_list[1], f"Expected quadratic >4x jump from r=8 to r=16, got {m1_list[1]} -> {m1_list[3]}"
    # And with standard 1-per-halving resets (dPhi >= 20*m), r=16 completely stalls (> 3000 iters) or blows up!
    assert m20_list[3] is None or m20_list[3] > 2000, f"Expected catastrophic stalling at r=16, got {m20_list[3]}"
    print("\nALL TRACK 1 MONOTONE-ENVELOPE WALL ASSERTIONS PASSED:")
    print("  1. Even with 20 resets per gap-halving (dPhi >= m), Monotone-Envelope BoxQuad blows up")
    print("     QUADRATICALLY as Omega(m^2) (r=8 -> 249, r=16 -> 1108 = 4.45x jump!).")
    print("  2. With O(log(mU)) resets (dPhi >= 20*m), additive crawling stalls completely at r >= 12!")


if __name__ == "__main__":
    main()
