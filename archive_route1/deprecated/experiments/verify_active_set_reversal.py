"""
Experiment 1B: Adversarial Red-Team Test for L1-IPM Length Monotonicity.
Can we force L1-IPM edge lengths ell_e to INCREASE by >10x and then DECREASE by >10x
(refuting any conjecture that L1-IPM is purely decremental)?

Gadget:
- Two competing s-t paths sharing a trap edge e_trap:
  - Early greedy min-ratio cycle (short, 2 edges) pushes e_trap toward capacity (f -> 1, ell -> large).
  - Later, when c^T f - F* drops and a longer cheaper path dominates, e_trap must UN-SATURATE
    (f moves back toward 0.5, ell DECREASES dramatically!).
"""

import math
import numpy as np
from verify_constructions_and_barriers import solve_exact_min_ratio_cycle_bruteforce


def main():
    print("=" * 72)
    print("EXPERIMENT 1B: Red-Team Active-Set Reversal (Forcing Length Decreases)")
    print("=" * 72)

    # Construct a circulation graph with a short trap cycle vs a long true-optimal cycle
    # that share edge 0 in OPPOSITE directions!
    # Edge 0: (0 -> 1), shared edge.
    # Trap cycle C_trap (length 2): 0 -> 1 (edge 0, +1) and 1 -> 0 (edge 1, +1).
    #   Cost of C_trap = -1.0 (looks immediately attractive because it's only 2 edges: ratio = -1/2 = -0.5!).
    # Optimal cycle C_opt (length L_long = 16): 1 -> 0 (edge 0, -1!) and path 0 -> 2 -> 3 -> ... -> 16 -> 1.
    #   Total cost of C_opt = -5.0 (MUCH better total cost than C_trap, so f* saturates C_opt and sends edge 0 to 0!),
    #   BUT its initial ratio is -5 / 16 = -0.3125, which is WORSE than C_trap's ratio -1 / 2 = -0.5!
    # Prediction:
    #   Initially, L1-IPM picks C_trap (ratio -0.5 > -0.3125), pushing edge 0 UP toward u=1 (ell_0 INCREASES!).
    #   Later, once C_trap saturates edge 1 (or cost gap shrinks), C_opt takes over and pushes edge 0 DOWN
    #   from ~0.95 back through 0.5 toward 0 (ell_0 DECREASES drastically, then increases again near 0!).
    L_long = 40
    n = L_long + 1  # nodes 0..L_long
    edges = [
        (0, 1),  # edge 0: shared edge
        (1, 0),  # edge 1: short trap return (forms 2-cycle with edge 0)
    ]
    # Long path 0 -> 2 -> 3 -> ... -> L_long -> 1 (L_long edges, forms (L_long+1)-cycle with reverse of edge 0)
    edges.append((0, 2))
    for i in range(2, L_long):
        edges.append((i, i + 1))
    edges.append((L_long, 1))
    m = len(edges)

    c = np.zeros(m)
    c[0] = -1.5
    c[1] = -1.5  # C_trap cost = -3.0, initial L1-len ~ 8 => ratio ~ -0.375
    # C_opt traverses edge 0 BACKWARD (+1.5) and long path FORWARD (-6.5 total) => C_opt cost = -5.0!
    # Initial L1-len of C_opt = (L_long + 1) * 4 = 164 => ratio ~ -5/164 = -0.030 (12x smaller than C_trap!)
    long_edge_cost = -6.5 / L_long
    for idx in range(2, m):
        c[idx] = long_edge_cost

    # Capacities: l = 0, u = 1 on all edges, EXCEPT make edge 1 have capacity u_1 = 0.99? No, u = 1 everywhere!
    # Start at f0 = 0.5 on all edges (strictly interior).
    # Wait: let's check optimal flow f* in [0,1]^m with B^T f* = B^T f0:
    # We can add alpha_1 * C_trap + alpha_2 * C_opt to f0 = 0.5:
    #   f[0] = 0.5 + alpha_1 - alpha_2 in [0, 1]
    #   f[1] = 0.5 + alpha_1 in [0, 1] => alpha_1 in [-0.5, 0.5]
    #   f[2..] = 0.5 + alpha_2 in [0, 1] => alpha_2 in [-0.5, 0.5]
    # Objective change: -1.0 * alpha_1 - 5.0 * alpha_2.
    # Maximized at alpha_1 = +0.5, alpha_2 = +0.5 => f*[0] = 0.5, f*[1] = 1.0, f*[2..] = 1.0!
    # WAIT: make edge 0 have f0[0] = 0.5, and at f*: f*[0] = 0.5 (UNSATURATED!), while initially C_trap pushes f[0] -> 0.98!
    # Even better: make C_trap push f[0] up to ~0.95 (ell_0 spikes!), then C_opt pulls f[0] ALL THE WAY BACK to 0.5 (ell_0 drops by >10x!).
    l_cap = np.zeros(m)
    u_cap = np.ones(m)
    # Give edge 1 higher capacity so C_trap can push f[0] VERY close to 1 before edge 1 saturates!
    u_cap[1] = 2.0
    f0 = np.full(m, 0.5)
    # Optimal flow with u_cap[1] = 2.0:
    # alpha_1 in [-0.5, 1.5], alpha_2 in [-0.5, 0.5], alpha_1 - alpha_2 in [-0.5, 0.5]
    # Max -alpha_1 - 5*alpha_2 => alpha_2 = 0.5, alpha_1 = 1.0 => f*[0] = 1.0, f*[1] = 1.5, f*[2..] = 1.0!
    # Oops, if alpha_1 can be 1.0 then f*[0] = 1.0. To force f*[0] = 0.5 while f[0] first spikes to ~0.95:
    # Keep u_cap[1] = 1.0 (so alpha_1 <= 0.5) AND start f0[1] = 0.1? No, just start f0[1] = 0.5, u_cap[1] = 1.0,
    # and give edge 0 slightly smaller capacity u_cap[0] = 0.95 (so edge 0 saturates BEFORE edge 1 during trap phase!).
    u_cap[1] = 1.0
    u_cap[0] = 0.92
    # Wait: with u_cap[0] = 0.92, alpha_1 - alpha_2 <= 0.42, so at optimal alpha_2 = 0.5, alpha_1 = 0.5 => f*[0] = 0.5!
    # During early phase (alpha_2 = 0), C_trap pushes f[0] from 0.5 -> 0.91 (slack drops from 0.42 to 0.01 => ell_0 spikes 40x!),
    # then C_opt activates and pulls f[0] BACK from 0.91 -> 0.5 (ell_0 DROPS 40x!!)!
    f_star = f0.copy()
    f_star[1] = 1.0
    f_star[2:] = 1.0
    f_star[0] = 0.5
    F_star = float(c @ f_star)

    U = 100.0
    alpha = 1.0 / (50.0 * math.log(m * U))
    f = f0.copy()

    def grad_and_len(fv):
        sp = u_cap - fv
        sm = fv - l_cap
        gap = float(c @ fv) - F_star
        g = (20.0 * m / gap) * c + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))
        ell = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        return g, ell

    ell0_init = grad_and_len(f)[1][0]
    ell0_max = ell0_init
    ell0_after_max_min = float("inf")
    f0_max = f[0]
    f0_after_max_min = 1.0
    num_inc_0 = 0
    num_dec_0 = 0
    ref0 = ell0_init

    for it in range(800):
        gap = float(c @ f) - F_star
        if gap < 1e-4:
            break
        g, ell = grad_and_len(f)
        cyc, ratio = solve_exact_min_ratio_cycle_bruteforce(n, edges, g, ell)
        if cyc is None or ratio >= -1e-12:
            break
        norm_L = float(np.sum(ell * np.abs(cyc)))
        eta = min(0.25, 0.5 * gap / max(1e-12, abs(float(c @ cyc)) / norm_L))
        delta = (eta / norm_L) * cyc
        while float(c @ (f + delta)) <= F_star + 1e-12:
            delta *= 0.5
        f = f + delta

        ell_now = grad_and_len(f)[1][0]
        if ell_now > ell0_max:
            ell0_max = ell_now
            f0_max = f[0]
            ell0_after_max_min = ell_now
            f0_after_max_min = f[0]
        else:
            if ell_now < ell0_after_max_min:
                ell0_after_max_min = ell_now
                f0_after_max_min = f[0]

        if ell_now >= 1.5 * ref0:
            num_inc_0 += 1
            ref0 = ell_now
        elif ell_now <= ref0 / 1.5:
            num_dec_0 += 1
            ref0 = ell_now

    print(f"Final gap c^T(f - f*) = {float(c @ f) - F_star:.6e}")
    print(f"Shared edge e_0 trajectory:")
    print(f"  Initial:  f[0]={f0[0]:.4f}, ell[0]={ell0_init:.2f}")
    print(f"  Peak:     f[0]={f0_max:.4f}, ell[0]={ell0_max:.2f}  (INCREASED by {ell0_max/ell0_init:.2f}x!)")
    print(f"  Reversal: f[0]={f0_after_max_min:.4f}, ell[0]={ell0_after_max_min:.2f}  (DECREASED by {ell0_max/ell0_after_max_min:.2f}x!)")
    print(f"  Factor-1.5 updates on e_0 alone: {num_inc_0} increases, {num_dec_0} DECREASES")


if __name__ == "__main__":
    main()
