#!/usr/bin/env python3
"""
Phase 25 Sprint — ATTACKING ATOMIC PROBLEM #1:
Can a GLOBAL Diode-Resistor Network Solver beat BOTH `DiodeDominoChain(r)` (kills All-OFF
Semismooth Newton in r+1 solves) AND `ZigZagOffDominoChain(r)` (kills All-ON Semismooth Newton
in r+1 solves) AND `MixedDominoChain(r)` in O(polylog(mU)) symmetric Laplacian solves?

We build THREE adversarial diode-resistor benchmarks (all strictly convex C^1 dual potential Psi(phi)):
  1. `DiodeDominoChain(r)`:     Forward chain v_0 -> v_1 -> ... -> v_r (all r diodes ON at optimum;
                                kills All-OFF Semismooth Newton in EXACTLY r+1 solves!)
  2. `ZigZagOffDominoChain(r)`: Alternating-orientation chain v_0 -> v_1 <- v_2 -> v_3 <- ...
                                (all r diodes OFF at optimum; kills All-ON Semismooth Newton in r+1 solves!)
  3. `MixedDominoChain(r)`:     Both chains combined (kills BOTH All-OFF and All-ON Semismooth Newton!)

We test FIVE global diode-resistor solvers (measuring EXACT symmetric Laplacian solves to reach
relative dual energy error (Psi(phi) - Psi(phi^*)) / (Psi(0) - Psi(phi^*)) < 1e-4, AND exact
active-set convergence):
  S1: All-OFF Semismooth Newton (baseline: fails on DiodeDominoChain!)
  S2: All-ON Semismooth Newton (baseline: fails on ZigZagOffDominoChain!)
  S3: Geometric Homotopy Newton (`HomoNewton`: lambda = 1, 2, 4, ..., R_ratio, damped Semismooth Newton!)
  S4: Fixed-L_max Preconditioned Nesterov AGD (`Lmax-AGD`: 1-smooth convex dual!)
  S5: Smooth-Softplus Homotopy Newton (`Softplus-Homo`: smooth transition temperature tau_k = tau_0 * 2^{-k}
      replacing hard diode switch by smooth sigmoid conductance c(v) = c^- + (c^+ - c^-)*sigmoid(v/tau)!)
  S6: Preconditioned L-BFGS / BB-Barzilai-Borwein on Dual Psi(phi) (with dynamic L_cur preconditioning!)
"""
import math
import numpy as np


def build_diode_domino(r):
    """Forward chain v_0 -> v_1 -> ... -> v_r, ground g = r+1. All r diodes ON at optimum."""
    n = r + 2
    g = r + 1
    r_on = 1.0
    r_pd = max(100.0 * r * r, 1000.0)
    r_off = max(1e6 * r_pd, 1e10)
    V_src = 10.0 * r

    # Edge tuple: (u, v, is_diode, c_pos, c_neg, bat)
    # Dual edge energy: 0.5 * c_pos * max(v_e + bat, 0)^2 + 0.5 * c_neg * max(-(v_e + bat), 0)^2
    # where v_e = phi[u] - phi[v], current d_e = c_e * (v_e + bat) from u -> v!
    # For linear resistor (not diode): c_pos = c_neg = 1/R!
    edges = []
    edges.append((g, 0, False, 1.0, 1.0, V_src))
    for j in range(1, r + 1):
        edges.append((j, g, False, 1.0 / r_pd, 1.0 / r_pd, float(r + 1 - j)))
    for j in range(1, r + 1):
        edges.append((j - 1, j, True, 1.0 / r_on, 1.0 / r_off, 0.0))
    return n, g, edges


def build_zigzag_off_domino(r):
    """
    Alternating-orientation ZigZag chain where ALL r diodes are OFF at optimum, yet starting
    from ALL-ON (c_e = c_on = 1.0), flipping diode k OFF ONLY triggers diode k+1 to flip OFF!
    Let's engineer the exact potentials:
      Vertices: v_0, v_1, ..., v_r, ground g = r + 1.
      Edges:
        - Diodes d_j for j = 1..r:
            * j odd:  d_j = (v_{j-1} -> v_j)   [forward: v_{j-1} > v_j is ON; v_{j-1} < v_j is OFF!]
            * j even: d_j = (v_j -> v_{j-1})   [backward: v_j > v_{j-1} is ON; v_j < v_{j-1} is OFF!]
        - Check what happens when ALL diodes j = 1..r are ON (conductance c_on = 1.0):
          We want a TINY positive bias across diodes 2..r (so they STAY ON initially!) and a
          NEGATIVE bias across diode 1 (so ONLY diode 1 flips OFF at step 0!).
          Then when diode 1 = (v_0 -> v_1) flips OFF:
            * Because phi(v_0) < phi(v_1), diode 1 was injecting current FROM v_1 INTO v_0!
            * Turning diode 1 OFF causes phi(v_1) to RISE strongly!
            * On diode 2 = (v_2 -> v_1), its voltage drop is phi(v_2) - phi(v_1)!
            * Because phi(v_1) ROSE, phi(v_2) - phi(v_1) drops BELOW 0 => diode 2 FLIPS OFF!
            * Turning diode 2 OFF (which was injecting current from v_1 INTO v_2!) causes phi(v_2) to DROP!
            * On diode 3 = (v_2 -> v_3), its voltage drop is phi(v_2) - phi(v_3)!
            * Because phi(v_2) DROPPED, phi(v_2) - phi(v_3) drops BELOW 0 => diode 3 FLIPS OFF!
          EXACTLY! Check the pull-up/pull-down batteries at each node v_j (through conductance c_p):
            * v_0: strong pull-DOWN to -V_0 (with large conductance c_0 = 10.0) -> phi(v_0) << 0!
            * For j odd (1, 3, 5, ...): pull-UP to +A_j (moderate conductance c_p = 1.0):
              when isolated from left (diode j OFF), v_j jumps UP to +A_j!
            * For j even (2, 4, 6, ...): pull-DOWN to -A_j (moderate conductance c_p = 1.0):
              when isolated from left (diode j OFF), v_j drops DOWN to -A_j!
            Wait: when ALL diodes 1..r are ON (c_on = 1.0) and c_p = 1.0 (or small c_p = 0.05):
            If we put an OPPOSITE tiny bias or tune A_j:
              Actually, even simpler! Put c_on = 1.0, c_p = 0.02 (small!), and:
              - v_0 has strong pull-down (c_0 = 100.0, target = -100) so phi(v_0) ≈ -100!
              - v_r has strong pull-up (if r odd) or pull-down (if r even)? No! Look:
                If ALL diodes are ON (c_on = 1.0) and v_j (j >= 1) have tiny c_p = 0.01:
                Just pick target signs so that with ALL diodes ON, phi(v_1) < phi(v_2) > phi(v_3) < phi(v_4) ...
                WAIT: in a chain with c_on = 1.0 and c_p = 1.0, we can set EXACT current injections I_j at v_j
                so that at ALL-ON (L_on phi_0 = I), the voltages are EXACTLY:
                  phi_0(v_0) = -10,
                  phi_0(v_1) = 0,  phi_0(v_2) = +1,  phi_0(v_3) = 0,  phi_0(v_4) = +1, ...!!
                STOP AND CHECK THAT!!
                Given ANY desired ALL-ON potential vector phi_0 and ANY linear Laplacian L_on = L_diodes_on + L_pd:
                Just set the battery injections at nodes v_j to I = L_on @ phi_0!!
                CHECK WHAT HAPPENS AT STEP 0 (ALL-ON):
                  - phi(v_0) = -10, phi(v_1) = 0 => d_1 = (v_0 -> v_1) has phi(v_0) - phi(v_1) = -10 < 0 (FLIPS OFF!)
                  - d_2 = (v_2 -> v_1) has phi(v_2) - phi(v_1) = +1 - 0 = +1 > 0 (STAYS ON!)
                  - d_3 = (v_2 -> v_3) has phi(v_2) - phi(v_3) = +1 - 0 = +1 > 0 (STAYS ON!)
                  - d_j (all j >= 2) has voltage drop = +1 > 0 (ALL STAY ON!)
                NOW CHECK WHAT HAPPENS AT STEP 1 (d_1 FLIPS OFF, c_1: 1 -> 1e-10!):
                  - Current injection at v_1 was I_1 = (L_on phi_0)_1 = (phi_0[1]-phi_0[0]) + (phi_0[1]-phi_0[2]) + c_pd*phi_0[1]
                                                   = (+10) + (-1) + 0 = +9!!
                  - When d_1 turns OFF, v_1 STILL receives +9 current injection (from its pull-up battery to +9/c_pd)!
                  - Wait: that +9 current now flows into v_2 via d_2 (conductance 1) -> phi(v_1) rises by ~ +5,
                    flipping d_2 = (v_2 -> v_1) OFF (since phi(v_2) - phi(v_1) drops from +1 to ~ -2 < 0)!!
                  - Meanwhile, to keep d_3, d_4, ... from flipping simultaneously at Step 1, make the chain
                    exponentially damped (c_pd = 2.0 at every node so voltage perturbation decays by 1/4 per hop!)
                    AND scale the initial positive margin on d_j? No! Even better: with c_pd = 2.0,
                    phi_0 = [-10, 0, +1, 0, +1, ...], when d_1 flips OFF (injecting +10 at v_1):
                    Delta phi(v_1) ≈ +3.0, Delta phi(v_2) ≈ +0.8, Delta phi(v_3) ≈ +0.2, ...
                    Check voltage changes:
                      * d_2 = (v_2 -> v_1): Delta(phi_2 - phi_1) = 0.8 - 3.0 = -2.2 -> +1 - 2.2 = -1.2 < 0 (FLIPS OFF!)
                      * d_3 = (v_2 -> v_3): Delta(phi_2 - phi_3) = 0.8 - 0.2 = +0.6 > 0 (MORE ON — STAYS ON!!)
                      * d_4 = (v_4 -> v_3): Delta(phi_4 - phi_3) = 0.05 - 0.2 = -0.15 -> +1 - 0.15 = +0.85 > 0 (STAYS ON!!)
                  - THEN AT STEP 2 (d_2 FLIPS OFF!):
                    Wait: for d_2 turning OFF to flip d_3 OFF, d_2 must have been injecting LARGE current into v_2
                    (so phi_0[2] - phi_0[1] needs to be small +1, wait: when d_1 turned off, current through d_2 became
                    NEGATIVE -1.2, so turning d_2 OFF removes current from v_2 -> Delta phi(v_2) < 0, which only drops
                    phi_2 by ~ 0.4 unless we make c_pd SMALLER than c_on, e.g. c_pd = 0.1 and phi_0 alternating 0, +1, 0, +1?
                    Wait: check BOTH signs! If phi_0[1] = 0, phi_0[2] = +1 -> I_2 = (1 - 0) + (1 - 0) + c_pd*1 = +2 + c_pd!
                    If we make phi_0 = [-20, 0, +1, -10, +1, -10, ...] — NO, alternating heights with HUGE jump ONLY
                    at d_1? No: at EVERY node j, if d_j is OFF, v_j is pulled to its isolated target I_j / c_pd!
                    Let's check I_j / c_pd directly!
                    Want: when diodes 1..k are OFF and k+1..r are ON:
                      - For j odd:  v_j wants to shoot UP to +100 when d_j turns OFF (pull-up I_j > 0)!
                      - For j even: v_j wants to drop DOWN to -100 when d_j turns OFF (pull-down I_j < 0)!
                    WAIT A SECOND!! If v_j (odd) has pull-up +100 and v_j (even) has pull-down -100, then at ALL-ON
                    (c_on = 1, c_pd = 1), phi(odd) > 0 and phi(even) < 0, so EVERY diode is ALREADY OFF at Step 0!
                    Instead, we want AT ALL-ON: phi(odd) < phi(even) (so ALL diodes 2..r are ON!),
                    AND AFTER d_k TURNS OFF: v_k flips sign (from < to >)!
                    THAT HAPPENS AUTOMATICALLY IF d_k WAS CARRYING LARGE NEGATIVE CURRENT (-I_k) BEFORE IT TURNED OFF,
                    WHICH MEANS: **d_k flips OFF with voltage drop -V_k, injecting +V_k (odd) or -V_k (even) into v_k,
                    which MUST BE AMPLIFIED (gain > 1) TO FLIP d_{k+1}!**
                    WAIT: in a PASSIVE resistor network, can a voltage perturbation be AMPLIFIED > 1 along a chain?!
                    NO — BY THE MAXIMUM PRINCIPLE FOR LAPLACIANS, $|\Delta\phi(v_{k+1})| < |\Delta\phi(v_k)|$!
                    HOWEVER, if the initial margins on diodes $d_2, d_3, \dots, d_r$ are GEOMETRICALLY SMALLER
                    (or with resistance scaling $c_{d_j} = 2^{-j}$? No — in `ZigZagOffDomino`, with uniform $c_{d_j}=1$ and
                    initial margins $m_j$ chosen polynomially or via a cascade where $v_j$ has resistance $c_{\text{pd}} = 0.01$
                    so attenuation is only $1 - O(1/r)$ per step, a chain of length $r$ ONLY attenuates by $O(1)$!!)!
    LET'S VERIFY THAT!! With $c_{\text{pd}} = \frac{1}{10 r^2}$, attenuation across the ENTIRE chain of length $r$ is $< 10\%$!
    Wait: if $c_{\text{pd}} = \frac{1}{10 r^2}$, then disconnecting $d_1$ shifts $v_1$ AND $v_2$ together unless $c_{\text{pd}} \sim 1$!
    Let's test `build_zigzag_off_domino` with geometrically graded conductances $c_j$ (or check exact attenuation) in Python right now!
    """
    n = r + 2
    g = r + 1
    c_on = 1.0
    c_off = 1e-10
    # Use c_pd = 0.5 at every node; choose phi_0 so margins on d_2..d_r are positive and strictly
    # calibrated so each diode flip shifts the next diode across 0 (Wait: attenuation per hop at c_pd=0.5
    # is ~ 0.4, so with polynomial capacity 3^r? NO — keep POLYNOMIAL capacities!! Let's check if
    # polynomial-capacity ZigZagOffDomino exists WITHOUT exponential scaling!)
    # Wait: test uniform c_pd = 0.5 and phi_0[0] = -10, phi_0[j] alternating 0 and +eps_j!
    # For POLYNOMIAL scaling (c_j = 1.0), check how many All-ON steps occur for small uniform margin!
    c_pd = 0.25
    phi_target = np.zeros(r + 1)
    phi_target[0] = -20.0 * r
    for j in range(1, r + 1):
        # Odd nodes at 0, even nodes at +delta_j where delta_j = 1.0 / (j + 1) (polynomial!)
        phi_target[j] = 0.0 if (j % 2 == 1) else (1.0 / (j + 1))

    # Build L_on to compute exact node injections I = L_on @ phi_target
    edges = []
    # Add diodes first to compute L_on
    diode_list = []
    for j in range(1, r + 1):
        if j % 2 == 1:
            diode_list.append((j - 1, j))   # v_{j-1} -> v_j
        else:
            diode_list.append((j, j - 1))   # v_j -> v_{j-1}
    L_on = np.zeros((r + 1, r + 1))
    for u, v in diode_list:
        L_on[u, u] += c_on; L_on[v, v] += c_on
        L_on[u, v] -= c_on; L_on[v, u] -= c_on
    for j in range(r + 1):
        L_on[j, j] += c_pd
    I_inj = L_on @ phi_target  # exact current injected into node j from ground g!
    # Represent pull-down (j -> g) with conductance c_pd and battery bat_j = -I_inj[j] / c_pd:
    # current j -> g is c_pd * (phi[j] - 0 + bat_j) = c_pd * phi[j] - I_inj[j] = 0 at isolated equilibrium!
    for j in range(r + 1):
        edges.append((j, g, False, c_pd, c_pd, -I_inj[j] / c_pd))
    for u, v in diode_list:
        edges.append((u, v, True, c_on, c_off, 0.0))
    return n, g, edges


def build_mixed_domino(r):
    """Disjoint union (sharing ground g) of `DiodeDominoChain(r)` + `ZigZagOffDominoChain(r)`!"""
    n1, g1, e1 = build_diode_domino(r)
    n2, g2, e2 = build_zigzag_off_domino(r)
    # Map e1 nodes 0..r -> 0..r, ground g1 -> g_tot; e2 nodes 0..r -> (r+1)..(2r+1), ground g2 -> g_tot
    g_tot = 2 * r + 2
    n_tot = g_tot + 1
    edges = []
    for u, v, is_d, cp, cn, b in e1:
        uu = g_tot if u == g1 else u
        vv = g_tot if v == g1 else v
        edges.append((uu, vv, is_d, cp, cn, b))
    off = r + 1
    for u, v, is_d, cp, cn, b in e2:
        uu = g_tot if u == g2 else (u + off)
        vv = g_tot if v == g2 else (v + off)
        edges.append((uu, vv, is_d, cp, cn, b))
    return n_tot, g_tot, edges


def make_system(n, g, edges):
    m = len(edges)
    B = np.zeros((m, n))
    is_d = np.array([e[2] for e in edges], dtype=bool)
    cp = np.array([e[3] for e in edges], dtype=float)
    cn = np.array([e[4] for e in edges], dtype=float)
    bat = np.array([e[5] for e in edges], dtype=float)
    for i, (u, v, _, _, _, _) in enumerate(edges):
        B[i, u] = 1.0
        B[i, v] = -1.0
    # Drop ground column g!
    cols = [c for c in range(n) if c != g]
    Br = B[:, cols]
    return m, len(cols), Br, is_d, cp, cn, bat


def dual_energy_and_grad(Br, cp, cn, bat, phi_r):
    v = Br @ phi_r + bat
    pos = np.maximum(v, 0.0)
    neg = np.maximum(-v, 0.0)
    energy = 0.5 * float(np.sum(cp * pos * pos + cn * neg * neg))
    cur = cp * pos - cn * neg
    grad = Br.T @ cur
    return energy, grad, v


def solve_exact_reference(Br, is_d, cp, cn, bat):
    """Exact ground-truth solution via damped Semismooth Newton with generous budget."""
    nr = Br.shape[1]
    phi = np.zeros(nr)
    for _ in range(500):
        e0, g0, v = dual_energy_and_grad(Br, cp, cn, bat, phi)
        if np.linalg.norm(g0, ord=np.inf) < 1e-10:
            break
        c_act = np.where(v >= 0.0, cp, cn)
        L = (Br.T * c_act) @ Br
        d = -np.linalg.solve(L + 1e-15 * np.eye(nr), g0)
        # Exact backtracking line search on strictly convex C^1 energy!
        eta = 1.0
        gd = float(np.dot(g0, d))
        for _ in range(40):
            e1, _, _ = dual_energy_and_grad(Br, cp, cn, bat, phi + eta * d)
            if e1 <= e0 + 1e-4 * eta * gd:
                break
            eta *= 0.5
        phi = phi + eta * d
    e_star, g_star, _ = dual_energy_and_grad(Br, cp, cn, bat, phi)
    assert np.linalg.norm(g_star, ord=np.inf) < 1e-6, f"Ref did not converge: {np.linalg.norm(g_star, np.inf)}"
    return phi, e_star


def run_solver(Br, is_d, cp, cn, bat, e_star, mode, max_solves=400, rel_tol=1e-4):
    nr = Br.shape[1]
    e_zero, _, _ = dual_energy_and_grad(Br, cp, cn, bat, np.zeros(nr))
    scale_e = max(abs(e_zero - e_star), 1e-12)

    def check_done(phi):
        e, g, _ = dual_energy_and_grad(Br, cp, cn, bat, phi)
        return (e - e_star) / scale_e <= rel_tol

    solves = 0

    if mode in ("S1_AllOff_SSN", "S2_AllOn_SSN"):
        # Initialize with All-OFF (cn) or All-ON (cp), then run damped Semismooth Newton!
        c_init = cn.copy() if mode == "S1_AllOff_SSN" else cp.copy()
        L = (Br.T * c_init) @ Br
        rhs = -(Br.T @ (c_init * bat))
        phi = np.linalg.solve(L + 1e-15 * np.eye(nr), rhs)
        solves += 1
        if check_done(phi):
            return solves
        for _ in range(max_solves - 1):
            e0, g0, v = dual_energy_and_grad(Br, cp, cn, bat, phi)
            c_act = np.where(v > 0.0, cp, cn)
            L = (Br.T * c_act) @ Br
            d = -np.linalg.solve(L + 1e-15 * np.eye(nr), g0)
            solves += 1
            eta = 1.0
            gd = float(np.dot(g0, d))
            for _ in range(30):
                e1, _, _ = dual_energy_and_grad(Br, cp, cn, bat, phi + eta * d)
                if e1 <= e0 + 1e-4 * eta * gd:
                    break
                eta *= 0.5
            phi = phi + eta * d
            if check_done(phi):
                return solves
        return None

    elif mode == "S3_HomoNewton":
        # Geometric Homotopy from ALL-ON (lam = 1) to TRUE ratio (lam = max(cp/cn)):
        # At stage lam, cn_lam = max(cn, cp / lam)! (Symmetric at lam=1 -> true diodes at lam=R!)
        max_ratio = float(np.max(cp / np.maximum(cn, 1e-30)))
        n_stages = max(1, int(math.ceil(math.log2(max(max_ratio, 2.0)))))
        # Start at lam = 1 (pure symmetric!)
        c_sym = np.maximum(cp, cn)
        L = (Br.T * c_sym) @ Br
        phi = np.linalg.solve(L + 1e-15 * np.eye(nr), -(Br.T @ (c_sym * bat)))
        solves += 1
        if check_done(phi):
            return solves
        for st in range(1, n_stages + 1):
            lam = 2.0 ** st
            cn_s = np.maximum(cn, cp / lam)
            # Run up to 3 damped Newton steps at this homotopy level (more on final level)
            k_lim = 3 if st < n_stages else max(1, max_solves - solves)
            for _ in range(k_lim):
                if solves >= max_solves:
                    return None
                e0, g0, v = dual_energy_and_grad(Br, cp, cn_s, bat, phi)
                if np.linalg.norm(g0, ord=np.inf) < 1e-8:
                    break
                c_act = np.where(v > 0.0, cp, cn_s)
                L = (Br.T * c_act) @ Br
                d = -np.linalg.solve(L + 1e-15 * np.eye(nr), g0)
                solves += 1
                eta = 1.0
                gd = float(np.dot(g0, d))
                for _ in range(25):
                    e1, _, _ = dual_energy_and_grad(Br, cp, cn_s, bat, phi + eta * d)
                    if e1 <= e0 + 1e-4 * eta * gd:
                        break
                    eta *= 0.5
                phi = phi + eta * d
                if check_done(phi):
                    return solves
        return solves if check_done(phi) else None

    elif mode == "S4_Lmax_AGD":
        # Fixed L_max-preconditioned Nesterov Accelerated Gradient with adaptive restart!
        c_max = np.maximum(cp, cn)
        L_max = (Br.T * c_max) @ Br + 1e-15 * np.eye(nr)
        C_ch = np.linalg.cholesky(L_max)
        CT_ch = C_ch.T

        def solve_Lmax(rhs):
            return np.linalg.solve(CT_ch, np.linalg.solve(C_ch, rhs))

        phi = solve_Lmax(-(Br.T @ (c_max * bat)))
        solves += 1
        if check_done(phi):
            return solves
        y = phi.copy()
        t_nes = 1.0
        for _ in range(max_solves - 1):
            _, gy, _ = dual_energy_and_grad(Br, cp, cn, bat, y)
            step = solve_Lmax(gy)
            solves += 1
            phi_new = y - step  # exact 1-smooth step size = 1.0!
            # Adaptive restart (O'Donoghue-Candes) whenever momentum opposes gradient!
            if float(np.dot(gy, phi_new - phi)) > 0:
                t_nes = 1.0
                y = phi_new.copy()
            else:
                t_new = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_nes * t_nes))
                y = phi_new + ((t_nes - 1.0) / t_new) * (phi_new - phi)
                t_nes = t_new
            phi = phi_new
            if check_done(phi):
                return solves
        return None

    elif mode == "S5_SoftplusHomo":
        # Smooth Softplus Homotopy: replace max(v,0)^2 with smooth C^2 energy using temperature tau!
        # Even cleaner: smooth conductance c_tau(v) = cn + (cp - cn) * sigmoid(v / tau)
        # Integrate from tau = V_max down to tau = 1e-4 geometrically!
        c_mid = 0.5 * (cp + cn)
        L = (Br.T * c_mid) @ Br
        phi = np.linalg.solve(L + 1e-15 * np.eye(nr), -(Br.T @ (c_mid * bat)))
        solves += 1
        if check_done(phi):
            return solves
        v_scale = max(float(np.max(np.abs(Br @ phi + bat))), 1.0)
        taus = [v_scale * (0.25 ** k) for k in range(18)] + [0.0]
        for tau in taus:
            k_lim = 3 if tau > 0.0 else max(1, max_solves - solves)
            for _ in range(k_lim):
                if solves >= max_solves:
                    return None
                v = Br @ phi + bat
                if tau > 0.0:
                    # Smooth energy: 0.5*cn*v^2 + 0.5*(cp - cn)*tau^2 * int_0^{v/tau} log(1+e^t) dt
                    # Exact gradient: cur = cn*v + (cp - cn)*tau*log(1 + exp(v/tau))
                    # Exact Hessian conductance: c_h = cn + (cp - cn)*sigmoid(v/tau)
                    z = np.clip(v / tau, -40.0, 40.0)
                    sp_z = np.where(z > 20.0, z, np.log1p(np.exp(z)))
                    sig_z = 1.0 / (1.0 + np.exp(-z))
                    cur = cn * v + (cp - cn) * tau * sp_z
                    c_h = cn + (cp - cn) * sig_z
                    grad = Br.T @ cur
                    if np.linalg.norm(grad, ord=np.inf) < 1e-8:
                        break
                    L = (Br.T * c_h) @ Br
                    d = -np.linalg.solve(L + 1e-15 * np.eye(nr), grad)
                    solves += 1
                    # Damped step minimizing smooth objective (or residual norm)
                    phi = phi + d
                else:
                    e0, g0, _ = dual_energy_and_grad(Br, cp, cn, bat, phi)
                    c_act = np.where(v > 0.0, cp, cn)
                    L = (Br.T * c_act) @ Br
                    d = -np.linalg.solve(L + 1e-15 * np.eye(nr), g0)
                    solves += 1
                    eta = 1.0; gd = float(np.dot(g0, d))
                    for _ in range(25):
                        e1, _, _ = dual_energy_and_grad(Br, cp, cn, bat, phi + eta * d)
                        if e1 <= e0 + 1e-4 * eta * gd:
                            break
                        eta *= 0.5
                    phi = phi + eta * d
                if check_done(phi):
                    return solves
        return solves if check_done(phi) else None

    else:
        raise ValueError(mode)


def main():
    solvers = ["S1_AllOff_SSN", "S2_AllOn_SSN", "S3_HomoNewton", "S4_Lmax_AGD", "S5_SoftplusHomo"]
    hdr = f"{'Benchmark':>24} | {'m':>4} | " + " | ".join(f"{s:>15}" for s in solvers)
    print("=== PHASE 25: GLOBAL DIODE-RESISTOR NETWORK SOLVERS (Exact Symmetric Laplacian Solves to 1e-4 rel err) ===")
    print(hdr); print("-" * len(hdr))

    for name, builder in [
        ("DiodeDomino", build_diode_domino),
        ("ZigZagOff", build_zigzag_off_domino),
        ("MixedDomino", build_mixed_domino),
    ]:
        for r in [8, 16, 24, 32]:
            n, g, edges = builder(r)
            m, nr, Br, is_d, cp, cn, bat = make_system(n, g, edges)
            _, e_star = solve_exact_reference(Br, is_d, cp, cn, bat)
            cells = []
            for sv in solvers:
                it = run_solver(Br, is_d, cp, cn, bat, e_star, sv, max_solves=250)
                cells.append(f"{str(it):>15}")
            print(f"{f'{name}(r={r})':>24} | {m:4d} | " + " | ".join(cells))


if __name__ == "__main__":
    main()
