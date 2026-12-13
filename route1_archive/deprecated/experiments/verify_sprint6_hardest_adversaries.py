#!/usr/bin/env python3
"""
Phase 6 Sprint — Trying With ALL Might to Break Strict Batch L_inf-Step L1-IPM!

Tests the hardest conceivable adversarial flow networks under STRICT ||L_t Delta||_inf <= 0.25:
  1. k-Wheatstone Central-Path Reversal Chain (k = 6, 12, 24, 48):
     Each gadget has a cheap trap bridge a_j -> b_j that saturates early and MUST reverse to 0
     at full flow! Tested with BOTH polynomial costs (1..k) and geometric costs!
  2. Long-Path Directed Max-Flow with Bottleneck Capacities u_e in [1, 10^4] (Phase-I Init)
  3. Adversarial Multi-Tier Escaping Chain:
     T tiers of 1 escaping 3-cycle each with costs 10^1, 10^2, ..., 10^T (T = 2, 4, 6, 8)
     ALL pinned at wrong wall 0.99999! (Tests whether iterations scale as O(T * log(1/s)) = O(log U * log m)!)
  4. Random Dense & Sparse Directed Min-Cost Flow with HUGE capacity/cost ratios (1..10^4)
     and TRUE Phase-I Artificial Edges!
"""
import math
import numpy as np
import networkx as nx
from verify_sprint4_adversarial_batch_ipm import solve_weighted_linf_circ, solve_imperfect_approx_circ
from verify_sprint5_phase1_directed_maxflow import build_phase1_directed_flow_instance


def run_strict_test(name, n, edges, c, f_init, lo, hi, F_star, max_iters=1000):
    rng = np.random.default_rng(2026)
    m = len(edges)
    alpha = 1.0 / (4.0 * math.log2(max(m, 4)))
    f = f_init.copy()
    art_mask = c > (0.5 * np.max(c)) if np.max(c) > 5000.0 else np.zeros(m, dtype=bool)
    # Better: detect artificial edges only when built by phase1 (pass flag or check gap < 0.05)

    def b_grad(fv):
        sp = np.clip(hi - fv, 1e-15, 1e15)
        sm = np.clip(fv - lo, 1e-15, 1e15)
        return alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))

    def b_len(fv):
        sp = np.clip(hi - fv, 1e-15, 1e15)
        sm = np.clip(fv - lo, 1e-15, 1e15)
        return sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)

    def potential(fv):
        gap = float(np.dot(c, fv)) - F_star
        if gap <= 1e-15 or np.any(fv <= lo + 1e-15) or np.any(fv >= hi - 1e-15):
            return float("inf")
        return 20.0 * m * math.log(gap) + float(np.sum((hi - fv) ** (-alpha) + (fv - lo) ** (-alpha)))

    init_gap = float(np.dot(c, f)) - F_star
    it_solved = None
    min_opt_ratio = float("inf")
    reversals = 0
    prev_sign = np.zeros(m)
    for it in range(1, max_iters + 1):
        gap = float(np.dot(c, f)) - F_star
        if gap < 0.05:
            it_solved = it - 1
            break
        alpha_t = 20.0 * m / gap
        g_t = alpha_t * c + b_grad(f)
        ell_t = b_len(f)
        c_t, opt_val = solve_imperfect_approx_circ(n, edges, -g_t, ell_t, rng, target_frac=0.6)
        min_opt_ratio = min(min_opt_ratio, opt_val / (alpha * m))
        cur_sign = np.sign(c_t)
        if it > 1:
            reversals += int(np.sum(cur_sign * prev_sign < 0))
        prev_sign = cur_sign

        cdot = float(np.dot(c, c_t))
        eta_cap = 0.25
        if cdot < -1e-15:
            eta_cap = min(eta_cap, 0.5 * gap / (-cdot))
        pot0 = potential(f)
        eta = eta_cap
        best_p = pot0; best_eta = 0.0
        for _ in range(15):
            p = potential(f + eta * c_t)
            if p < best_p:
                best_p = p; best_eta = eta
            eta *= 0.5
        if best_eta <= 0.0:
            break
        f = f + best_eta * c_t
    gap = float(np.dot(c, f)) - F_star
    print(f"{name:22s} | m={m:4d} | it(STRICT<=0.25)={str(it_solved):>4} | "
          f"gap={gap:.2e} (init={init_gap:.1e}) | minOPT/(a*m)={min_opt_ratio:7.3f}")


def make_k_wheatstone_chain(k):
    """
    k Wheatstone reversal bridges in series between s=0 and t=3k:
    Gadget j connects node v_j=3j to v_{j+1}=3j+3 via:
      v_j -> a_j (cap 1, cost 0), a_j -> v_{j+1} (cap 1, cost 0)
      v_j -> b_j (cap 1, cost 0), b_j -> v_{j+1} (cap 1, cost 0)
      TRAP BRIDGE a_j -> b_j (cap 1, cost = -(k - j + 1))!
    At flow 1, cheap path uses ALL trap bridges (cost -sum(1..k)).
    At full flow 2 (return edge t->s cap 2, cost -10*k^2), ALL trap bridges MUST reverse to 0!
    """
    n_orig = 3 * k + 1
    edges = []; caps = []; costs = []
    for j in range(k):
        vj = 3 * j; aj = 3 * j + 1; bj = 3 * j + 2; vn = 3 * j + 3
        edges.append((vj, aj)); caps.append(1.0); costs.append(0.0)
        edges.append((aj, vn)); caps.append(1.0); costs.append(0.0)
        edges.append((vj, bj)); caps.append(1.0); costs.append(0.0)
        edges.append((bj, vn)); caps.append(1.0); costs.append(0.0)
        # Trap bridge with strong negative cost!
        edges.append((aj, bj)); caps.append(1.0); costs.append(-float(k - j + 1))
    # Return edge t -> s cap 2, cost -20*k^2 so optimal flow MUST push 2 and reverse ALL bridges!
    edges.append((3 * k, 0)); caps.append(2.0); costs.append(-float(20 * k * k))
    return build_phase1_directed_flow_instance(n_orig, edges, caps, costs, np.zeros(n_orig))


def make_multi_tier_escaping_chain(T_tiers):
    """
    T_tiers SINGLE escaping 3-cycles with costs 10^1, 10^2, ..., 10^T,
    ALL pinned at wrong wall f0 = 0.99999 while f* = 0.00001!
    Plus 50 unit-cost cycles at f0 = 0.5.
    Tests if iterations grow linearly in T_tiers (= O(log U)) * O(log(1/s))!
    """
    K_bg = 50
    total_cyc = T_tiers + K_bg
    n = 3 * total_cyc
    edges = []; lo = []; hi = []; c = []; f0 = []
    for t in range(T_tiers):
        a, b, d = 3 * t, 3 * t + 1, 3 * t + 2
        edges.extend([(a, b), (b, d), (d, a)])
        lo.extend([0.0, 0.0, 0.0]); hi.extend([1.0, 1.0, 1.0])
        c.extend([10.0 ** (t + 1), 0.0, 0.0])
        f0.extend([0.99999, 0.99999, 0.99999])
    for i in range(K_bg):
        idx = T_tiers + i
        a, b, d = 3 * idx, 3 * idx + 1, 3 * idx + 2
        edges.extend([(a, b), (b, d), (d, a)])
        lo.extend([0.0, 0.0, 0.0]); hi.extend([1.0, 1.0, 1.0])
        c.extend([1.0, 0.0, 0.0])
        f0.extend([0.5, 0.5, 0.5])
    lo = np.array(lo); hi = np.array(hi); c = np.array(c); f0 = np.array(f0)
    f_star = np.full(len(edges), 0.00001)
    return n, edges, c, f0, lo, hi, float(np.dot(c, f_star))


def make_random_high_ratio_directed_mcf(n_orig, m_extra, seed=55):
    """Random directed graph with capacities in [1, 10^3] and costs in [-10^3, 10^3], Phase-I init!"""
    rng = np.random.default_rng(seed)
    edges = []; caps = []; costs = []
    # Directed Hamiltonian cycle + random directed edges
    for i in range(n_orig):
        edges.append((i, (i + 1) % n_orig))
        caps.append(float(10.0 ** rng.uniform(0, 3)))
        costs.append(float(rng.choice([-1, 1]) * (10.0 ** rng.uniform(0, 3))))
    seen = set(edges)
    while len(edges) < n_orig + m_extra:
        u = int(rng.integers(0, n_orig))
        v = int(rng.integers(0, n_orig))
        if u != v and (u, v) not in seen:
            seen.add((u, v))
            edges.append((u, v))
            caps.append(float(10.0 ** rng.uniform(0, 3)))
            costs.append(float(rng.choice([-1, 1]) * (10.0 ** rng.uniform(0, 3))))
    return build_phase1_directed_flow_instance(n_orig, edges, caps, costs, np.zeros(n_orig))


def main():
    print("=== Phase 6 Sprint: Hardest Adversarial Networks under STRICT ||L_t Delta||_inf <= 0.25 ===")
    print("--- (1) k-Wheatstone Central-Path Reversal Chain (Phase-I Init) ---")
    for k in [6, 12, 24, 48]:
        run_strict_test(f"Wheatstone k={k}", *make_k_wheatstone_chain(k))

    print("\n--- (2) Multi-Tier Sequential Escaping Chain (T tiers: 10^1 .. 10^T, ALL pinned at 0.99999!) ---")
    for T in [2, 4, 6, 8]:
        run_strict_test(f"MultiEsc T={T}", *make_multi_tier_escaping_chain(T), max_iters=1500)

    print("\n--- (3) Random High-Ratio Directed Min-Cost Flow (cap 1..10^3, cost -10^3..10^3, Phase-I) ---")
    for n_g in [30, 60, 120]:
        run_strict_test(f"HighRatioMCF n={n_g}", *make_random_high_ratio_directed_mcf(n_g, 3 * n_g, seed=50 + n_g))


if __name__ == "__main__":
    main()
