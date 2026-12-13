"""
Probe 1B: Hostile Red-Team of Dual q-Laplacian Damped Newton (p = ceil(log2 m), q = p/(p-1)).

Specifically tests the R >> p regime and adversarial sign-flip / diode-domino /
capacitated-RC-ladder / BCLL18 / AKPS19 stress graphs to determine whether
Dual q-Laplacian Damped Newton scales as O(polylog m) OR hits an Omega(m^c) wall!
"""

import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from probe1_dual_qlaplacian import (
    exact_max_flow,
    build_incidence,
    dual_objective_grad_hess,
    solve_laplacian_fixed_s,
    best_level_set_cut,
)


def build_compact_rc_ladder(R):
    """
    Compact R-rung RC ladder with m = O(R) so we can push R = 16 -> 32 -> 64 -> 128 -> 256 >> p!
    Each rung r = 0..R-1:
      - series link hub_r -> mid_r -> hub_{r+1} of length 2 and capacity (R - r)??
        Wait: for electrical voltage decay (R_series / R_shunt = 2), we want effective
        conductance of series link = 1/2 of shunt!
        In our Dual q-Laplacian, initial Hessian weight at z=0 is proportional to cap / delta.
        So to get true voltage decay alpha = 0.27^r at initial solve (and at p=2),
        we need series link of length L_ser = 2 * cap_ser (cap = cap_ser), OR
        even simpler: ALL edges unit capacity? No, if series link has 2 edges of cap 1/2?
        Use integer capacities: shunt has capacity C_shunt = 2, series has 4 edges in series of cap 2*(R-r)?
        No! If series has L edges in series of cap C, its conductance is C/L.
        To have conductance(series) = 0.5 * conductance(shunt) with C_shunt = 1, C_series = R - r:
        Wait: just put a single series edge of cap (R-r) and make the SHUNT have cap 1?
        Then C_series >> C_shunt, so voltage does NOT decay!
        To make voltage decay while keeping total cap = R-r: we MUST subdivide the series edge
        into L = 2*(R-r) edges in series (each of cap R-r) -> then conductance = (R-r) / (2*(R-r)) = 0.5,
        while shunt has length 1, cap 1 (conductance = 1.0)!
        Total edges = sum_{r=0}^{R-1} 2*(R-r) + R = R^2 + 2R (only R^2 instead of R^3!).
        So R=64 has only m ~ 4200 edges, and R=128 has m ~ 16600 edges!
    """
    edges = []
    s = 0
    t = 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R

    edges.append((s, hubs[0], float(R + 1)))
    for r in range(R):
        edges.append((hubs[r], t, 1.0))  # legal forward shunt of cap 1, len 1
        if r + 1 < R:
            W = float(R - r)
            L = 2 * (R - r)  # conductance = W / L = 0.5
            prev = hubs[r]
            for _ in range(L - 1):
                v = next_v
                next_v += 1
                edges.append((prev, v, W))
                prev = v
            edges.append((prev, hubs[r + 1], W))
    edges.append((hubs[-1], t, 1.0))
    return next_v, edges, s, t


def build_unit_exp_decay_ladder(R):
    """
    Even sharper voltage decay: series conductance = 1/4, shunt conductance = 4!
    Voltage decays by ~ (1/17)^r per rung!
    Each rung r: shunt cap 4 (len 1), series cap 4*(R-r) of length 16? No, to keep m small,
    just let shunt have cap 1, length 1, and series have cap (R-r), length 4*(R-r) -> g_ser = 0.25, g_shunt = 1 -> decay 0.17^r!
    """
    edges = []
    s = 0
    t = 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R

    edges.append((s, hubs[0], float(R + 1)))
    for r in range(R):
        edges.append((hubs[r], t, 1.0))
        if r + 1 < R:
            W = float(R - r)
            L = 4 * (R - r)  # g_ser = 0.25
            prev = hubs[r]
            for _ in range(L - 1):
                v = next_v
                next_v += 1
                edges.append((prev, v, W))
                prev = v
            edges.append((prev, hubs[r + 1], W))
    edges.append((hubs[-1], t, 1.0))
    return next_v, edges, s, t


def build_diode_domino_flow(R):
    """
    Directed Diode Domino adversary (inspired by Route 1 Module 35):
    A chain of R stages where naive undirected voltage pushes flow BACKWARD through
    high-capacity reverse edges, forcing sequential diode turn-offs along the chain!
    """
    edges = []
    s = 0
    t = 1
    # Chain of nodes v_0 .. v_R with s -> v_0 (cap R), v_R -> t (cap R)
    # Plus strong BACKWARD trap edges (v_{i+1} -> v_i, cap 100) and
    # zig-zag forward bypasses!
    next_v = 2
    v = [next_v + i for i in range(R + 1)]
    next_v += R + 1
    edges.append((s, v[0], float(R)))
    edges.append((v[R], t, float(R)))
    for i in range(R):
        # Forward path of length 3, cap R
        a = next_v
        b = next_v + 1
        next_v += 2
        edges.append((v[i], a, float(R)))
        edges.append((a, b, float(R)))
        edges.append((b, v[i + 1], float(R)))
        # High-capacity REVERSE diode edge v_{i+1} -> v_i (illegal to push s->t!)
        edges.append((v[i + 1], v[i], float(100 * R)))
        # Shunt from v_i to t of cap 1 and from s to v_{i+1} of cap 1
        if i > 0:
            edges.append((s, v[i], 1.0))
        if i < R:
            edges.append((v[i], t, 1.0))
    return next_v, edges, s, t


def build_bcll_hard_lp_graph(k):
    """
    Adversarial graph for l_p / q-Laplacian Newton (inspired by BCLL18 / AKPS19):
    Series-parallel nested bottlenecks with polynomial capacity spread U = k^3:
    A chain of k stages; stage i has:
      - a narrow edge of cap 1,
      - in parallel with a path of length 2*i and cap k^2,
      - plus a direct edge from s to stage i of cap 1 and from stage i to t of cap 1.
    Actually even nastier: chain of k blocks in SERIES; block i has:
      - 1 direct edge of cap 1 (length 1)
      - 1 parallel path of length L_i = 2*i+2 and cap C_i = 1000 (huge cap, longer!)
      WAIT: in min-cut / max-flow, every block has cap 1001, so flow=1001 saturates BOTH.
      To create a REAL Newton barrier (small step size alpha << 1):
      Put k blocks in SERIES where block i has:
        - bottleneck cap = 100 + i (strictly increasing, so ONLY block 0 is tight, blocks 1..k-1 are slightly loose!)
        - Wait: if block i has cap 100 + i/k and length L_i = (i+1), let's build a
          Multi-Scale Nested Diamond Chain where capacities span [1, k^3]!
    """
    edges = []
    s = 0
    t = 1
    next_v = 2
    # k nested stages: s -> u_0 -> u_1 -> ... -> u_k -> t
    # At stage i, u_i -> u_{i+1} has capacity C_i = (k - i)^2 (decreasing!)
    # AND u_i -> t has a shunt of capacity 2*(k - i) - 1, subdivided into length 2*(i+1)!
    # Wait: total flow leaving u_i is (k-i)^2, which equals (k-i-1)^2 + (2(k-i)-1) EXACTLY!
    # So EVERY SINGLE EDGE in the entire graph is 100% tight (f* = cap) while
    # capacities vary from 1 to k^2 and path lengths vary from 2 to 2k!
    u = [next_v + i for i in range(k + 1)]
    next_v += k + 1
    edges.append((s, u[0], float(k * k)))
    for i in range(k):
        c_spine = float((k - i) ** 2)
        c_shunt = float(2 * (k - i) - 1)
        # Spine u[i] -> u[i+1] of length 2*(k-i) and cap c_spine (conductance = (k-i)/2)
        L_sp = max(2, 2 * (k - i))
        prev = u[i]
        for _ in range(L_sp - 1):
            w = next_v
            next_v += 1
            edges.append((prev, w, c_spine))
            prev = w
        edges.append((prev, u[i + 1], c_spine))
        # Shunt u[i] -> t of length 1 and cap c_shunt
        edges.append((u[i], t, c_shunt))
    edges.append((u[k], t, 1.0))
    return next_v, edges, s, t


def build_exp_cap_rc_ladder(R):
    """
    Polynomial-capacity (U <= 2^R for R<=20, or U = R^4) ladder where rung r has
    shunt capacity 2^r (huge at far end, tiny at near end!) and series conductance 0.5!
    Wait: if shunt cap is 2^r at rung r (so far end carries MOST of the flow!),
    and series link from hub_r to hub_{r+1} has cap sum_{j>r} 2^j ~ 2^{R} and length 2*(R-r)?
    No, keep U = poly(n): let shunt cap at rung r be (r+1)^3, series cap = sum_{j>r} (j+1)^3,
    and series length = 2 * R so conductance decays!
    """
    edges = []
    s = 0
    t = 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R
    shunts = [float((r + 1) ** 3) for r in range(R)]
    rem = [sum(shunts[r:]) for r in range(R)]
    edges.append((s, hubs[0], rem[0]))
    for r in range(R):
        edges.append((hubs[r], t, shunts[r]))
        if r + 1 < R:
            W = rem[r + 1]
            # Make series conductance smaller than shunt conductance so voltage decays!
            # Wait: shunt conductance is shunts[r], series cap is W.
            # Subdivide series by L = max(2, int(2 * W / shunts[r])) capped at 200
            L = min(80, max(2, int(2 * W / shunts[r])))
            prev = hubs[r]
            for _ in range(L - 1):
                v = next_v
                next_v += 1
                edges.append((prev, v, W))
                prev = v
            edges.append((prev, hubs[r + 1], W))
    return next_v, edges, s, t


def run_direct_newton(n, edges, s, t, F_target, max_iters=300):
    m = len(edges)
    B, caps = build_incidence(n, edges)
    d = np.zeros(n)
    d[t] = F_target
    d[s] = -F_target

    p = max(4.0, math.ceil(math.log2(max(4, m))) + 2.0)
    q = p / (p - 1.0)
    eps_back = 1.0 / (8.0 * m)
    delta = 1e-7

    phi = np.zeros(n)
    solves_flow = None
    solves_tight = None
    solves_cut = None
    step_sizes = []

    for it in range(max_iters):
        obj, grad, w, f_flow = dual_objective_grad_hess(phi, B, caps, d, q, eps_back, delta)
        res_norm = float(np.linalg.norm(grad, ord=1)) / max(1.0, F_target)
        cong = float(np.max(np.maximum(0.0, f_flow) / caps))
        neg_tot = float(np.sum(np.maximum(0.0, -f_flow))) / max(1.0, F_target)

        if solves_cut is None:
            cut_cap = best_level_set_cut(n, edges, phi, s, t)
            if abs(cut_cap - F_target) <= 1e-6 * max(1.0, F_target):
                solves_cut = it

        if solves_flow is None and res_norm < 1e-2 and cong <= 2.0 and neg_tot <= 0.1:
            solves_flow = it
        if solves_tight is None and res_norm < 1e-4 and cong <= 2.0 and neg_tot <= 0.05:
            solves_tight = it
            break

        step = solve_laplacian_fixed_s(B, w, grad, s)
        g_dot_s = float(np.dot(grad, step))
        if g_dot_s >= 0:
            break
        alpha = 1.0
        for _ in range(40):
            phi_new = phi + alpha * step
            obj_new, _, _, _ = dual_objective_grad_hess(phi_new, B, caps, d, q, eps_back, delta)
            if obj_new <= obj + 1e-4 * alpha * g_dot_s:
                phi = phi_new
                break
            alpha *= 0.5
        else:
            phi = phi + alpha * step
        step_sizes.append(alpha)

    obj, grad, w, f_flow = dual_objective_grad_hess(phi, B, caps, d, q, eps_back, delta)
    res_norm = float(np.linalg.norm(grad, ord=1)) / max(1.0, F_target)
    cong = float(np.max(np.maximum(0.0, f_flow) / caps))
    neg_tot = float(np.sum(np.maximum(0.0, -f_flow))) / max(1.0, F_target)
    min_alpha = min(step_sizes) if step_sizes else 1.0
    return {
        "n": n, "m": m, "p": p, "F*": F_target,
        "cut": solves_cut, "flow": solves_flow, "tight": solves_tight,
        "iters": len(step_sizes), "cong": cong, "neg": neg_tot,
        "res": res_norm, "min_alpha": min_alpha,
    }


def main():
    cases = [
        ("CompactRC(R=16)", build_compact_rc_ladder(16)),
        ("CompactRC(R=32)", build_compact_rc_ladder(32)),
        ("CompactRC(R=64)", build_compact_rc_ladder(64)),
        ("CompactRC(R=96)", build_compact_rc_ladder(96)),
        ("ExpDecayRC(R=16)", build_unit_exp_decay_ladder(16)),
        ("ExpDecayRC(R=32)", build_unit_exp_decay_ladder(32)),
        ("ExpDecayRC(R=64)", build_unit_exp_decay_ladder(64)),
        ("DiodeDomino(R=16)", build_diode_domino_flow(16)),
        ("DiodeDomino(R=32)", build_diode_domino_flow(32)),
        ("DiodeDomino(R=64)", build_diode_domino_flow(64)),
        ("DiodeDomino(R=128)", build_diode_domino_flow(128)),
        ("NestedDiamond(k=16)", build_bcll_hard_lp_graph(16)),
        ("NestedDiamond(k=32)", build_bcll_hard_lp_graph(32)),
        ("NestedDiamond(k=64)", build_bcll_hard_lp_graph(64)),
        ("PolyCapRC(R=16)", build_exp_cap_rc_ladder(16)),
        ("PolyCapRC(R=32)", build_exp_cap_rc_ladder(32)),
        ("PolyCapRC(R=64)", build_exp_cap_rc_ladder(64)),
    ]

    print("=" * 114)
    print(f"{'Benchmark':<22} {'n':>6} {'m':>6} {'p':>3} {'F*':>8} | {'Cut':>4} {'Flow':>4} {'Tight':>5} {'Iters':>5} | {'Cong':>5} {'Neg':>6} {'Res':>8} {'MinA':>7}")
    print("-" * 114)
    for name, (n, edges, s, t) in cases:
        F_star = exact_max_flow(n, edges, s, t)
        r = run_direct_newton(n, edges, s, t, F_star)
        print(f"{name:<22} {r['n']:>6} {r['m']:>6} {int(r['p']):>3} {F_star:>8.0f} | "
              f"{str(r['cut']):>4} {str(r['flow']):>4} {str(r['tight']):>5} {r['iters']:>5} | "
              f"{r['cong']:>5.2f} {r['neg']:>6.4f} {r['res']:>8.1e} {r['min_alpha']:>7.1e}")
    print("=" * 114)


if __name__ == "__main__":
    main()
