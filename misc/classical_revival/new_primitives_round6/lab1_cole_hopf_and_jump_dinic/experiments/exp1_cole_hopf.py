"""
exp1_cole_hopf.py — Primitive 1: Cole-Hopf / Schrodinger-Bridge Directed Flow.

Implements and benchmarks strictly O(m)-pass Cole-Hopf solvers on ALL 6 Gauntlet families:
  - CH-MWU:   Cole-Hopf Multiplicative Weights (averaged flow)
  - CH-APG:   Nesterov Accelerated Projected Gradient (FISTA + adaptive L + gradient restart)
  - CH-LBFGS: L-BFGS-B on smooth convex dual L(w) = u^T w + F * tau * log Z(w), w >= 0
  - CH-LBFGS-M: Same with O(m) capacity-Markov prior q_{uv} = u_{uv} / sum_x u_{ux}
  - CH-Homotopy: Oracle-free primal-dual homotopy (NO knowledge of F*), certified by
                 F_feas(w) >= (1 - eps) * F_dual(w).

Every pass is an exact O(m) log-space topological DP via libcole_hopf.so.
"""
import os
import ctypes
import math
import time
import numpy as np
from scipy.optimize import minimize

from benchmarks import (
    verify_dag,
    exact_max_flow_nx,
    get_full_gauntlet,
)

# Load compiled C kernel
_LIB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "libcole_hopf.so")
_lib = ctypes.CDLL(_LIB_PATH)

_c_int_p = ctypes.POINTER(ctypes.c_int)
_c_dbl_p = ctypes.POINTER(ctypes.c_double)

_lib.ch_eval_dag.argtypes = [
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    _c_int_p,
    _c_int_p, _c_int_p, _c_int_p,
    _c_int_p, _c_int_p, _c_int_p,
    _c_int_p, _c_int_p,
    _c_dbl_p, _c_dbl_p, ctypes.c_double,
    _c_dbl_p, _c_dbl_p, _c_dbl_p,
]
_lib.ch_eval_dag.restype = ctypes.c_double

_lib.ch_shortest_path_dag.argtypes = [
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
    _c_int_p,
    _c_int_p, _c_int_p, _c_int_p,
    _c_dbl_p,
    _c_dbl_p,
]
_lib.ch_shortest_path_dag.restype = ctypes.c_double


class ColeHopfDAG:
    """Exact O(m) log-space Cole-Hopf & Tropical DAG Oracle."""

    def __init__(self, n, edges, s, t, prior="uniform"):
        self.n = n
        self.m = len(edges)
        self.s = s
        self.t = t
        topo = verify_dag(n, edges)
        assert topo is not None, "Graph is not a DAG!"
        self.topo = np.ascontiguousarray(topo, dtype=np.int32)

        in_adj = [[] for _ in range(n)]
        out_adj = [[] for _ in range(n)]
        eu = np.empty(self.m, dtype=np.int32)
        ev = np.empty(self.m, dtype=np.int32)
        cap = np.empty(self.m, dtype=np.float64)
        out_cap_sum = np.zeros(n, dtype=np.float64)

        for eid, (u, v, c) in enumerate(edges):
            eu[eid] = u
            ev[eid] = v
            cap[eid] = float(c)
            in_adj[v].append((u, eid))
            out_adj[u].append((v, eid))
            out_cap_sum[u] += float(c)

        self.edge_u = np.ascontiguousarray(eu)
        self.edge_v = np.ascontiguousarray(ev)
        self.cap = np.ascontiguousarray(cap)

        # Build CSR for in-edges and out-edges
        in_ptr = [0]
        in_u, in_eid = [], []
        for v in range(n):
            for u, eid in in_adj[v]:
                in_u.append(u)
                in_eid.append(eid)
            in_ptr.append(len(in_u))

        out_ptr = [0]
        out_v, out_eid = [], []
        for u in range(n):
            for v, eid in out_adj[u]:
                out_v.append(v)
                out_eid.append(eid)
            out_ptr.append(len(out_v))

        self.in_ptr = np.ascontiguousarray(in_ptr, dtype=np.int32)
        self.in_u = np.ascontiguousarray(in_u, dtype=np.int32)
        self.in_eid = np.ascontiguousarray(in_eid, dtype=np.int32)
        self.out_ptr = np.ascontiguousarray(out_ptr, dtype=np.int32)
        self.out_v = np.ascontiguousarray(out_v, dtype=np.int32)
        self.out_eid = np.ascontiguousarray(out_eid, dtype=np.int32)

        if prior == "uniform":
            self.prior_logq = np.zeros(self.m, dtype=np.float64)
        elif prior == "markov":
            logq = np.empty(self.m, dtype=np.float64)
            for eid in range(self.m):
                u = eu[eid]
                logq[eid] = math.log(cap[eid] / out_cap_sum[u])
            self.prior_logq = np.ascontiguousarray(logq)
        else:
            raise ValueError(f"Unknown prior {prior}")

        # Reusable buffers
        self._alpha = np.empty(n, dtype=np.float64)
        self._beta = np.empty(n, dtype=np.float64)
        self._prob = np.empty(self.m, dtype=np.float64)
        self._dist = np.empty(n, dtype=np.float64)
        self.passes = 0

    def eval(self, w, tau=1.0):
        """Return (logZ, prob_copy) in ONE O(m) forward+backward pass."""
        w_c = np.ascontiguousarray(w, dtype=np.float64)
        logZ = _lib.ch_eval_dag(
            self.n, self.m, self.s, self.t,
            self.topo.ctypes.data_as(_c_int_p),
            self.in_ptr.ctypes.data_as(_c_int_p),
            self.in_u.ctypes.data_as(_c_int_p),
            self.in_eid.ctypes.data_as(_c_int_p),
            self.out_ptr.ctypes.data_as(_c_int_p),
            self.out_v.ctypes.data_as(_c_int_p),
            self.out_eid.ctypes.data_as(_c_int_p),
            self.edge_u.ctypes.data_as(_c_int_p),
            self.edge_v.ctypes.data_as(_c_int_p),
            w_c.ctypes.data_as(_c_dbl_p),
            self.prior_logq.ctypes.data_as(_c_dbl_p),
            ctypes.c_double(tau),
            self._alpha.ctypes.data_as(_c_dbl_p),
            self._beta.ctypes.data_as(_c_dbl_p),
            self._prob.ctypes.data_as(_c_dbl_p),
        )
        self.passes += 1
        return logZ, self._prob.copy()

    def shortest_path(self, w):
        """Exact O(m) tropical shortest s-t path under weights w >= 0."""
        w_c = np.ascontiguousarray(w, dtype=np.float64)
        return _lib.ch_shortest_path_dag(
            self.n, self.s, self.t,
            self.topo.ctypes.data_as(_c_int_p),
            self.in_ptr.ctypes.data_as(_c_int_p),
            self.in_u.ctypes.data_as(_c_int_p),
            self.in_eid.ctypes.data_as(_c_int_p),
            w_c.ctypes.data_as(_c_dbl_p),
            self._dist.ctypes.data_as(_c_dbl_p),
        )

    def feasible_flow_value(self, prob):
        """Exact 100% feasible s-t flow value induced by path marginals prob."""
        ratios = prob / self.cap
        mx = float(np.max(ratios))
        if mx <= 0.0:
            return 0.0
        return 1.0 / mx

    def dual_upper_bound(self, w):
        """Exact certified fractional min-cut upper bound >= F*."""
        d = self.shortest_path(w)
        if d <= 1e-15 or d >= 1e200:
            return float("inf")
        return float(np.dot(self.cap, w)) / d

    def check_conservation(self, prob, F=1.0):
        """Verify non-negativity and exact flow conservation to machine precision."""
        f = F * prob
        min_f = float(np.min(f))
        bal = np.zeros(self.n, dtype=np.float64)
        np.add.at(bal, self.edge_v, f)
        np.add.at(bal, self.edge_u, -f)
        bal[self.s] += F
        bal[self.t] -= F
        max_err = float(np.max(np.abs(bal)))
        return min_f, max_err


# ---------------------------------------------------------------------------
# Solver 1: CH-MWU (Multiplicative Weights / Averaged Cole-Hopf Flow)
# ---------------------------------------------------------------------------
def solve_ch_mwu(dag, F_star, eps=1e-2, max_passes=2000, eta=0.5):
    """
    Cole-Hopf MWU: w_{t+1} = w_t + eta * (f_t / u_e), averaging path-flows p_bar.
    Wait: classic PST/GK updates w_e <- w_e + eta * (p_e / u_e) / max_e(p_e / u_e)
    so each step has bounded congestion scale O(1), keeping step size scale-free!
    """
    dag.passes = 0
    w = np.zeros(dag.m, dtype=np.float64)
    p_sum = np.zeros(dag.m, dtype=np.float64)
    best_F = 0.0
    target_F = (1.0 - eps) * F_star
    hit_pass = None

    for t in range(1, max_passes + 1):
        _, prob = dag.eval(w, tau=1.0)
        # Instantaneous feasible flow
        f_inst = dag.feasible_flow_value(prob)
        if f_inst > best_F:
            best_F = f_inst
        # Averaged feasible flow (convex combination of feasible-conservation flows!)
        p_sum += prob
        p_avg = p_sum / t
        f_avg = dag.feasible_flow_value(p_avg)
        if f_avg > best_F:
            best_F = f_avg

        if best_F >= target_F:
            hit_pass = dag.passes
            break

        # Scale-free congestion update (Garg-Konemann / MWU style)
        cong = prob / dag.cap
        mx = float(np.max(cong))
        if mx > 0:
            w += eta * (cong / mx)

    return {
        "passes": hit_pass if hit_pass is not None else dag.passes,
        "converged": hit_pass is not None,
        "best_ratio": best_F / F_star,
    }


# ---------------------------------------------------------------------------
# Solver 2: CH-APG (Nesterov Accelerated Projected Gradient + Restart)
# ---------------------------------------------------------------------------
def solve_ch_apg(dag, F_star, eps=1e-2, max_passes=2000):
    """
    Minimize L(z) = sum_e z_e + F_target * log Z(z / u) over z >= 0
    where z_e = u_e * w_e (capacity-preconditioned).
    Exact gradient: dL/dz_e = 1 - F_target * prob_e / u_e.
    Uses FISTA with adaptive backtracking Lipschitz L_k and O'Donoghue-Candes restart.
    """
    dag.passes = 0
    F_target = F_star  # Aim directly at exact F*!
    z = np.zeros(dag.m, dtype=np.float64)
    y = z.copy()
    t_nes = 1.0
    L_est = 1.0
    best_F = 0.0
    target_F = (1.0 - eps) * F_star
    hit_pass = None
    inv_cap = 1.0 / dag.cap

    def obj_grad(z_vec):
        w_vec = z_vec * inv_cap
        logZ, prob = dag.eval(w_vec, tau=1.0)
        val = float(np.sum(z_vec)) + F_target * logZ
        grad = 1.0 - F_target * (prob * inv_cap)
        return val, grad, prob

    fy, gy, py = obj_grad(y)
    best_F = max(best_F, dag.feasible_flow_value(py))
    if best_F >= target_F:
        return {"passes": dag.passes, "converged": True, "best_ratio": best_F / F_star}

    while dag.passes < max_passes:
        # Backtracking line search on L_est
        accepted = False
        for _ in range(15):
            if dag.passes >= max_passes:
                break
            z_new = np.maximum(0.0, y - gy / L_est)
            dz = z_new - y
            fz_new, gz_new, pz_new = obj_grad(z_new)
            best_F = max(best_F, dag.feasible_flow_value(pz_new))
            if best_F >= target_F:
                hit_pass = dag.passes
                accepted = True
                z = z_new
                break
            rhs = fy + float(np.dot(gy, dz)) + 0.5 * L_est * float(np.dot(dz, dz))
            if fz_new <= rhs + 1e-10 * (abs(fy) + 1.0):
                accepted = True
                break
            L_est *= 2.0

        if hit_pass is not None or not accepted or dag.passes >= max_passes:
            break

        # Adaptive restart (O'Donoghue-Candes): if gradient opposes momentum, restart
        if float(np.dot(y - z_new, z_new - z)) > 0.0:
            t_nes = 1.0
            y = z_new.copy()
            fy, gy = fz_new, gz_new
        else:
            t_next = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_nes * t_nes))
            beta_nes = (t_nes - 1.0) / t_next
            y = np.maximum(0.0, z_new + beta_nes * (z_new - z))
            t_nes = t_next
            fy, gy, py = obj_grad(y)
            best_F = max(best_F, dag.feasible_flow_value(py))
            if best_F >= target_F:
                hit_pass = dag.passes
                break

        z = z_new
        L_est = max(1e-3, L_est * 0.8)

    return {
        "passes": hit_pass if hit_pass is not None else dag.passes,
        "converged": hit_pass is not None,
        "best_ratio": best_F / F_star,
    }


# ---------------------------------------------------------------------------
# Solver 3: CH-LBFGS (L-BFGS-B on smooth convex dual L(z), z >= 0)
# ---------------------------------------------------------------------------
def solve_ch_lbfgs(dag, F_star, eps=1e-2, max_passes=1500, F_mult=1.0, maxcor=15):
    """
    Minimize L(z) = sum_e z_e + (F_mult * F_star) * log Z(z / u) over z >= 0
    using L-BFGS-B. Strictly O(m) per function+gradient evaluation.
    Stops immediately upon reaching F_feas(w) >= (1 - eps) * F_star!
    """
    dag.passes = 0
    F_target = F_mult * F_star
    inv_cap = 1.0 / dag.cap
    target_F = (1.0 - eps) * F_star
    state = {"best_F": 0.0, "hit_pass": None, "best_w": None, "best_dual": float("inf")}

    class _EarlyStop(Exception):
        pass

    def fun_and_grad(z_vec):
        w_vec = z_vec * inv_cap
        logZ, prob = dag.eval(w_vec, tau=1.0)
        f_val = dag.feasible_flow_value(prob)
        if f_val > state["best_F"]:
            state["best_F"] = f_val
            state["best_w"] = w_vec.copy()
        if f_val >= target_F and state["hit_pass"] is None:
            state["hit_pass"] = dag.passes
            raise _EarlyStop()
        if dag.passes >= max_passes:
            raise _EarlyStop()
        val = float(np.sum(z_vec)) + F_target * logZ
        grad = 1.0 - F_target * (prob * inv_cap)
        return val, grad

    z0 = np.zeros(dag.m, dtype=np.float64)
    bounds = [(0.0, None)] * dag.m
    try:
        minimize(
            fun_and_grad,
            z0,
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={"maxfun": max_passes, "maxiter": max_passes, "maxcor": maxcor, "ftol": 0.0, "gtol": 0.0},
        )
    except _EarlyStop:
        pass

    return {
        "passes": state["hit_pass"] if state["hit_pass"] is not None else dag.passes,
        "converged": state["hit_pass"] is not None,
        "best_ratio": state["best_F"] / F_star,
    }


# ---------------------------------------------------------------------------
# Solver 4: CH-Homotopy (Oracle-Free Certified Primal-Dual Solver!)
# ---------------------------------------------------------------------------
def solve_ch_homotopy(dag, eps=1e-2, max_passes=1500, prior_is_uniform=True):
    """
    Completely oracle-free solver: does NOT know F*!
    Maintains certified bounds F_lo <= F* <= F_hi:
      - F_lo = best F_feas(w) = min_e u_e / p_e(w)
      - F_hi = best F_dual(w) = (u^T w) / d_short(s, t; w)
    Runs adaptive-F L-BFGS-B bursts with warm-started dual weights z,
    shrinking [F_lo, F_hi] until F_lo >= (1 - eps) * F_hi!
    """
    dag.passes = 0
    inv_cap = 1.0 / dag.cap

    # Initial trivial bounds from s-cut and t-cut
    s_cap = float(np.sum(dag.cap[dag.edge_u == dag.s]))
    t_cap = float(np.sum(dag.cap[dag.edge_v == dag.t]))
    F_hi = min(s_cap, t_cap)

    z = np.zeros(dag.m, dtype=np.float64)
    logZ0, prob0 = dag.eval(z, tau=1.0)
    F_lo = dag.feasible_flow_value(prob0)

    if F_lo >= (1.0 - eps) * F_hi:
        return {"passes": dag.passes, "converged": True, "F_lo": F_lo, "F_hi": F_hi}

    # Outer adaptive-F homotopy bursts
    burst = 25
    while dag.passes < max_passes and F_lo < (1.0 - eps) * F_hi:
        # Pick optimistic target slightly above midpoint (or F_hi if close)
        if F_hi - F_lo <= 0.1 * F_hi:
            F_target = 0.5 * (F_lo + F_hi)
        else:
            F_target = math.sqrt(max(F_lo, 1e-6) * F_hi)

        state = {
            "F_lo": F_lo,
            "F_hi": F_hi,
            "infeasible_cert": False,
            "z_last": z.copy(),
            "burst_evals": 0,
        }

        class _BurstStop(Exception):
            pass

        def fun_and_grad(z_vec):
            w_vec = z_vec * inv_cap
            logZ, prob = dag.eval(w_vec, tau=1.0)
            state["burst_evals"] += 1
            state["z_last"] = z_vec.copy()

            f_feas = dag.feasible_flow_value(prob)
            if f_feas > state["F_lo"]:
                state["F_lo"] = f_feas

            # Check dual upper bound every 5 evals or if obj < 0
            val = float(np.sum(z_vec)) + F_target * logZ
            if (state["burst_evals"] % 5 == 0) or (prior_is_uniform and val < -1e-6):
                f_dual = dag.dual_upper_bound(w_vec)
                if f_dual < state["F_hi"]:
                    state["F_hi"] = f_dual

            if state["F_lo"] >= (1.0 - eps) * state["F_hi"]:
                raise _BurstStop()

            # For uniform prior (q=1), L(z) < 0 is a 100% proof that F_target > F*!
            if prior_is_uniform and val < -1e-6:
                state["infeasible_cert"] = True
                if F_target < state["F_hi"]:
                    state["F_hi"] = F_target
                raise _BurstStop()

            if state["burst_evals"] >= burst or dag.passes >= max_passes:
                raise _BurstStop()

            grad = 1.0 - F_target * (prob * inv_cap)
            return val, grad

        bounds = [(0.0, None)] * dag.m
        try:
            res = minimize(
                fun_and_grad,
                z,
                method="L-BFGS-B",
                jac=True,
                bounds=bounds,
                options={"maxfun": burst, "maxiter": burst, "maxcor": 15, "ftol": 0.0, "gtol": 0.0},
            )
            z = res.x
        except _BurstStop:
            z = state["z_last"]

        # Final dual check on z
        f_dual = dag.dual_upper_bound(z * inv_cap)
        if f_dual < state["F_hi"]:
            state["F_hi"] = f_dual

        F_lo = state["F_lo"]
        F_hi = state["F_hi"]
        # If infeasible was certified, scale down z gently so warm-start stays well-conditioned
        if state["infeasible_cert"]:
            z *= 0.5
        burst = min(80, int(burst * 1.4))

    return {
        "passes": dag.passes,
        "converged": F_lo >= (1.0 - eps) * F_hi,
        "F_lo": F_lo,
        "F_hi": F_hi,
    }


def verify_oracle_properties():
    """Verify 100% non-negativity, machine-precision conservation, and exact gradient."""
    print("=== ORACLE VERIFICATION (Non-negativity, Conservation, Exact Gradient) ===")
    rng = np.random.RandomState(123)
    suite = get_full_gauntlet()
    # Check one instance per family
    seen = set()
    for fam, param, name, (n, edges, s, t) in suite:
        if fam in seen:
            continue
        seen.add(fam)
        dag = ColeHopfDAG(n, edges, s, t, prior="uniform")
        w = rng.uniform(0.0, 2.0, size=dag.m)
        F = 10.0
        logZ, prob = dag.eval(w, tau=1.0)
        min_f, max_cons_err = dag.check_conservation(prob, F=F)
        # Finite-difference gradient check on 5 random edges
        max_grad_err = 0.0
        h = 1e-6
        for eid in rng.choice(dag.m, size=min(5, dag.m), replace=False):
            w_p = w.copy(); w_p[eid] += h
            w_m = w.copy(); w_m[eid] -= h
            lZp, _ = dag.eval(w_p, tau=1.0)
            lZm, _ = dag.eval(w_m, tau=1.0)
            g_fd = dag.cap[eid] + F * (lZp - lZm) / (2 * h)
            g_ex = dag.cap[eid] - F * prob[eid]
            max_grad_err = max(max_grad_err, abs(g_fd - g_ex))
        f_feas = dag.feasible_flow_value(prob)
        f_dual = dag.dual_upper_bound(w)
        fstar = exact_max_flow_nx(n, edges, s, t)
        assert min_f >= 0.0, f"Negative flow {min_f}!"
        assert max_cons_err < 1e-12, f"Conservation error {max_cons_err}!"
        assert max_grad_err < 1e-6, f"Gradient error {max_grad_err}!"
        assert f_feas <= fstar + 1e-9 and f_dual >= fstar - 1e-9, (
            f"Primal/Dual bound violated: {f_feas} <= {fstar} <= {f_dual}"
        )
        print(
            f"  {name:20s} | min_f={min_f:.2e} | cons_err={max_cons_err:.2e} | "
            f"grad_err={max_grad_err:.2e} | F_feas={f_feas:.2f} <= F*={fstar:.1f} <= F_dual={f_dual:.2f}"
        )
    print("  ALL ORACLE CHECKS PASSED!\n")


def run_benchmark(eps=1e-2, max_passes=1200):
    print(f"=== COLE-HOPF BENCHMARK (Target: F_feas >= {1-eps:.4f} * F*, max_passes={max_passes}) ===")
    header = (
        f"{'Instance':20s} | {'m':>6s} | {'F*':>5s} | "
        f"{'MWU':>9s} | {'APG-U':>9s} | {'LBFGS-U':>9s} | {'LBFGS-M':>9s} | {'Homotopy':>10s}"
    )
    print(header)
    print("-" * len(header))

    suite = get_full_gauntlet()
    results = []
    for fam, param, name, (n, edges, s, t) in suite:
        fstar = exact_max_flow_nx(n, edges, s, t)
        # Skip massive H5_RC(64) for slow MWU if needed, or cap MWU to 400 on m > 50k
        mp_mwu = 400 if len(edges) > 50000 else max_passes
        mp_opt = 600 if len(edges) > 50000 else max_passes

        dag_u = ColeHopfDAG(n, edges, s, t, prior="uniform")
        dag_m = ColeHopfDAG(n, edges, s, t, prior="markov")

        r_mwu = solve_ch_mwu(dag_u, fstar, eps=eps, max_passes=mp_mwu)
        r_apg = solve_ch_apg(dag_u, fstar, eps=eps, max_passes=mp_opt)
        r_lbu = solve_ch_lbfgs(dag_u, fstar, eps=eps, max_passes=mp_opt)
        r_lbm = solve_ch_lbfgs(dag_m, fstar, eps=eps, max_passes=mp_opt)
        r_hom = solve_ch_homotopy(dag_u, eps=eps, max_passes=mp_opt, prior_is_uniform=True)

        def fmt(r):
            if r["converged"]:
                return f"{r['passes']:>9d}"
            ratio = r.get("best_ratio", r.get("F_lo", 0.0) / max(r.get("F_hi", 1.0), 1e-9))
            return f">{r['passes']}({ratio:.2f})"

        print(
            f"{name:20s} | {len(edges):6d} | {fstar:5.0f} | "
            f"{fmt(r_mwu):>9s} | {fmt(r_apg):>9s} | {fmt(r_lbu):>9s} | {fmt(r_lbm):>9s} | {fmt(r_hom):>10s}"
        )
        results.append((fam, param, name, len(edges), fstar, r_mwu, r_apg, r_lbu, r_lbm, r_hom))
    print()
    return results


def test_eps_sensitivity():
    """Measure exact eps-dependence of CH-LBFGS on representative instances."""
    print("=== COLE-HOPF EPSILON SENSITIVITY (eps = 1e-1, 1e-2, 1e-3, 1e-4) ===")
    from benchmarks import (
        build_3d_grid_face,
        build_h5_fwd_rc_ladder,
        build_serial_bottleneck,
        build_braess_interference,
        build_sparse_rand_bipartite,
    )
    cases = [
        ("3DGridFace_u(8)", build_3d_grid_face(8, False)),
        ("3DGridFace_r(8)", build_3d_grid_face(8, True)),
        ("H5_RC(16)", build_h5_fwd_rc_ladder(16)),
        ("SerialBottle(64)", build_serial_bottleneck(64)),
        ("BraessInterf(32)", build_braess_interference(32)),
        ("RandBip(256,d=4)", build_sparse_rand_bipartite(256, 4)),
    ]
    eps_list = [1e-1, 1e-2, 1e-3, 1e-4]
    print(f"{'Instance':20s} | " + " | ".join(f"eps={e:<7g}" for e in eps_list))
    print("-" * 74)
    for name, (n, edges, s, t) in cases:
        fstar = exact_max_flow_nx(n, edges, s, t)
        dag_u = ColeHopfDAG(n, edges, s, t, prior="uniform")
        dag_m = ColeHopfDAG(n, edges, s, t, prior="markov")
        row_u, row_m = [], []
        for e in eps_list:
            ru = solve_ch_lbfgs(dag_u, fstar, eps=e, max_passes=2500)
            rm = solve_ch_lbfgs(dag_m, fstar, eps=e, max_passes=2500)
            su = str(ru["passes"]) if ru["converged"] else f">{ru['passes']}"
            sm = str(rm["passes"]) if rm["converged"] else f">{rm['passes']}"
            row_u.append(f"{su:>4s}/{sm:<4s}")
        print(f"{name:20s} | " + " | ".join(f"{x:>11s}" for x in row_u) + "  (U/M)")
    print()


if __name__ == "__main__":
    verify_oracle_properties()
    run_benchmark(eps=1e-2, max_passes=1200)
    test_eps_sensitivity()
