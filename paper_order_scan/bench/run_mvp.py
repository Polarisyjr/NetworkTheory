#!/usr/bin/env python3
"""
Headline MVP Benchmark (Single-Thread CPU: threads=1):
Quadratic Network Flow / L2-Regularized Beckmann OT / 3D Volumetric Flow
  min_{0 <= f <= u, Df = b}  0.5 ||f - a||_2^2

Competitors (all locked to 1 CPU thread):
  1. Clarabel 0.11.1   (Industrial Rust Interior-Point QP Solver)
  2. OSQP 1.1.3        (Industrial C ADMM QP Solver)
  3. HiGHS 1.16.1      (Industrial C++ Active-Set/IPM QP Solver)
  4. C++17 PDHG        (Diagonally-Preconditioned Chambolle-Pock + Adaptive Balancing)
  5. SciPy L-BFGS-B    (Fortran Quasi-Newton on exact smooth dual, C++ grad callback)
  6. PreLBFGS + 1D-LS  (Exact 1D Line Search control baseline)
  7. PreLBFGS + BOS32  (Our Exact-Domination Block-OrderShare, H=32)
  8. ActLap + BOS32    (Active-Laplacian PCG + Block-OrderShare, H=32)
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import ctypes
import time
import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.sparse.csgraph import maximum_flow
import osqp
import clarabel
import highspy

import sys
sys.path.insert(0, "/mnt/raid0/Jirong/icml/TCS_Network/flow_order_bench")
from run_bench import gen_3d_vision_grid, gen_dimacs_genrmf, gen_2d_beckmann_ot

LIB_MVP = "/mnt/raid0/Jirong/icml/TCS_Network/flow_order_bench/libmvp_core.so"
lib = ctypes.CDLL(LIB_MVP)


class MVPResult(ctypes.Structure):
    _fields_ = [
        ("iters", ctypes.c_int),
        ("status", ctypes.c_int),
        ("wall_ms", ctypes.c_double),
        ("primal_obj", ctypes.c_double),
        ("dual_phi", ctypes.c_double),
        ("rel_prim_l2", ctypes.c_double),
        ("rel_prim_l1", ctypes.c_double),
        ("total_dir_ms", ctypes.c_double),
        ("total_scan_ms", ctypes.c_double),
        ("avg_gain_ratio", ctypes.c_double),
        ("min_gain_ratio", ctypes.c_double),
    ]


lib.run_dual_solver_mvp.argtypes = [
    ctypes.c_int, ctypes.c_int,
    ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(MVPResult),
]
lib.run_dual_solver_mvp.restype = None

lib.run_pdhg_mvp.argtypes = [
    ctypes.c_int, ctypes.c_int,
    ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.c_int, ctypes.c_double, ctypes.c_double,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(MVPResult),
]
lib.run_pdhg_mvp.restype = None

lib.eval_neg_dual_c.argtypes = [
    ctypes.c_int, ctypes.c_int,
    ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
]
lib.eval_neg_dual_c.restype = ctypes.c_double


def build_incidence(n, tail, head):
    m = len(tail)
    rows = np.concatenate([tail, head])
    cols = np.concatenate([np.arange(m), np.arange(m)])
    vals = np.concatenate([np.ones(m), -np.ones(m)])
    return sparse.csc_matrix((vals, (rows, cols)), shape=(n, m))


def eval_solution_metrics(D, b, cap, anchor, f):
    f_clip = np.clip(f, 0.0, cap)
    res_vec = D @ f_clip - b
    b_l2 = max(1.0, float(np.linalg.norm(b)))
    rel_l2 = float(np.linalg.norm(res_vec)) / b_l2
    obj = 0.5 * float(np.sum((f_clip - anchor) ** 2))
    return obj, rel_l2


# ---------- Industrial Solvers (All locked to 1 CPU thread) ----------

def run_clarabel(n, tail, head, cap, anchor, b, D, eps=1e-3, time_limit_s=30.0):
    m = len(tail)
    P = sparse.eye(m, format="csc")
    q = -anchor.astype(np.float64)
    D_red = D[:-1, :].tocsc()
    I_m = sparse.eye(m, format="csc")
    Ac = sparse.vstack([D_red, -I_m, I_m], format="csc")
    bc = np.concatenate([b[:-1], np.zeros(m), cap])
    cones = [clarabel.ZeroConeT(n - 1), clarabel.NonnegativeConeT(2 * m)]

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.time_limit = time_limit_s
    settings.tol_gap_abs = eps
    settings.tol_gap_rel = eps
    settings.tol_feas = eps

    t0 = time.perf_counter()
    solver = clarabel.DefaultSolver(P, q, Ac, bc, cones, settings)
    sol = solver.solve()
    wall_ms = (time.perf_counter() - t0) * 1000.0
    st_str = str(sol.status)
    ok = ("Solved" in st_str and "Almost" not in st_str) or ("AlmostSolved" in st_str)
    f = np.array(sol.x, dtype=np.float64) if sol.x is not None else np.zeros(m)
    obj, rel_l2 = eval_solution_metrics(D, b, cap, anchor, f)
    return dict(iters=sol.iterations, ok=ok, wall_ms=wall_ms, obj=obj, rel_l2=rel_l2, note=st_str[:6])


def run_osqp(n, tail, head, cap, anchor, b, D, eps=1e-3, time_limit_s=30.0):
    m = len(tail)
    P = sparse.eye(m, format="csc")
    q = -anchor.astype(np.float64)
    D_red = D[:-1, :].tocsc()
    I_m = sparse.eye(m, format="csc")
    A = sparse.vstack([D_red, I_m], format="csc")
    l = np.concatenate([b[:-1], np.zeros(m)])
    u = np.concatenate([b[:-1], cap])

    t0 = time.perf_counter()
    prob = osqp.OSQP()
    prob.setup(
        P, q, A, l, u,
        eps_abs=eps, eps_rel=eps,
        max_iter=30000, time_limit=time_limit_s,
        polish=False, verbose=False,
    )
    res = prob.solve()
    wall_ms = (time.perf_counter() - t0) * 1000.0
    ok = (res.info.status_val in (1, 2))  # solved or solved inaccurate
    f = res.x if res.x is not None else np.zeros(m)
    obj, rel_l2 = eval_solution_metrics(D, b, cap, anchor, f)
    return dict(iters=int(res.info.iter), ok=ok and (rel_l2 <= max(5 * eps, 5e-3)), wall_ms=wall_ms, obj=obj, rel_l2=rel_l2, note=res.info.status[:6])


def run_highs_qp(n, tail, head, cap, anchor, b, D, eps=1e-3, time_limit_s=30.0):
    m = len(tail)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", time_limit_s)
    h.setOptionValue("primal_feasibility_tolerance", min(eps, 1e-4))
    h.setOptionValue("dual_feasibility_tolerance", min(eps, 1e-4))

    D_red = D[:-1, :].tocsc()
    lp = highspy.HighsLp()
    lp.num_col_ = m
    lp.num_row_ = n - 1
    lp.col_cost_ = (-anchor).astype(np.float64)
    lp.col_lower_ = np.zeros(m, dtype=np.float64)
    lp.col_upper_ = cap.astype(np.float64)
    lp.row_lower_ = b[:-1].astype(np.float64)
    lp.row_upper_ = b[:-1].astype(np.float64)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = D_red.indptr.astype(np.int32)
    lp.a_matrix_.index_ = D_red.indices.astype(np.int32)
    lp.a_matrix_.value_ = D_red.data.astype(np.float64)

    model = highspy.HighsModel()
    model.lp_ = lp
    model.hessian_.dim_ = m
    model.hessian_.format_ = highspy.HessianFormat.kTriangular
    model.hessian_.start_ = np.arange(m + 1, dtype=np.int32)
    model.hessian_.index_ = np.arange(m, dtype=np.int32)
    model.hessian_.value_ = np.ones(m, dtype=np.float64)

    h.passModel(model)
    t0 = time.perf_counter()
    h.run()
    wall_ms = (time.perf_counter() - t0) * 1000.0
    st = h.modelStatusToString(h.getModelStatus())
    ok = (st == "Optimal")
    sol = h.getSolution()
    f = np.array(sol.col_value, dtype=np.float64) if len(sol.col_value) == m else np.zeros(m)
    obj, rel_l2 = eval_solution_metrics(D, b, cap, anchor, f)
    iters = int(h.getInfo().qp_iteration_count)
    return dict(iters=iters, ok=ok, wall_ms=wall_ms, obj=obj, rel_l2=rel_l2, note=st[:6])


def run_scipy_lbfgsb(n, tail, head, cap, anchor, b, D, eps=1e-3, max_iters=3000, time_limit_s=30.0):
    m = len(tail)
    tail_c = np.ascontiguousarray(tail, dtype=np.int32)
    head_c = np.ascontiguousarray(head, dtype=np.int32)
    cap_c = np.ascontiguousarray(cap, dtype=np.float64)
    anc_c = np.ascontiguousarray(anchor, dtype=np.float64)
    b_c = np.ascontiguousarray(b, dtype=np.float64)
    grad_buf = np.zeros(n, dtype=np.float64)

    b_l2 = max(1.0, float(np.linalg.norm(b_c)))
    stop_d2 = eps * b_l2

    t_p = tail_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    h_p = head_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    c_p = cap_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    a_p = anc_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    b_p = b_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    g_p = grad_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    class EarlyStop(Exception):
        pass

    state = {"p_best": np.zeros(n), "iters": 0, "ok": False}
    t0 = time.perf_counter()

    def fun_and_grad(x):
        xc = np.ascontiguousarray(x, dtype=np.float64)
        val = lib.eval_neg_dual_c(
            n, m, t_p, h_p, c_p, a_p, b_p,
            xc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), g_p
        )
        g_norm = float(np.linalg.norm(grad_buf))
        state["iters"] += 1
        if g_norm <= stop_d2:
            state["p_best"] = xc.copy()
            state["ok"] = True
            raise EarlyStop()
        if (time.perf_counter() - t0) > time_limit_s:
            state["p_best"] = xc.copy()
            raise EarlyStop()
        return val, grad_buf.copy()

    try:
        res = minimize(
            fun_and_grad, np.zeros(n, dtype=np.float64),
            method="L-BFGS-B", jac=True,
            options={"maxiter": max_iters, "maxcor": 15, "ftol": 0.0, "gtol": 0.0},
        )
        p_final = res.x
    except EarlyStop:
        p_final = state["p_best"]
    wall_ms = (time.perf_counter() - t0) * 1000.0
    dp = p_final[tail] - p_final[head]
    f = np.clip(anchor + dp, 0.0, cap)
    obj, rel_l2 = eval_solution_metrics(D, b, cap, anchor, f)
    return dict(iters=state["iters"], ok=state["ok"] or (rel_l2 <= eps), wall_ms=wall_ms, obj=obj, rel_l2=rel_l2, note="LBFGSB")


def run_pdhg(n, tail, head, cap, anchor, b, eps=1e-3, max_iters=30000, time_limit_ms=30000.0):
    m = len(tail)
    tail_c = np.ascontiguousarray(tail, dtype=np.int32)
    head_c = np.ascontiguousarray(head, dtype=np.int32)
    cap_c = np.ascontiguousarray(cap, dtype=np.float64)
    anc_c = np.ascontiguousarray(anchor, dtype=np.float64)
    b_c = np.ascontiguousarray(b, dtype=np.float64)
    out_p = np.zeros(n, dtype=np.float64)
    out_f = np.zeros(m, dtype=np.float64)
    res = MVPResult()
    lib.run_pdhg_mvp(
        n, m,
        tail_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        head_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        cap_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        anc_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        b_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        max_iters, eps, time_limit_ms,
        out_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_f.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(res),
    )
    return dict(iters=res.iters, ok=(res.status == 0), wall_ms=res.wall_ms, obj=res.primal_obj, rel_l2=res.rel_prim_l2, note="PDHG")


def run_ours(n, tail, head, cap, anchor, b, outer_mode, search_mode, H_blocks=32,
             hybrid_k=4, lbfgs_mem=15, max_iters=1500, cg_iters=15, active_eps=1e-3,
             eps=1e-3, time_limit_ms=30000.0, audit=0, init_p=None):
    m = len(tail)
    tail_c = np.ascontiguousarray(tail, dtype=np.int32)
    head_c = np.ascontiguousarray(head, dtype=np.int32)
    cap_c = np.ascontiguousarray(cap, dtype=np.float64)
    anc_c = np.ascontiguousarray(anchor, dtype=np.float64)
    b_c = np.ascontiguousarray(b, dtype=np.float64)
    out_p = np.zeros(n, dtype=np.float64)
    out_y = np.zeros(m, dtype=np.float64)
    res = MVPResult()
    init_ptr = None
    if init_p is not None:
        init_c = np.ascontiguousarray(init_p, dtype=np.float64)
        init_ptr = init_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    lib.run_dual_solver_mvp(
        n, m,
        tail_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        head_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        cap_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        anc_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        b_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        outer_mode, search_mode, H_blocks, hybrid_k,
        lbfgs_mem, max_iters, cg_iters, 1e-2,
        active_eps, eps, time_limit_ms, audit,
        init_ptr,
        out_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_y.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(res),
    )
    return res, out_p, out_y


def run_ours_with_continuation(n, tail, head, cap, anchor, b, outer_mode, search_mode,
                               H_blocks=32, cg_iters=15, active_eps=1e-3, eps=1e-3,
                               time_limit_ms=30000.0, do_cont=False):
    if not do_cont:
        res, p, y = run_ours(
            n, tail, head, cap, anchor, b, outer_mode, search_mode,
            H_blocks=H_blocks, cg_iters=cg_iters, active_eps=active_eps,
            eps=eps, time_limit_ms=time_limit_ms
        )
        return dict(iters=res.iters, ok=(res.status == 0), wall_ms=res.wall_ms,
                    obj=res.primal_obj, rel_l2=res.rel_prim_l2,
                    dir_ms=res.total_dir_ms, scan_ms=res.total_scan_ms)
    # 2-stage continuation: anchor * 0.2 -> anchor (timed inclusively!)
    t0 = time.perf_counter()
    res1, p1, _ = run_ours(
        n, tail, head, cap, 0.2 * anchor, b, outer_mode, search_mode,
        H_blocks=H_blocks, max_iters=150, cg_iters=cg_iters, active_eps=active_eps,
        eps=max(1e-2, 5 * eps), time_limit_ms=time_limit_ms * 0.4
    )
    rem_ms = max(100.0, time_limit_ms - (time.perf_counter() - t0) * 1000.0)
    res2, p2, _ = run_ours(
        n, tail, head, cap, anchor, b, outer_mode, search_mode,
        H_blocks=H_blocks, max_iters=1500, cg_iters=cg_iters, active_eps=active_eps,
        eps=eps, time_limit_ms=rem_ms, init_p=p1 * 3.0
    )
    total_ms = (time.perf_counter() - t0) * 1000.0
    return dict(iters=res1.iters + res2.iters, ok=(res2.status == 0), wall_ms=total_ms,
                obj=res2.primal_obj, rel_l2=res2.rel_prim_l2,
                dir_ms=res1.total_dir_ms + res2.total_dir_ms,
                scan_ms=res1.total_scan_ms + res2.total_scan_ms)


def run_instance(name, n, tail, head, cap, anchor, b, eps=1e-3, do_highs=True,
                 do_cont=False, cg_iters=15, active_eps=1e-3, time_limit_s=25.0):
    m = len(tail)
    D = build_incidence(n, tail, head)

    print(f"\n{'='*108}")
    print(f"INSTANCE: {name} | n={n:,}, m={m:,} | target rel_L2 <= {eps:.0e} | CPU threads=1")
    print(f"{'-'*108}")
    print(f"{'Solver':<26} | {'Iters':>6} | {'St':>3} | {'Wall(ms)':>9} | {'rel_L2':>9} | {'rel_ObjErr':>10} | {'Dir/Scan(ms)':>15}")
    print(f"{'-'*108}")

    # 1. Clarabel (also provides reference P*)
    r_cla = run_clarabel(n, tail, head, cap, anchor, b, D, eps=min(eps, 1e-5), time_limit_s=time_limit_s)
    ref_obj = r_cla["obj"]

    def fmt_row(label, r, ds="-"):
        st = "OK" if r["ok"] else "MAX"
        obj_err = abs(r["obj"] - ref_obj) / max(1.0, abs(ref_obj))
        print(f"{label:<26} | {r['iters']:6d} | {st:>3} | {r['wall_ms']:9.1f} | {r['rel_l2']:9.2e} | {obj_err:10.2e} | {ds:>15}")

    # Run Clarabel at target eps if eps > 1e-5
    if eps > 1e-5:
        r_cla_t = run_clarabel(n, tail, head, cap, anchor, b, D, eps=eps, time_limit_s=time_limit_s)
        fmt_row("Clarabel 0.11 (IPM,1T)", r_cla_t)
    else:
        fmt_row("Clarabel 0.11 (IPM,1T)", r_cla)

    # 2. OSQP
    r_osqp = run_osqp(n, tail, head, cap, anchor, b, D, eps=eps, time_limit_s=time_limit_s)
    fmt_row("OSQP 1.1 (ADMM,1T)", r_osqp)

    # 3. HiGHS QP
    if do_highs:
        r_hi = run_highs_qp(n, tail, head, cap, anchor, b, D, eps=eps, time_limit_s=time_limit_s)
        fmt_row("HiGHS 1.16 (QP,1T)", r_hi)

    # 4. Native C++17 PDHG
    r_pdhg = run_pdhg(n, tail, head, cap, anchor, b, eps=eps, max_iters=40000, time_limit_ms=time_limit_s * 1000.0)
    fmt_row("C++17 PDHG (Adaptive)", r_pdhg)

    # 5. SciPy L-BFGS-B (Fortran + C++ grad)
    r_lbfgsb = run_scipy_lbfgsb(n, tail, head, cap, anchor, b, D, eps=eps, max_iters=2500, time_limit_s=time_limit_s)
    fmt_row("SciPy L-BFGS-B (C-grad)", r_lbfgsb)

    # 6. Plain L-BFGS + 1D-LS vs BlockOS(H=32)
    r_l1d = run_ours_with_continuation(
        n, tail, head, cap, anchor, b, outer_mode=1, search_mode=0,
        H_blocks=1, cg_iters=0, active_eps=active_eps, eps=eps,
        time_limit_ms=time_limit_s * 1000.0, do_cont=do_cont
    )
    fmt_row("L-BFGS(15) + 1D-LS", r_l1d, f"{r_l1d['dir_ms']:.0f}/{r_l1d['scan_ms']:.0f}")

    # 7. PreLBFGS + 1D-LS (direct control baseline)
    r_p1d = run_ours_with_continuation(
        n, tail, head, cap, anchor, b, outer_mode=2, search_mode=0,
        H_blocks=1, cg_iters=cg_iters, active_eps=active_eps, eps=eps,
        time_limit_ms=time_limit_s * 1000.0, do_cont=do_cont
    )
    fmt_row(f"PreLBFGS({cg_iters}cg) + 1D-LS", r_p1d, f"{r_p1d['dir_ms']:.0f}/{r_p1d['scan_ms']:.0f}")

    # 8. PreLBFGS + BlockOS(H=32) [OURS!]
    r_pbos = run_ours_with_continuation(
        n, tail, head, cap, anchor, b, outer_mode=2, search_mode=1,
        H_blocks=32, cg_iters=cg_iters, active_eps=active_eps, eps=eps,
        time_limit_ms=time_limit_s * 1000.0, do_cont=do_cont
    )
    fmt_row(f"PreLBFGS({cg_iters}cg) + BOS(H32)", r_pbos, f"{r_pbos['dir_ms']:.0f}/{r_pbos['scan_ms']:.0f}")

    # 9. ActLap-PCG + BlockOS(H=32)
    r_abos = run_ours_with_continuation(
        n, tail, head, cap, anchor, b, outer_mode=0, search_mode=1,
        H_blocks=32, cg_iters=max(30, cg_iters * 2), active_eps=active_eps, eps=eps,
        time_limit_ms=time_limit_s * 1000.0, do_cont=do_cont
    )
    fmt_row(f"ActLap({max(30,cg_iters*2)}cg) + BOS(H32)", r_abos, f"{r_abos['dir_ms']:.0f}/{r_abos['scan_ms']:.0f}")


def main():
    print("============================================================================================================")
    print("  HEADLINE MVP BENCHMARK (CPU threads=1): Block-OrderShare vs OSQP / Clarabel / HiGHS-QP / PDHG / L-BFGS-B")
    print("============================================================================================================")

    # 1. 2D Beckmann OT 64x64 (Balanced Reg T=10)
    n, tail, head, cap, anchor, b, costs, _ = gen_2d_beckmann_ot(64, T=10.0)
    run_instance("OT-2D-64x64 (T=10, balanced)", n, tail, head, cap, anchor, b, eps=1e-3, do_cont=False, cg_iters=20, active_eps=1e-2)

    # 2. 2D Beckmann OT 64x64 (Weak Reg T=50)
    n, tail, head, cap, anchor, b, costs, _ = gen_2d_beckmann_ot(64, T=50.0)
    run_instance("OT-2D-64x64 (T=50, weak reg)", n, tail, head, cap, anchor, b, eps=1e-3, do_cont=True, cg_iters=25, active_eps=1e-2)

    # 3. 2D Beckmann OT 128x128 (T=20)
    n, tail, head, cap, anchor, b, costs, _ = gen_2d_beckmann_ot(128, T=20.0)
    run_instance("OT-2D-128x128 (T=20)", n, tail, head, cap, anchor, b, eps=1e-3, do_highs=False, do_cont=True, cg_iters=25, active_eps=1e-2)

    # 4. DIMACS GENRMF-15x40 Quadratic MCF (with random costs in [1, 10], T=20)
    rng = np.random.default_rng(42)
    n, tail, head, cap, s, t = gen_dimacs_genrmf(15, 40, c_max=1000, seed=42)
    G_sp = sparse.csr_matrix((cap.astype(np.int64), (tail, head)), shape=(n, n))
    fmax = int(maximum_flow(G_sp, s, t).flow_value)
    b = np.zeros(n); b[s] = 0.9 * fmax; b[t] = -0.9 * fmax
    costs = rng.uniform(0.5, 5.0, size=len(tail))
    anchor = -20.0 * costs
    run_instance("DIMACS-GENRMF-15x40-QMCF", n, tail, head, cap, anchor, b, eps=1e-3, do_cont=False, cg_iters=15, active_eps=1e-3)

    # 5. 3D Volumetric Vision Grid L=25 (Quadratic Energy Flow: 3D fill-in stress test for IPMs!)
    n, tail, head, cap, s, t = gen_3d_vision_grid(25, seed=42, multiscale=False)
    G_sp = sparse.csr_matrix((cap.astype(np.int64), (tail, head)), shape=(n, n))
    fmax = int(maximum_flow(G_sp, s, t).flow_value)
    b = np.zeros(n); b[s] = float(fmax); b[t] = -float(fmax)
    anchor = np.zeros(len(tail))
    run_instance("3D-Vision-Grid-L25-QFlow", n, tail, head, cap, anchor, b, eps=1e-3, do_highs=False, do_cont=False, cg_iters=15, active_eps=1e-3)

    # 6. 3D Multi-Scale 1e4 L=20 (Quadratic Flow, 10^4 cap ratio, BOTH 1e-3 and 1e-5!)
    n, tail, head, cap, s, t = gen_3d_vision_grid(20, seed=7, multiscale=True)
    G_sp = sparse.csr_matrix((cap.astype(np.int64), (tail, head)), shape=(n, n))
    fmax = int(maximum_flow(G_sp, s, t).flow_value)
    b = np.zeros(n); b[s] = float(fmax); b[t] = -float(fmax)
    anchor = np.zeros(len(tail))
    run_instance("3D-MultiScale-1e4-L20 (1e-3)", n, tail, head, cap, anchor, b, eps=1e-3, do_highs=True, do_cont=False, cg_iters=15, active_eps=1e-3)
    run_instance("3D-MultiScale-1e4-L20 (1e-5)", n, tail, head, cap, anchor, b, eps=1e-5, do_highs=False, do_cont=False, cg_iters=15, active_eps=1e-3)


if __name__ == "__main__":
    main()
