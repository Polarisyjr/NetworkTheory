#!/usr/bin/env python3
"""Benchmark v2: Fast Coarse-Bucketed Block-OrderShare(H) + L-BFGS / Preconditioned L-BFGS."""
import ctypes
import time
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import maximum_flow
from scipy.optimize import linprog

# Import generators from v1
import sys
sys.path.insert(0, "/mnt/raid0/Jirong/icml/TCS_Network/flow_order_bench")
from run_bench import (
    gen_3d_vision_grid, gen_dimacs_genrmf, gen_2d_beckmann_ot,
    gen_adversarial_chain_bridge, solve_dinic
)

LIB_V2 = "/mnt/raid0/Jirong/icml/TCS_Network/flow_order_bench/liborder_share_v2.so"
lib2 = ctypes.CDLL(LIB_V2)


class BenchResult(ctypes.Structure):
    _fields_ = [
        ("iters", ctypes.c_int),
        ("status", ctypes.c_int),
        ("wall_ms", ctypes.c_double),
        ("final_phi", ctypes.c_double),
        ("final_def_l1", ctypes.c_double),
        ("final_def_l2", ctypes.c_double),
        ("avg_gain_ratio", ctypes.c_double),
        ("min_gain_ratio", ctypes.c_double),
        ("total_scan_ms", ctypes.c_double),
        ("total_dir_ms", ctypes.c_double),
    ]


lib2.run_dual_solver_v2.argtypes = [
    ctypes.c_int, ctypes.c_int,
    ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
    ctypes.c_double, ctypes.c_double,
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(BenchResult),
]
lib2.run_dual_solver_v2.restype = None


def call_v2(n, tail, head, cap, anchor, b, outer_mode, search_mode, H_blocks=64,
            hybrid_k=4, lbfgs_mem=15, max_iters=300, cg_iters=40, cg_rtol=1e-2,
            active_eps=1e-3, stop_def_l1=1e-2, audit=0):
    m = len(tail)
    tail_c = np.ascontiguousarray(tail, dtype=np.int32)
    head_c = np.ascontiguousarray(head, dtype=np.int32)
    cap_c = np.ascontiguousarray(cap, dtype=np.float64)
    anc_c = np.ascontiguousarray(anchor, dtype=np.float64)
    b_c = np.ascontiguousarray(b, dtype=np.float64)
    out_p = np.zeros(n, dtype=np.float64)
    out_y = np.zeros(m, dtype=np.float64)
    res = BenchResult()
    lib2.run_dual_solver_v2(
        n, m,
        tail_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        head_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        cap_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        anc_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        b_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        outer_mode, search_mode, H_blocks, hybrid_k,
        lbfgs_mem, max_iters, cg_iters, cg_rtol,
        active_eps, stop_def_l1, audit,
        out_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_y.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(res),
    )
    return res, out_p, out_y


# (label, outer_mode, search_mode, H_blocks, hybrid_k, cg_override, max_it_mult)
CONFIGS = [
    ("ActLap-PCG + 1D-LS",        0, 0,  1, 1, None, 1.0),
    ("ActLap-PCG + BlockOS(H32)", 0, 1, 32, 1, None, 1.0),
    ("ActLap-PCG + BlockOS(H64)", 0, 1, 64, 1, None, 1.0),
    ("ActLap-PCG + Hyb(k4,H32)",  0, 2, 32, 4, None, 1.0),
    ("L-BFGS(15) + 1D-LS",        1, 0,  1, 1, 0,    2.0),
    ("L-BFGS(15) + BlockOS(H32)", 1, 1, 32, 1, 0,    2.0),
    ("L-BFGS(15) + Hyb(k4,H32)",  1, 2, 32, 4, 0,    2.0),
    ("PreLBFGS(15cg) + 1D-LS",    2, 0,  1, 1, 15,   1.0),
    ("PreLBFGS(15cg) + BOS(H32)", 2, 1, 32, 1, 15,   1.0),
    ("PreLBFGS(15cg) + BOS(H64)", 2, 1, 64, 1, 15,   1.0),
    ("PreLBFGS(15cg) + Hyb(k4)",  2, 2, 32, 4, 15,   1.0),
]


def run_suite_instance(name, n, tail, head, cap, anchor, b, ref_label, scale_norm,
                       stop_l1, max_iters=200, cg_iters=50):
    m = len(tail)
    print(f"\n{'='*106}")
    print(f"INSTANCE: {name} | n={n:,}, m={m:,} | {ref_label} | stop_L1={stop_l1:.2f}")
    print(f"{'-'*106}")
    print(f"{'Method':<27} | {'Iters':>5} | {'St':>3} | {'Wall(ms)':>8} | {'Dir(ms)':>7} | {'Scan(ms)':>8} | {'ms/Sc':>5} | {'Def_L1/S':>9} | {'Gain(gm/min)':>14}")
    print(f"{'-'*106}")

    for label, om, sm, H, hk, cg_ov, mult in CONFIGS:
        mi = int(max_iters * mult)
        cg = cg_iters if cg_ov is None else cg_ov
        res, _, _ = call_v2(
            n, tail, head, cap, anchor, b,
            outer_mode=om, search_mode=sm, H_blocks=H, hybrid_k=hk,
            lbfgs_mem=15, max_iters=mi, cg_iters=cg, cg_rtol=1e-2,
            active_eps=1e-3, stop_def_l1=stop_l1, audit=0
        )
        gm_str = "-"
        if sm == 1:
            ra, _, _ = call_v2(
                n, tail, head, cap, anchor, b,
                outer_mode=om, search_mode=sm, H_blocks=H, hybrid_k=hk,
                lbfgs_mem=15, max_iters=min(15, mi), cg_iters=cg, cg_rtol=1e-2,
                active_eps=1e-3, stop_def_l1=stop_l1, audit=1
            )
            gm_str = f"{ra.avg_gain_ratio:5.2f}x/{ra.min_gain_ratio:5.3f}"
        st_s = "OK" if res.status == 0 else ("CUT" if res.status == 2 else "MAX")
        rel_def = res.final_def_l1 / max(1.0, scale_norm)
        ms_per_sc = res.total_scan_ms / max(1, res.iters)
        print(f"{label:<27} | {res.iters:5d} | {st_s:>3} | {res.wall_ms:8.1f} | {res.total_dir_ms:7.1f} | {res.total_scan_ms:8.1f} | {ms_per_sc:5.2f} | {rel_def:9.2e} | {gm_str:>14}")


def main():
    print("==========================================================================================================")
    print("  BENCHMARK V2: Exact-Domination Block-OrderShare(H=32,64) + L-BFGS / Preconditioned L-BFGS")
    print("==========================================================================================================")

    # 1. 3D Vision Grid L=30
    n, tail, head, cap, s, t = gen_3d_vision_grid(30, seed=42, multiscale=False)
    fmax, dms = solve_dinic(n, tail, head, cap, s, t)
    b = np.zeros(n); b[s] = fmax; b[t] = -fmax
    run_suite_instance("3D-Vision-Grid-L30", n, tail, head, cap, np.zeros(len(tail)), b,
                       f"SciPy Dinic: {dms:.1f} ms (F={fmax:,})", float(fmax),
                       max(0.5, 1e-3 * fmax), max_iters=150, cg_iters=40)

    # 2. 3D Multi-Scale 1e4 L=20
    n, tail, head, cap, s, t = gen_3d_vision_grid(20, seed=7, multiscale=True)
    fmax, dms = solve_dinic(n, tail, head, cap, s, t)
    b = np.zeros(n); b[s] = fmax; b[t] = -fmax
    run_suite_instance("3D-MultiScale-1e4-L20", n, tail, head, cap, np.zeros(len(tail)), b,
                       f"SciPy Dinic: {dms:.1f} ms (F={fmax:,})", float(fmax),
                       max(0.5, 1e-3 * fmax), max_iters=200, cg_iters=50)

    # 3. DIMACS GENRMF 12x30 & 15x40
    for (a, bf) in ((12, 30), (15, 40)):
        n, tail, head, cap, s, t = gen_dimacs_genrmf(a, bf, c_max=1000, seed=42)
        fmax, dms = solve_dinic(n, tail, head, cap, s, t)
        b = np.zeros(n); b[s] = fmax; b[t] = -fmax
        run_suite_instance(f"DIMACS-GENRMF-{a}x{bf}", n, tail, head, cap, np.zeros(len(tail)), b,
                           f"SciPy Dinic: {dms:.1f} ms (F={fmax:,})", float(fmax),
                           max(0.5, 1e-3 * fmax), max_iters=200, cg_iters=50)

    # 4. DOTmark-Style OT 64x64 (with HiGHS) & 128x128
    for L, do_highs in ((64, True), (128, False)):
        n, tail, head, cap, anchor, b, costs, T_ = gen_2d_beckmann_ot(L, T=200.0)
        b_l1 = float(np.sum(np.abs(b)))
        ref = "HiGHS: skipped"
        if do_highs:
            t0 = time.perf_counter()
            m = len(tail)
            rows = np.concatenate([tail, head])
            cols = np.concatenate([np.arange(m), np.arange(m)])
            vals = np.concatenate([np.ones(m), -np.ones(m)])
            A_eq = sparse.csc_matrix((vals, (rows, cols)), shape=(n, m))
            lp = linprog(c=costs, A_eq=A_eq[:-1], b_eq=b[:-1], bounds=(0, 2000.0), method="highs")
            hms = (time.perf_counter() - t0) * 1000.0
            ref = f"HiGHS LP: {hms:.1f} ms (opt={lp.fun:.1f})"
        run_suite_instance(f"DOTmark-OT-{L}x{L}", n, tail, head, cap, anchor, b,
                           ref, b_l1, 1e-3 * b_l1, max_iters=250, cg_iters=50)

    # 5. Adversarial Staggered Chain
    n, tail, head, cap, s, t = gen_adversarial_chain_bridge(num_blocks=500, seed=42)
    fmax, dms = solve_dinic(n, tail, head, cap, s, t)
    b = np.zeros(n); b[s] = fmax; b[t] = -fmax
    run_suite_instance("Adversarial-Chain-500blk", n, tail, head, cap, np.zeros(len(tail)), b,
                       f"SciPy Dinic: {dms:.1f} ms (F={fmax:,})", float(fmax),
                       0.5, max_iters=250, cg_iters=50)


if __name__ == "__main__":
    main()
