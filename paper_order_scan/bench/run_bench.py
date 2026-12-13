#!/usr/bin/env python3
"""Large-scale sparse benchmark: 1D Exact Line Search vs O(m log m) Full-Order Non-Uniform Line Search."""
import ctypes
import time
import math
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import maximum_flow
from scipy.optimize import linprog

LIB_PATH = "/mnt/raid0/Jirong/icml/TCS_Network/flow_order_bench/liborder_share.so"
lib = ctypes.CDLL(LIB_PATH)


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


lib.run_dual_solver.argtypes = [
    ctypes.c_int, ctypes.c_int,
    ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(BenchResult),
]
lib.run_dual_solver.restype = None


def call_solver(n, tail, head, cap, anchor, b, method, max_iters=300, cg_iters=40,
                cg_rtol=1e-2, active_eps=1e-3, stop_def_l1=1e-2, stop_phi=-1e300,
                audit=0):
    m = len(tail)
    tail_c = np.ascontiguousarray(tail, dtype=np.int32)
    head_c = np.ascontiguousarray(head, dtype=np.int32)
    cap_c = np.ascontiguousarray(cap, dtype=np.float64)
    anc_c = np.ascontiguousarray(anchor, dtype=np.float64)
    b_c = np.ascontiguousarray(b, dtype=np.float64)
    out_p = np.zeros(n, dtype=np.float64)
    out_y = np.zeros(m, dtype=np.float64)
    res = BenchResult()
    lib.run_dual_solver(
        n, m,
        tail_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        head_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        cap_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        anc_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        b_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        method, max_iters, cg_iters, cg_rtol,
        active_eps, stop_def_l1, stop_phi, audit,
        out_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_y.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(res),
    )
    return res, out_p, out_y


def solve_dinic(n, tail, head, cap, s, t):
    t0 = time.perf_counter()
    G = sparse.csr_matrix((cap.astype(np.int64), (tail, head)), shape=(n, n))
    res = maximum_flow(G, s, t)
    ms = (time.perf_counter() - t0) * 1000.0
    return int(res.flow_value), ms


# ---------- Benchmark Generators ----------

def gen_3d_vision_grid(L, seed=42, multiscale=False):
    """3D grid LxLxL with face-to-face s/t (x=0 -> x=L-1) and non-uniform capacities."""
    rng = np.random.default_rng(seed)
    # Vertex 0 = super-source, Vertex 1 = super-sink, interior = 2 .. 2+L^3-1
    N_int = L * L * L
    n = 2 + N_int
    tails, heads, caps = [], [], []

    def vid(x, y, z):
        return 2 + (x * L + y) * L + z

    # Smooth spatial field simulating 3D image/voxel segmentation boundary
    xs, ys, zs = np.meshgrid(np.linspace(-1, 1, L), np.linspace(-1, 1, L), np.linspace(-1, 1, L), indexing='ij')
    field = np.exp(-3.0 * ((xs - 0.1) ** 2 + (ys + 0.2) ** 2 + zs ** 2))
    field += 0.7 * np.exp(-4.0 * ((xs + 0.4) ** 2 + (ys - 0.3) ** 2 + (zs - 0.2) ** 2))

    # Forward x-edges, bidirectional y/z edges
    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = vid(x, y, z)
                if x + 1 < L:
                    v = vid(x + 1, y, z)
                    if multiscale:
                        scale = 10 ** rng.integers(0, 4)
                        c = int(max(1, rng.integers(1, 10) * scale))
                    else:
                        c = int(max(1, round(10 + 90 * abs(field[x, y, z] - field[x + 1, y, z]) + rng.integers(1, 30))))
                    tails.append(u); heads.append(v); caps.append(c)
                if y + 1 < L:
                    v = vid(x, y + 1, z)
                    c = int(max(1, rng.integers(1, 40)))
                    tails.append(u); heads.append(v); caps.append(c)
                    tails.append(v); heads.append(u); caps.append(c)
                if z + 1 < L:
                    v = vid(x, y, z + 1)
                    c = int(max(1, rng.integers(1, 40)))
                    tails.append(u); heads.append(v); caps.append(c)
                    tails.append(v); heads.append(u); caps.append(c)

    # Source face x=0, sink face x=L-1
    big_cap = 100000 if multiscale else 500
    for y in range(L):
        for z in range(L):
            tails.append(0); heads.append(vid(0, y, z)); caps.append(big_cap)
            tails.append(vid(L - 1, y, z)); heads.append(1); caps.append(big_cap)

    return n, np.array(tails, np.int32), np.array(heads, np.int32), np.array(caps, np.float64), 0, 1


def gen_dimacs_genrmf(a, b_frames, c_max=1000, seed=42):
    """DIMACS GENRMF: b_frames of a x a grids with random-permutation inter-frame edges."""
    rng = np.random.default_rng(seed)
    frame_sz = a * a
    n = a * a * b_frames
    tails, heads, caps = [], [], []
    # High-capacity in-frame 2D grids (bidirectional)
    in_cap = c_max * a * a // 2
    for f in range(b_frames):
        base = f * frame_sz
        for r in range(a):
            for c in range(a):
                u = base + r * a + c
                if c + 1 < a:
                    v = base + r * a + (c + 1)
                    tails.extend([u, v]); heads.extend([v, u]); caps.extend([in_cap, in_cap])
                if r + 1 < a:
                    v = base + (r + 1) * a + c
                    tails.extend([u, v]); heads.extend([v, u]); caps.extend([in_cap, in_cap])
        # Inter-frame random permutation edges with capacities in [1, c_max]
        if f + 1 < b_frames:
            perm = rng.permutation(frame_sz)
            nxt = (f + 1) * frame_sz
            cs = rng.integers(1, c_max + 1, size=frame_sz)
            for i in range(frame_sz):
                tails.append(base + i)
                heads.append(nxt + int(perm[i]))
                caps.append(int(cs[i]))
    s = 0
    t = n - 1
    return n, np.array(tails, np.int32), np.array(heads, np.int32), np.array(caps, np.float64), s, t


def gen_2d_beckmann_ot(L, T=200.0, seed=42):
    """DOTmark-style 2D Grid Beckmann Optimal Transport (regularized min-cost flow).
    min sum_e c_e f_e + (1/(2T)) ||f||^2  s.t. Df = b, 0 <= f <= u.
    Equivalently: min 0.5 ||f - (-T c)||^2  s.t. Df = b, 0 <= f <= u.
    """
    n = L * L
    xs, ys = np.meshgrid(np.linspace(0, 1, L), np.linspace(0, 1, L), indexing='ij')
    mu0 = np.exp(-35.0 * ((xs - 0.25) ** 2 + (ys - 0.30) ** 2)) + 0.6 * np.exp(-45.0 * ((xs - 0.30) ** 2 + (ys - 0.75) ** 2))
    mu1 = np.exp(-35.0 * ((xs - 0.75) ** 2 + (ys - 0.70) ** 2)) + 0.8 * np.exp(-40.0 * ((xs - 0.70) ** 2 + (ys - 0.25) ** 2))
    # Normalize to total mass = 1000.0
    mu0 = 1000.0 * mu0.ravel() / mu0.sum()
    mu1 = 1000.0 * mu1.ravel() / mu1.sum()
    b = mu0 - mu1
    b -= b.mean()  # exact zero sum

    tails, heads, caps, costs = [], [], [], []
    # Non-uniform edge traversal cost (simulating obstacle / metric terrain)
    terrain = 1.0 + 3.0 * np.exp(-25.0 * ((xs - 0.5) ** 2 + (ys - 0.5) ** 2))
    for r in range(L):
        for c in range(L):
            u = r * L + c
            if c + 1 < L:
                v = r * L + (c + 1)
                cost = 0.5 * (terrain[r, c] + terrain[r, c + 1])
                tails.extend([u, v]); heads.extend([v, u])
                caps.extend([2000.0, 2000.0]); costs.extend([cost, cost])
            if r + 1 < L:
                v = (r + 1) * L + c
                cost = 0.5 * (terrain[r, c] + terrain[r + 1, c])
                tails.extend([u, v]); heads.extend([v, u])
                caps.extend([2000.0, 2000.0]); costs.extend([cost, cost])

    tails = np.array(tails, np.int32)
    heads = np.array(heads, np.int32)
    caps = np.array(caps, np.float64)
    costs = np.array(costs, np.float64)
    anchor = -T * costs
    return n, tails, heads, caps, anchor, b, costs, T


def gen_adversarial_chain_bridge(num_blocks=200, rung_len=20, seed=42):
    """Hard staggered bottleneck chain (adversarial stress test for simple directions)."""
    rng = np.random.default_rng(seed)
    # Two rails with alternating forward/backward shortcuts and heterogeneous capacities
    n = 2 + num_blocks * 4
    tails, heads, caps = [], [], []
    s, t = 0, 1
    prev_a, prev_b = s, s
    for k in range(num_blocks):
        a = 2 + 4 * k
        b_v = a + 1
        c_v = a + 2
        d_v = a + 3
        cap_main = int(rng.integers(5, 50))
        cap_tiny = int(rng.integers(1, 4))
        cap_huge = int(rng.integers(200, 1000))
        tails.extend([prev_a, prev_b, a, b_v, a, b_v, c_v, d_v])
        heads.extend([a,      b_v,    c_v, d_v, d_v, c_v, d_v, c_v])
        caps.extend( [cap_main, cap_huge, cap_tiny, cap_main, cap_main, cap_tiny, cap_huge, cap_tiny])
        prev_a, prev_b = c_v, d_v
    tails.extend([prev_a, prev_b]); heads.extend([t, t]); caps.extend([1000, 1000])
    return n, np.array(tails, np.int32), np.array(heads, np.int32), np.array(caps, np.float64), s, t


# ---------- Runners ----------

METHODS = [
    (0, "GD + 1D-LS", 40),
    (1, "GD + OrderShare", 40),
    (4, "UnwLap-PCG + 1D-LS", None),
    (5, "UnwLap-PCG + OrderShare", None),
    (2, "ActLap-PCG + 1D-LS", None),
    (3, "ActLap-PCG + OrderShare", None),
    (6, "ActLap-PCG + BestOS", None),
]


def run_maxflow_instance(name, n, tail, head, cap, s, t, max_iters=200, cg_iters=40, active_eps=1e-3):
    m = len(tail)
    fmax, dinic_ms = solve_dinic(n, tail, head, cap, s, t)
    b = np.zeros(n, dtype=np.float64)
    b[s] = float(fmax)
    b[t] = -float(fmax)
    anchor = np.zeros(m, dtype=np.float64)
    stop_l1 = max(0.5, 1e-3 * fmax)
    print(f"\n{'='*100}")
    print(f"INSTANCE: {name} | n={n:,}, m={m:,}, F_max={fmax:,} | SciPy Dinic: {dinic_ms:.1f} ms | stop_L1={stop_l1:.2f}")
    print(f"{'-'*100}")
    print(f"{'Method':<26} | {'Iters':>5} | {'St':>3} | {'Wall(ms)':>9} | {'Dir(ms)':>8} | {'Scan(ms)':>8} | {'Def_L1/F':>10} | {'GainRat(gm/min)':>16}")
    print(f"{'-'*100}")

    results = {}
    for mid, mname, cap_it in METHODS:
        mi = cap_it if cap_it is not None else max_iters
        res, _, _ = call_solver(
            n, tail, head, cap, anchor, b,
            method=mid, max_iters=mi, cg_iters=cg_iters,
            cg_rtol=1e-2, active_eps=active_eps, stop_def_l1=stop_l1, audit=0
        )
        gm_str = "-"
        if mid in (1, 3, 5, 6):
            res_aud, _, _ = call_solver(
                n, tail, head, cap, anchor, b,
                method=mid, max_iters=min(15, mi), cg_iters=cg_iters,
                cg_rtol=1e-2, active_eps=active_eps, stop_def_l1=stop_l1, audit=1
            )
            gm_str = f"{res_aud.avg_gain_ratio:6.2f}x / {res_aud.min_gain_ratio:5.3f}"
        st_s = "OK" if res.status == 0 else ("CUT" if res.status == 2 else "MAX")
        rel_def = res.final_def_l1 / max(1.0, float(fmax))
        print(f"{mname:<26} | {res.iters:5d} | {st_s:>3} | {res.wall_ms:9.1f} | {res.total_dir_ms:8.1f} | {res.total_scan_ms:8.1f} | {rel_def:10.2e} | {gm_str:>16}")
        results[mid] = res
    return results, fmax, dinic_ms


def run_ot_instance(name, L, T=200.0, max_iters=250, cg_iters=40, active_eps=1e-3, run_highs=False):
    n, tail, head, cap, anchor, b, costs, T_ = gen_2d_beckmann_ot(L, T=T)
    m = len(tail)
    b_l1 = float(np.sum(np.abs(b)))
    stop_l1 = 1e-3 * b_l1

    highs_str = "N/A"
    if run_highs:
        t0 = time.perf_counter()
        rows = np.concatenate([tail, head])
        cols = np.concatenate([np.arange(m), np.arange(m)])
        vals = np.concatenate([np.ones(m), -np.ones(m)])
        A_eq = sparse.csc_matrix((vals, (rows, cols)), shape=(n, m))
        lp = linprog(c=costs, A_eq=A_eq[:-1], b_eq=b[:-1], bounds=(0, 2000.0), method="highs")
        highs_ms = (time.perf_counter() - t0) * 1000.0
        highs_str = f"{highs_ms:.1f} ms (opt={lp.fun:.2f})" if lp.success else "FAIL"

    print(f"\n{'='*100}")
    print(f"OT-MCF: {name} | n={n:,}, m={m:,}, T={T}, ||b||_1={b_l1:.1f} | HiGHS LP: {highs_str} | stop_L1={stop_l1:.3f}")
    print(f"{'-'*100}")
    print(f"{'Method':<26} | {'Iters':>5} | {'St':>3} | {'Wall(ms)':>9} | {'Dir(ms)':>8} | {'Scan(ms)':>8} | {'Def_L1/b':>10} | {'GainRat(gm/min)':>16}")
    print(f"{'-'*100}")

    for mid, mname, cap_it in METHODS:
        mi = cap_it if cap_it is not None else max_iters
        res, _, y_out = call_solver(
            n, tail, head, cap, anchor, b,
            method=mid, max_iters=mi, cg_iters=cg_iters,
            cg_rtol=1e-2, active_eps=active_eps, stop_def_l1=stop_l1, audit=0
        )
        gm_str = "-"
        if mid in (1, 3, 5, 6):
            res_aud, _, _ = call_solver(
                n, tail, head, cap, anchor, b,
                method=mid, max_iters=min(15, mi), cg_iters=cg_iters,
                cg_rtol=1e-2, active_eps=active_eps, stop_def_l1=stop_l1, audit=1
            )
            gm_str = f"{res_aud.avg_gain_ratio:6.2f}x / {res_aud.min_gain_ratio:5.3f}"
        st_s = "OK" if res.status == 0 else ("CUT" if res.status == 2 else "MAX")
        rel_def = res.final_def_l1 / b_l1
        print(f"{mname:<26} | {res.iters:5d} | {st_s:>3} | {res.wall_ms:9.1f} | {res.total_dir_ms:8.1f} | {res.total_scan_ms:8.1f} | {rel_def:10.2e} | {gm_str:>16}")


def main():
    print("====================================================================================================")
    print("  PILOT LARGE-SCALE BENCHMARK: 1D Exact Line Search vs O(m log m) Full-Order Non-Uniform Search")
    print("====================================================================================================")

    # Suite 1: 3D Vision Grids (L=20, 30)
    for L in (20, 30):
        n, tail, head, cap, s, t = gen_3d_vision_grid(L, seed=42, multiscale=False)
        run_maxflow_instance(f"3D-Vision-Grid-L{L}", n, tail, head, cap, s, t, max_iters=150, cg_iters=40)

    # Suite 1b: Multi-Scale 3D Grid (10^4 capacity ratios!)
    n, tail, head, cap, s, t = gen_3d_vision_grid(20, seed=7, multiscale=True)
    run_maxflow_instance("3D-MultiScale-1e4-L20", n, tail, head, cap, s, t, max_iters=200, cg_iters=50)

    # Suite 2: DIMACS GENRMF
    for (a, bf) in ((12, 30), (15, 40)):
        n, tail, head, cap, s, t = gen_dimacs_genrmf(a, bf, c_max=1000, seed=42)
        run_maxflow_instance(f"DIMACS-GENRMF-{a}x{bf}", n, tail, head, cap, s, t, max_iters=200, cg_iters=50)

    # Suite 3: 2D Grid Beckmann Optimal Transport (Min-Cost Flow)
    run_ot_instance("DOTmark-Style-OT-64x64", 64, T=200.0, max_iters=200, cg_iters=50, run_highs=True)
    run_ot_instance("DOTmark-Style-OT-128x128", 128, T=200.0, max_iters=200, cg_iters=60, run_highs=False)

    # Suite 4: Adversarial Staggered Bottleneck Chain
    n, tail, head, cap, s, t = gen_adversarial_chain_bridge(num_blocks=500, seed=42)
    run_maxflow_instance("Adversarial-Chain-500blk", n, tail, head, cap, s, t, max_iters=200, cg_iters=50)


if __name__ == "__main__":
    main()
