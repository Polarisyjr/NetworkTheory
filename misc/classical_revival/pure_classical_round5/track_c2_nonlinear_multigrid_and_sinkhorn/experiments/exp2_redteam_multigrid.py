"""
Part I Experiment 2: Hostile Red-Team & Exact Scaling Law Audit of Brandt Nonlinear FAS
and Notay AMG-K-Newton.

Tests:
  1. Exact asymptotic scaling on CompactRC(16..128) and NestedDiamond(16..128) (with high cycle budget).
  2. Hostile Adversary R1: BalancedUniformCut(k) — ALL edges cap 1 (blind initial weights w(0)=1),
     hidden min-cut buried at distance D from s and t inside a ladder of uniform blocks.
  3. Hostile Adversary R2: ExpanderBridge(n=128..1024, d=6) — two random 6-regular expanders
     joined by a sparse cut (attacks AMG coarsening & operator complexity!).
  4. Hostile Adversary R3: BraessCascade(k=8..64) — chain of k directed Braess diamonds with
     high-capacity cross-chords causing competing saturations and sign reversals.
  5. Exact measurement of Operator Complexity (sum m_l / m_0) and Cut-Discovery vs Flow-Convergence WU!
"""

import math
import time
import numpy as np

from flow_benchmarks import (
    exact_max_flow,
    build_graph_arrays,
    dual_eval,
    build_compact_rc_ladder,
    build_nested_diamond,
    build_3d_grid,
)
from exp1_nonlinear_multigrid_fas import (
    run_direct_newton,
    coarsen_minty_graph,
)
from exp1b_fas_kcycle_and_smoothed import (
    run_fas_k,
    run_amg_k_newton,
)


# ---------------------------------------------------------------------------
# Hostile Anti-Multigrid Adversaries
# ---------------------------------------------------------------------------
def build_balanced_uniform_cut(k, block_len=8):
    """
    Adversary R1: ALL edges have IDENTICAL capacity 1.0 (so w(0) is 100% uniform!).
    Structure: Two dense-ish grid blocks (left & right, width W=2k, length block_len)
    joined in the MIDDLE by a narrow bridge of k parallel paths of length 2k!
    Min-cut = k (buried at midpoint, far from both s and t).
    """
    edges = []
    W = max(4, k + 2)
    s, t = 0, 1
    next_v = 2

    # Left grid: block_len layers of W vertices
    L_layers = []
    for _ in range(block_len):
        layer = list(range(next_v, next_v + W))
        next_v += W
        L_layers.append(layer)
    for v in L_layers[0]:
        edges.append((s, v, 1.0))
        edges.append((s, v, 1.0))  # cap 2 from s? Keep ALL edges cap 1 via 2 parallel or just W >= 2k
    # Actually let's use W = 2*k so EVERY single edge has strictly unit capacity 1.0!
    edges = []
    W = 2 * k
    next_v = 2
    L_layers = []
    for _ in range(block_len):
        layer = list(range(next_v, next_v + W))
        next_v += W
        L_layers.append(layer)
    for v in L_layers[0]:
        edges.append((s, v, 1.0))
    for i in range(block_len - 1):
        for j in range(W):
            edges.append((L_layers[i][j], L_layers[i + 1][j], 1.0))
            edges.append((L_layers[i][j], L_layers[i + 1][(j + 1) % W], 1.0))

    # Right grid: block_len layers of W vertices
    R_layers = []
    for _ in range(block_len):
        layer = list(range(next_v, next_v + W))
        next_v += W
        R_layers.append(layer)
    for i in range(block_len - 1):
        for j in range(W):
            edges.append((R_layers[i][j], R_layers[i + 1][j], 1.0))
            edges.append((R_layers[i][j], R_layers[i + 1][(j + 1) % W], 1.0))
    for v in R_layers[-1]:
        edges.append((v, t, 1.0))

    # Narrow bridge in the middle: k parallel unit-cap paths of length k (buried min-cut = k!)
    for j in range(k):
        prev = L_layers[-1][2 * j]
        for _ in range(k - 1):
            v = next_v
            next_v += 1
            edges.append((prev, v, 1.0))
            prev = v
        edges.append((prev, R_layers[0][2 * j], 1.0))

    return next_v, edges, s, t


def build_expander_bridge(n_half, d=6, cut_size=8, seed=123):
    """
    Adversary R2: Two random d-regular directed expanders of size n_half each,
    joined by `cut_size` bridge edges of cap 1. Every edge cap 1 (except s->G1, G2->t).
    Attacks AMG coarsening (fill-in / operator complexity blowup on non-geometric expanders!).
    """
    rng = np.random.RandomState(seed)
    s, t = 0, 1
    g1 = np.arange(2, 2 + n_half)
    g2 = np.arange(2 + n_half, 2 + 2 * n_half)
    n = 2 + 2 * n_half
    edges = []

    # Random d-regular-like directed edges inside G1 and G2 (using random permutations!)
    for group in (g1, g2):
        for _ in range(d):
            perm = rng.permutation(group)
            for u, v in zip(group, perm):
                if u != v:
                    edges.append((int(u), int(v), 1.0))

    # Connect s to 2*cut_size vertices in G1, and 2*cut_size vertices in G2 to t
    for i in range(min(n_half, 2 * cut_size)):
        edges.append((s, int(g1[i]), 1.0))
        edges.append((int(g2[i]), t, 1.0))

    # Bridge of cut_size edges from G1 to G2 (min-cut = cut_size!)
    b1 = rng.choice(g1, size=cut_size, replace=False)
    b2 = rng.choice(g2, size=cut_size, replace=False)
    for u, v in zip(b1, b2):
        edges.append((int(u), int(v), 1.0))

    return n, edges, s, t


def build_braess_cascade(k):
    """
    Adversary R3: Chain of k directed Braess diamonds with asymmetric capacities &
    high-capacity cross-chords (a_i -> b_i of cap k) creating competing saturated
    paths and non-monotone potential jumps.
    """
    edges = []
    s = 0
    next_v = 1
    cur = s
    for i in range(k):
        a = next_v
        b = next_v + 1
        nxt = next_v + 2
        next_v += 3
        # Upper path: cur -> a (cap 1, len 1), a -> nxt (cap 2, len 2)
        m1 = next_v
        next_v += 1
        edges.append((cur, a, 1.0))
        edges.append((a, m1, 2.0))
        edges.append((m1, nxt, 2.0))
        # Lower path: cur -> b (cap 2, len 2), b -> nxt (cap 1, len 1)
        m2 = next_v
        next_v += 1
        edges.append((cur, m2, 2.0))
        edges.append((m2, b, 2.0))
        edges.append((b, nxt, 1.0))
        # High-capacity Braess cross-chord a -> b (cap 10) AND weak reverse chord b -> a (cap 0.5)
        edges.append((a, b, 10.0))
        edges.append((b, a, 0.5))
        cur = nxt
    t = cur
    return next_v, edges, s, t


def measure_operator_complexity(n, edges, s, t):
    """Compute AMG operator complexity = (sum_l m_l) / m_0 under initial capacity weights."""
    u_arr, v_arr, caps, _ = build_graph_arrays(n, edges)
    m0 = len(u_arr)
    tot_m = m0
    cur_n, cur_u, cur_v, cur_c, cur_s, cur_t = n, u_arr, v_arr, caps, s, t
    levels = 1
    while cur_n > 24 and levels < 16:
        agg, n_c, u_c, v_c, c_c, s_c, t_c = coarsen_minty_graph(
            cur_n, cur_u, cur_v, cur_c, cur_c, cur_s, cur_t, double_pass=True, theta=0.25
        )
        if n_c >= int(0.88 * cur_n) or len(u_c) == 0:
            break
        tot_m += len(u_c)
        cur_n, cur_u, cur_v, cur_c, cur_s, cur_t = n_c, u_c, v_c, c_c, s_c, t_c
        levels += 1
    return tot_m / max(1, m0), levels


def fmt(v, flt=False):
    if v is None:
        return "FAIL"
    return f"{v:.0f}" if flt else f"{v}"


def main():
    cases = [
        # Part A: Exact Asymptotic Scaling on Killer Ladder / NestedDiamond (higher budget!)
        ("CompactRC(16)", build_compact_rc_ladder(16), 160),
        ("CompactRC(32)", build_compact_rc_ladder(32), 160),
        ("CompactRC(64)", build_compact_rc_ladder(64), 160),
        ("CompactRC(96)", build_compact_rc_ladder(96), 160),
        ("NestedDiamond(16)", build_nested_diamond(16), 160),
        ("NestedDiamond(32)", build_nested_diamond(32), 160),
        ("NestedDiamond(64)", build_nested_diamond(64), 160),
        ("NestedDiamond(96)", build_nested_diamond(96), 160),
        # Part B: Hostile Anti-Multigrid Adversaries!
        ("UniformCut(k=4)", build_balanced_uniform_cut(4), 120),
        ("UniformCut(k=8)", build_balanced_uniform_cut(8), 120),
        ("UniformCut(k=12)", build_balanced_uniform_cut(12), 120),
        ("UniformCut(k=16)", build_balanced_uniform_cut(16), 120),
        ("ExpBridge(64)", build_expander_bridge(64, d=6, cut_size=8), 100),
        ("ExpBridge(128)", build_expander_bridge(128, d=6, cut_size=8), 100),
        ("ExpBridge(256)", build_expander_bridge(256, d=6, cut_size=8), 100),
        ("ExpBridge(512)", build_expander_bridge(512, d=6, cut_size=8), 100),
        ("BraessCasc(8)", build_braess_cascade(8), 120),
        ("BraessCasc(16)", build_braess_cascade(16), 120),
        ("BraessCasc(32)", build_braess_cascade(32), 120),
        ("BraessCasc(64)", build_braess_cascade(64), 120),
    ]

    hdr = (
        f"{'Instance':18s} {'n':>5s} {'m':>5s} {'F*':>5s} {'OpC':>5s} | "
        f"{'Newt(F/T)':>9s} | "
        f"{'FAS-Vsm(C/F/T)[WU]':>19s} | "
        f"{'FAS-Ksm(C/F/T)[WU]':>19s} | "
        f"{'AMG-K-Newt(F)[WU,cg]':>21s}"
    )
    print(hdr)
    print("-" * len(hdr))

    for name, (n, edges, s, t), max_c in cases:
        t0 = time.time()
        F_star = exact_max_flow(n, edges, s, t)
        opc, _lvls = measure_operator_complexity(n, edges, s, t)

        r_newt = run_direct_newton(n, edges, s, t, F_star, max_iters=100)
        r_vsm = run_fas_k(n, edges, s, t, F_star, k_calls=1, double_pass=True, smooth_p=True, max_cycles=max_c)
        r_ksm = run_fas_k(n, edges, s, t, F_star, k_calls=2, double_pass=True, smooth_p=True, max_cycles=min(max_c, 100))
        r_amgk = run_amg_k_newton(n, edges, s, t, F_star, max_iters=80)

        s_newt = f"{fmt(r_newt['flow'])}/{fmt(r_newt['tight'])}"
        s_vsm = f"{fmt(r_vsm['cut_c'])}/{fmt(r_vsm['flow_c'])}/{fmt(r_vsm['tight_c'])}[{fmt(r_vsm['flow_wu'], True)}]"
        s_ksm = f"{fmt(r_ksm['cut_c'])}/{fmt(r_ksm['flow_c'])}/{fmt(r_ksm['tight_c'])}[{fmt(r_ksm['flow_wu'], True)}]"
        s_amgk = f"{fmt(r_amgk['flow_i'])}[{fmt(r_amgk['flow_wu'], True)},{r_amgk['cg_avg']:.1f}]"

        dt = time.time() - t0
        print(
            f"{name:18s} {n:5d} {len(edges):5d} {F_star:5.0f} {opc:5.2f} | "
            f"{s_newt:>9s} | {s_vsm:>19s} | {s_ksm:>19s} | {s_amgk:>21s}  ({dt:.1f}s)",
            flush=True,
        )


if __name__ == "__main__":
    main()
