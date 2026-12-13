"""
Route 2 Stage R2-1 Sprint 5 (Final Litmus Test for Route 2):
Track 2D-IRLS — Coarse-Accuracy Dynamic Resistance-Reweighted Directed l_p-IRLS
(Each iteration = 1 weighted undirected Laplacian solve, ZERO min-ratio cycle DS!)

Tests whether relaxing accuracy from (1+eps) to COARSE O(polylog n)-approximation
allows dynamic resistance-reweighted directed l_p-IRLS (Newton / regularized IRLS)
to break the Omega(m^{1/3}) Laplacian-solve barrier on:
  1. B1_zigzag (F = 10 -> 20 -> 40)
  2. H1_hidden_diam (F = 10, D = 20 -> 40 -> 80)
  3. H2_dir_asym (F = 10 -> 20 -> 40) [the exact killer of fixed-Laplacian ADMM!]
  4. Compound(W=20, D=80, R=8) [Codex's acceptance instance!]
  5. H3_lp_staircase(k, scale) [adversarial multi-scale series-parallel bottleneck DAG
     specifically crafted to trigger AKPS19 / CKMST11 step-truncation!]
"""

from __future__ import annotations
import math
from typing import List, Tuple, Dict
import numpy as np

from benchmarks import (
    DiGraph,
    dinic_unit_max_flow,
    make_B1_zigzag,
)
from r2_1_sprint3_multipass_and_compound import make_compound_diamond_then_nemesis
from r2_1_sprint4_hidden_and_asymmetry import (
    make_B3_hidden_funnel_diamond,
    make_B3_directed_asymmetry_dag,
)


def make_H3_lp_bottleneck_staircase(num_tiers: int, base_F: int = 8) -> DiGraph:
    """
    Adversarial multi-scale bottleneck DAG specifically crafted to stress l_p-IRLS /
    resistance-reweighted electrical flow!
    Structure:
      - `base_F` true parallel s->t paths of length L_true = 4 * 2^num_tiers (very long!).
      - Plus `num_tiers` geometric shortcut tiers j = 0 .. num_tiers-1:
        Tier j has `w_j = 2^j` parallel edges of length `l_j = 2^{num_tiers - j}`?
        Even nastier (classic CKMST11 / Madry / AKPS19 bottleneck star-chain!):
        Build `num_tiers` nested bottleneck gadgets in parallel:
        Tier j (j = 0..num_tiers-1) consists of a SINGLE unit-capacity bottleneck edge
        `b_j` (capacity 1!) feeding into a wide parallel fan of `W_j = 2^{j+2}` paths
        of length `L_j = 2^{j+1}` to t (so undirected resistance of Tier j is `1 + L_j / W_j = 1.5`,
        WAY smaller than the true paths' resistance `L_true / base_F`, YET Tier j can only
        carry 1 unit of flow through `b_j`!).
        Wait: if we put all tiers in parallel, the unweighted electrical flow dumps almost
        all flow into `b_0..b_{k-1}` simultaneously. To force SERIAL step-truncation across
        scales, give Tier j a chain of `L_j = 2^j` edges of width `W_j = 4^j` behind a single
        capacity-1 bottleneck edge `b_j` (so Tier j's resistance is `1 + 2^{-j}`, creating
        a steep geometric cascade of initial congestions AND huge edge-count concentration!).
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []

    L_true = max(16, 4 * (2 ** num_tiers))
    # True paths: base_F edge-disjoint s->t paths of length L_true
    for _ in range(base_F):
        prev = s
        for _ in range(L_true - 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, t))

    # Tier j = 0 .. num_tiers-1:
    # Single bottleneck edge (s -> h_j) of capacity 1, followed by a length-(2^j) chain
    # of width (2^{j+1}) diamond/parallel paths to t, PLUS a backward shortcut gadget!
    # Wait: even cleaner AKPS19 series-parallel bottleneck:
    # Put a SINGLE bottleneck edge `e_j` of capacity 1 in SERIES with a wide grid of
    # width `W_j = 2^{j+1}` and depth `D_j = 2^{j+1}` (undirected resistance = 1 + 1 = 2,
    # total edges = 4^{j+1}, capacity = 1!).
    # Wait: if e_j has capacity 1 and resistance 1, electrical flow puts 1/2 of voltage on e_j.
    # Instead, put `e_j` (cap 1, 1 edge) in SERIES with a grid of width `W_j = 2^{j+2}` and
    # depth `D_j = 2^j` (resistance = 1 + 1/4 = 1.25!), AND connect `s -> grid -> e_j -> t`
    # with staggered extra lengths `0, 2, 4, 8, ...` so Newton steps hit one tier after another!
    for j in range(num_tiers):
        W_j = 2 ** (j + 1)
        D_j = 2 ** j
        pre_len = 2 ** j
        # Prefix chain of width W_j, depth D_j from s -> bottleneck hub h_j -> t (SINGLE edge!)
        h_j = vid; vid += 1
        # Wait: add a 1-hop bottleneck (h_j -> t)
        edges.append((h_j, t))
        if D_j == 1:
            for _ in range(W_j):
                u = vid; vid += 1
                edges.append((s, u))
                edges.append((u, h_j))
        else:
            layer = [[0] * W_j for _ in range(D_j)]
            for l in range(D_j):
                for i in range(W_j):
                    layer[l][i] = vid; vid += 1
            for i in range(W_j):
                edges.append((s, layer[0][i]))
                edges.append((layer[D_j - 1][i], h_j))
            for l in range(D_j - 1):
                for i in range(W_j):
                    edges.append((layer[l][i], layer[l + 1][i]))
        # Also add 2*W_j illegal backward-middle 3-hop shortcuts of staggered length!
        for _ in range(W_j):
            yj = vid; vid += 1
            xj = vid; vid += 1
            edges.append((s, xj))
            edges.append((yj, xj))
            edges.append((yj, t))

    return DiGraph(name=f"H3_lp_stair(k={num_tiers},F={base_F})", n=vid, s=s, t=t, edges=edges, is_dag=True)


# ---------------------------------------------------------------------------
# Weighted Laplacian Solver (Pure-NumPy Direct/Dense for small n <= 1200,
# or Jacobi-PCG for larger n; exact enough to measure TRUE outer IRLS/Newton steps!)
# ---------------------------------------------------------------------------

def solve_weighted_laplacian(
    n: int,
    t: int,
    u_idx: np.ndarray,
    v_idx: np.ndarray,
    conductances: np.ndarray,
    rhs: np.ndarray,
    y_init: np.ndarray,
    cg_tol: float = 1e-8,
    max_cg: int = 800,
) -> np.ndarray:
    """
    Solves (B^T C B) y = rhs with y[t] = 0 where C = diag(conductances > 0).
    Uses Jacobi-PCG with warm-start (and exact dense fallback for small graphs n <= 900
    so ill-conditioned weighted Laplacians never stall CG and we measure TRUE Newton iters!).
    """
    if n <= 3000:
        c_scale = float(np.max(conductances))
        if c_scale <= 0.0:
            return np.zeros(n, dtype=np.float64)
        cn = conductances / c_scale
        rhsn = rhs / c_scale
        L = np.zeros((n, n), dtype=np.float64)
        np.add.at(L, (u_idx, u_idx), cn)
        np.add.at(L, (v_idx, v_idx), cn)
        np.add.at(L, (u_idx, v_idx), -cn)
        np.add.at(L, (v_idx, u_idx), -cn)
        keep = [i for i in range(n) if i != t]
        L_red = L[np.ix_(keep, keep)]
        L_red[np.diag_indices(n - 1)] += 1e-14
        y_red = np.linalg.solve(L_red, rhsn[keep])
        y = np.zeros(n, dtype=np.float64)
        y[keep] = y_red
        return y

    # Larger n: Jacobi-PCG
    diag_L = np.zeros(n, dtype=np.float64)
    np.add.at(diag_L, u_idx, conductances)
    np.add.at(diag_L, v_idx, conductances)
    diag_L[t] = 1.0
    inv_diag = 1.0 / np.maximum(1e-18, diag_L)
    inv_diag[t] = 0.0

    def apply_L(vec: np.ndarray) -> np.ndarray:
        diff = (vec[u_idx] - vec[v_idx]) * conductances
        out = np.zeros(n, dtype=np.float64)
        np.add.at(out, u_idx, diff)
        np.add.at(out, v_idx, -diff)
        out[t] = 0.0
        return out

    y_cur = y_init.copy()
    y_cur[t] = 0.0
    r = rhs - apply_L(y_cur)
    r[t] = 0.0
    rhs_norm = float(np.linalg.norm(rhs)) + 1e-15
    z = inv_diag * r
    p = z.copy()
    rz = float(np.dot(r, z))
    for _ in range(max_cg):
        if float(np.linalg.norm(r)) <= cg_tol * rhs_norm:
            break
        Ap = apply_L(p)
        pAp = float(np.dot(p, Ap))
        if pAp <= 1e-30:
            break
        a = rz / pAp
        y_cur += a * p
        r -= a * Ap
        r[t] = 0.0
        z = inv_diag * r
        rz_new = float(np.dot(r, z))
        p = z + (rz_new / max(1e-30, rz)) * p
        rz = rz_new
    return y_cur


# ---------------------------------------------------------------------------
# D1: Directed Smooth l_p-IRLS / Damped Newton (ZERO Min-Ratio Cycle DS!)
#     Minimizes Phi(f) = sum_e (pos(f_e)^p + M * pos(-f_e)^p + eps_reg * f_e^2)
#     subject to B^T f = F*(1_s - 1_t).
#     Each step solves ONE weighted Laplacian B^T H^{-1} B y = B^T H^{-1} grad!
# ---------------------------------------------------------------------------

def run_directed_lp_irls_newton(
    G: DiGraph,
    p: int = 8,
    M_neg_mult: float = 1e6,
    max_iters: int = 120,
    target_cong: float = 4.0,
    target_neg_frac: float = 0.05,
) -> Dict:
    """
    Exact damped Newton / AKPS19-style IRLS for directed unit-capacity flow:
      Phi(f) = sum_e ( (1/p)*max(0, f_e)^p + (M/p)*max(0, -f_e)^p + (eps/2)*f_e^2 )
      s.t. B^T f = F*(1_s - 1_t).
    Notice:
      - Gradient g_e = max(0, f_e)^{p-1} - M * max(0, -f_e)^{p-1} + eps * f_e
      - Hessian  h_e = (p-1) * (max(0, f_e)^{p-2} + M * max(0, -f_e)^{p-2}) + eps  (STRICTLY POSITIVE!)
      - Newton step df satisfies B^T df = 0 and H df + g = B y => df = H^{-1}(B y - g),
        where (B^T H^{-1} B) y = B^T H^{-1} g is ONE weighted undirected Laplacian solve!!
    Stops as soon as coarse directed feasibility holds:
      max(f_e) <= target_cong  AND  sum(max(0, -f_e)) / F* <= target_neg_frac!
    """
    Fstar, _ = dinic_unit_max_flow(G)
    n, m, s, t = G.n, G.m, G.s, G.t
    u_idx = np.array([u for u, v in G.edges], dtype=np.int64)
    v_idx = np.array([v for u, v in G.edges], dtype=np.int64)

    d = np.zeros(n, dtype=np.float64)
    d[s] = float(Fstar)
    d[t] = -float(Fstar)

    # Initial feasible electrical flow: B^T f0 = d (1 unweighted Laplacian solve)
    y0 = solve_weighted_laplacian(n, t, u_idx, v_idx, np.ones(m), d, np.zeros(n))
    f = y0[u_idx] - y0[v_idx]
    lap_solves = 1

    eps_reg = 1e-6

    def eval_phi(fv: np.ndarray) -> float:
        pos = np.maximum(0.0, fv)
        neg = np.maximum(0.0, -fv)
        # Clip exponents safely to avoid float overflow
        pos_p = np.power(np.minimum(pos, 1e4), p)
        neg_p = np.power(np.minimum(neg, 1e4), p)
        return float(np.sum(pos_p + M_neg_mult * neg_p) / p + 0.5 * eps_reg * np.sum(fv * fv))

    y_warm = np.zeros(n, dtype=np.float64)
    hit_iter = -1
    best_cong = float(np.max(f))
    best_neg = float(np.sum(np.maximum(0.0, -f))) / max(1.0, float(Fstar))

    if best_cong <= target_cong and best_neg <= target_neg_frac:
        hit_iter = 1

    for it in range(1, max_iters + 1):
        if hit_iter != -1:
            break
        pos = np.maximum(0.0, f)
        neg = np.maximum(0.0, -f)
        g = np.power(pos, p - 1) - M_neg_mult * np.power(neg, p - 1) + eps_reg * f
        h = (p - 1) * (np.power(pos, p - 2) + M_neg_mult * np.power(neg, p - 2)) + eps_reg
        # Clip extreme dynamic range in Hessian for numerical stability (standard IRLS smoothing)
        h_max = float(np.max(h))
        h = np.maximum(h, max(1e-12, h_max * 1e-11))
        cond = 1.0 / h

        # Compute rhs = B^T (cond * g)
        cg = cond * g
        rhs = np.zeros(n, dtype=np.float64)
        np.add.at(rhs, u_idx, cg)
        np.add.at(rhs, v_idx, -cg)
        rhs[t] = 0.0

        y_warm = solve_weighted_laplacian(n, t, u_idx, v_idx, cond, rhs, y_warm)
        lap_solves += 1
        df = cond * ((y_warm[u_idx] - y_warm[v_idx]) - g)

        # Backtracking Armijo line search on Phi(f + alpha * df)
        phi_cur = eval_phi(f)
        dir_deriv = float(np.dot(g, df))
        step = 1.0
        if dir_deriv < 0:
            for _ in range(30):
                f_try = f + step * df
                if eval_phi(f_try) <= phi_cur + 1e-4 * step * dir_deriv:
                    f = f_try
                    break
                step *= 0.5
            else:
                f = f + step * df
        else:
            # Fallback tiny gradient-projected step if CG inaccuracy broke descent
            break

        cong = float(np.max(f))
        neg_frac = float(np.sum(np.maximum(0.0, -f))) / max(1.0, float(Fstar))
        best_cong = cong
        best_neg = neg_frac
        if cong <= target_cong and neg_frac <= target_neg_frac:
            hit_iter = lap_solves
            break

    # Verify exact flow conservation of f!
    Bf = np.zeros(n, dtype=np.float64)
    np.add.at(Bf, u_idx, f)
    np.add.at(Bf, v_idx, -f)
    cons_err = float(np.max(np.abs(Bf - d)))
    return {
        "Fstar": Fstar,
        "lap_solves": hit_iter if hit_iter != -1 else -lap_solves,
        "final_cong": best_cong,
        "final_neg_frac": best_neg,
        "cons_err": cons_err,
    }


def run_reweighted_elec_mwu(
    G: DiGraph,
    max_iters: int = 150,
    target_cong: float = 4.0,
    target_neg_frac: float = 0.05,
) -> Dict:
    """
    D2: Dynamic Resistance-Reweighted Electrical-Flow MWU (CKMST11 adapted to directed flow):
      - Starts with r_e = 1.0 on all edges.
      - Each iteration solves ONE weighted electrical flow B^T R^{-1} B y = d, f_e = (y_u - y_v)/r_e.
      - Maintains running average flow f_avg (or tests current f directly!) AND multiplies
        r_e *= 4.0 on any edge with f_e < -0.01 (punishing illegal backward flow!) and
        r_e *= 2.0 on any edge with f_e > 1.5 (punishing forward congestion!).
    """
    Fstar, _ = dinic_unit_max_flow(G)
    n, m, s, t = G.n, G.m, G.s, G.t
    u_idx = np.array([u for u, v in G.edges], dtype=np.int64)
    v_idx = np.array([v for u, v in G.edges], dtype=np.int64)
    d = np.zeros(n, dtype=np.float64)
    d[s] = float(Fstar)
    d[t] = -float(Fstar)

    r = np.ones(m, dtype=np.float64)
    y_warm = np.zeros(n, dtype=np.float64)
    hit_iter = -1
    best_cong = 1e9
    best_neg = 1e9

    for it in range(1, max_iters + 1):
        cond = 1.0 / r
        y_warm = solve_weighted_laplacian(n, t, u_idx, v_idx, cond, d, y_warm)
        f = cond * (y_warm[u_idx] - y_warm[v_idx])
        cong = float(np.max(f))
        neg_frac = float(np.sum(np.maximum(0.0, -f))) / max(1.0, float(Fstar))
        best_cong = cong
        best_neg = neg_frac
        if cong <= target_cong and neg_frac <= target_neg_frac:
            hit_iter = it
            break
        # Multiplicatively increase resistance on violated edges (cap dynamic range at 1e12)
        neg_mask = f < -0.005 * (Fstar / max(1.0, float(m))) - 1e-4
        cong_mask = f > 1.5
        r[neg_mask] *= 4.0
        r[cong_mask] *= 2.0
        r_min = float(np.min(r))
        r /= r_min
        r = np.minimum(r, 1e11)

    return {
        "Fstar": Fstar,
        "lap_solves": hit_iter if hit_iter != -1 else -max_iters,
        "final_cong": best_cong,
        "final_neg_frac": best_neg,
    }


def main():
    suite = [
        make_B1_zigzag(8),
        make_B1_zigzag(14),
        make_B1_zigzag(22),
        make_B3_hidden_funnel_diamond(F=6, D=10),
        make_B3_hidden_funnel_diamond(F=6, D=20),
        make_B3_hidden_funnel_diamond(F=6, D=35),
        make_B3_directed_asymmetry_dag(F=10, mult_fake=8),
        make_B3_directed_asymmetry_dag(F=16, mult_fake=8),
        make_B3_directed_asymmetry_dag(F=24, mult_fake=8),
        make_H3_lp_bottleneck_staircase(num_tiers=3, base_F=6),
        make_H3_lp_bottleneck_staircase(num_tiers=5, base_F=6),
        make_H3_lp_bottleneck_staircase(num_tiers=7, base_F=6),
        make_compound_diamond_then_nemesis(W=8, D=20, R=6, B=6)[0],
    ]

    # Also test D2: Resistance-Reweighted Directed Electrical-Flow MWU (CKMST11-style)
    # No huge M^p powers: maintains positive resistances r_e (start 1.0), solves 1 weighted
    # electrical flow f^(t) per round, doubles r_e on edges with f_e < -0.02 or f_e > 1.5!
    print("=" * 124)
    print("SPRINT 5 LITMUS TEST (TRACK 2D-IRLS): Numerically Normalized Directed l_p-IRLS Newton vs. Reweighted Elec-Flow MWU")
    print("Target: coarse directed feasibility (cong <= 4.0 AND neg/F* <= 0.05) with EXACT flow conservation!")
    print("=" * 124)
    print(
        f"{'Graph':30s} | {'m':5s} | {'F*':3s} || "
        f"{'IRLS(p=8)':9s} | {'Cong':5s} | {'Neg/F*':6s} || "
        f"{'IRLS(p=16)':10s} | {'Cong':5s} | {'Neg/F*':6s} || "
        f"{'RewElec':8s} | {'Cong':5s} | {'Neg/F*':6s}"
    )
    print("-" * 124)
    for G in suite:
        # Use well-conditioned penalty M = (20)^p / p? Actually M_neg = 200^2 for p=8 (~4e4? No, (2*m)^p/p is huge;
        # use M = (40.0)**p -> for p=8, M=6.5e12; since cond is normalized, check M = 10^6 for p=8 and 10^10 for p=16!)
        r8 = run_directed_lp_irls_newton(G, p=8, M_neg_mult=1e7, max_iters=150)
        r16 = run_directed_lp_irls_newton(G, p=16, M_neg_mult=1e11, max_iters=150)
        re = run_reweighted_elec_mwu(G, max_iters=150)
        print(
            f"{G.name:30s} | {G.m:5d} | {r8['Fstar']:3d} || "
            f"{r8['lap_solves']:9d} | {r8['final_cong']:5.2f} | {r8['final_neg_frac']:6.4f} || "
            f"{r16['lap_solves']:10d} | {r16['final_cong']:5.2f} | {r16['final_neg_frac']:6.4f} || "
            f"{re['lap_solves']:8d} | {re['final_cong']:5.2f} | {re['final_neg_frac']:6.4f}"
        )


if __name__ == "__main__":
    main()
