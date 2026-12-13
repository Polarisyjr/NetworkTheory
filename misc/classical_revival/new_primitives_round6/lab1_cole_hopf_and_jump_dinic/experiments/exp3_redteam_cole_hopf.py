"""
exp3_redteam_cole_hopf.py — Hostile Red-Team of Primitive 1 (Cole-Hopf Directed Flow).

Tests 4 white-box adversaries designed to expose EVERY mathematical ceiling of Cole-Hopf:
  C1. BrokenMarkov-RC(R):  H5_RC(R) with 2-hop decoy shunts (cap 10R -> cap 1) — kills
                           the 1-pass Markov-prior miracle of CH-LBFGS-M!
  C2. SparseHubChain(R):   m = O(R) edges (4R+2), 2 parallel spine edges per hub -> 2^R
                           combinatorial path bias — forces Theta(R) = Theta(m) passes
                           => Omega(m^2) total work!
  C3. CompactRC(R) & NestedDiamond(k): Multi-scale m = O(R^2) electrical/AKPS killers.
  C4. Spectral Hessian Analysis + Cyclic Graph Failure (DiodeDomino / cycle divergence).
"""
import math
import numpy as np
from scipy.optimize import minimize

from benchmarks import exact_max_flow_nx, verify_dag
from exp1_cole_hopf import ColeHopfDAG, solve_ch_apg, solve_ch_lbfgs, solve_ch_homotopy


# ---------------------------------------------------------------------------
# Adversary C1: BrokenMarkov-RC(R)
# ---------------------------------------------------------------------------
def build_broken_markov_rc(R, F_base=2):
    """
    Identical to H5_fwd_rc_ladder(R) except each hub shunt (h_r -> t, cap 1) is
    replaced by a 2-hop decoy bottleneck: h_r -> d_r (cap 10*R) -> t (cap 1).
    Exact same max-flow F* = R + 1, still a DAG, but myopic 1-hop capacity-Markov
    prior dumps ~90% of flow into the decoy at every hub!
    """
    edges = []
    s, t = 0, 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R
    edges.append((s, hubs[0], float(R + F_base)))
    for r in range(R):
        decoy = next_v
        next_v += 1
        edges.append((hubs[r], decoy, float(10 * R)))
        edges.append((decoy, t, 1.0))
        if r + 1 < R:
            W = R - r
            L = max(2, 2 * W)
            for _ in range(W):
                prev = hubs[r]
                for _ in range(L - 1):
                    v = next_v
                    next_v += 1
                    edges.append((prev, v, 1.0))
                    prev = v
                edges.append((prev, hubs[r + 1], 1.0))
    edges.append((hubs[-1], t, float(F_base)))
    return next_v, edges, s, t


# ---------------------------------------------------------------------------
# Adversary C2: SparseHubChain(R) — m = 4R + 2 edges!
# ---------------------------------------------------------------------------
def build_sparse_hub_chain(R):
    """
    m = O(R) sparse DAG with R hubs h_0 -> h_1 -> ... -> h_{R-1}:
      - Between h_r and h_{r+1}: 2 parallel edges (via 1 mid-node each so simple graph)
        of capacity (R - r) / 2 -> 2^R combinatorial path-count explosion!
      - At each hub h_r: 2-hop decoy shunt h_r -> d_r (cap 10*R) -> t (cap 1).
      - Final hub h_{R-1} -> t (cap 1).
    Total vertices n = 4R + 1, total edges m = 6R - 1, exact F* = R + 1!
    """
    edges = []
    s, t = 0, 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R
    edges.append((s, hubs[0], float(R + 1)))
    for r in range(R):
        # Decoy shunt
        d = next_v; next_v += 1
        edges.append((hubs[r], d, float(10 * R)))
        edges.append((d, t, 1.0))
        if r + 1 < R:
            # Two parallel 2-hop branches of capacity (R - r) / 2 each (total cap R - r)
            half_cap = 0.5 * float(R - r)
            for _ in range(2):
                mid = next_v; next_v += 1
                edges.append((hubs[r], mid, half_cap))
                edges.append((mid, hubs[r + 1], half_cap))
    edges.append((hubs[-1], t, 1.0))
    return next_v, edges, s, t


# ---------------------------------------------------------------------------
# Adversary C3: CompactRC(R) and NestedDiamond(k)
# ---------------------------------------------------------------------------
def build_compact_rc(R):
    edges = []
    s, t = 0, 1
    next_v = 2
    hubs = [next_v + r for r in range(R)]
    next_v += R
    edges.append((s, hubs[0], float(R + 1)))
    for r in range(R):
        edges.append((hubs[r], t, 1.0))
        if r + 1 < R:
            W = float(R - r)
            L = 2 * (R - r)
            prev = hubs[r]
            for _ in range(L - 1):
                v = next_v; next_v += 1
                edges.append((prev, v, W))
                prev = v
            edges.append((prev, hubs[r + 1], W))
    edges.append((hubs[-1], t, 1.0))
    return next_v, edges, s, t


def build_nested_diamond(k):
    edges = []
    s, t = 0, 1
    next_v = 2
    u = [next_v + i for i in range(k + 1)]
    next_v += k + 1
    edges.append((s, u[0], float(k * k)))
    for i in range(k):
        c_spine = float((k - i) ** 2)
        c_shunt = float(2 * (k - i) - 1)
        L_sp = max(2, 2 * (k - i))
        prev = u[i]
        for _ in range(L_sp - 1):
            w = next_v; next_v += 1
            edges.append((prev, w, c_spine))
            prev = w
        edges.append((prev, u[i + 1], c_spine))
        edges.append((u[i], t, c_shunt))
    edges.append((u[k], t, 1.0))
    return next_v, edges, s, t


# ---------------------------------------------------------------------------
# Adversary C4: Spectral Hessian & Cyclic Breakdown
# ---------------------------------------------------------------------------
def compute_fd_hessian_spectrum(dag, w_opt, F_target, h=1e-5):
    """Compute exact Hessian of L(z) = sum z_e + F * log Z(z / u) at z = u * w."""
    m = dag.m
    inv_cap = 1.0 / dag.cap
    z = w_opt * dag.cap
    H = np.zeros((m, m), dtype=np.float64)
    for j in range(m):
        zp = z.copy(); zp[j] += h
        zm = z.copy(); zm[j] -= h
        _, pp = dag.eval(zp * inv_cap, tau=1.0)
        _, pm = dag.eval(zm * inv_cap, tau=1.0)
        gp = 1.0 - F_target * (pp * inv_cap)
        gm = 1.0 - F_target * (pm * inv_cap)
        H[:, j] = (gp - gm) / (2 * h)
    H = 0.5 * (H + H.T)
    eigs = np.linalg.eigvalsh(H)
    # Active-set Hessian (edges with z_e > 1e-6)
    active = z > 1e-6
    n_act = int(np.sum(active))
    if n_act >= 2:
        eigs_act = np.linalg.eigvalsh(H[np.ix_(active, active)])
        pos_act = eigs_act[eigs_act > 1e-12]
        cond_act = float(pos_act[-1] / pos_act[0]) if len(pos_act) >= 2 else float("inf")
        lmin_act = float(pos_act[0]) if len(pos_act) >= 1 else 0.0
        lmax_act = float(pos_act[-1]) if len(pos_act) >= 1 else 0.0
    else:
        cond_act, lmin_act, lmax_act = 1.0, 0.0, 0.0
    pos = eigs[eigs > 1e-12]
    return {
        "n_active": n_act,
        "lmax": float(pos[-1]) if len(pos) else 0.0,
        "lmin_pos": float(pos[0]) if len(pos) else 0.0,
        "cond_all": float(pos[-1] / pos[0]) if len(pos) >= 2 else float("inf"),
        "lmax_act": lmax_act,
        "lmin_act": lmin_act,
        "cond_act": cond_act,
    }


def test_cyclic_breakdown():
    """
    Show explicitly what happens to Cole-Hopf on cyclic graphs (including ANY
    residual graph!):
      1. Undamped (w=0) on a 2-cycle: spectral radius rho(A) >= 1 => (I - A^T)^{-1} DIVERGES!
      2. Damped (w_e >= lam > 0) on a bidirected path (length D = 16, 32, 64, 128) with
         bidirectional edges (simulating residual reverse edges):
         - Power iteration (I + A^T + (A^T)^2 + ...) hits the EXACT Omega(D) light cone!
         - Direct linear solve (I - A^T) psi = e_s is NOT O(m) AND leaks cycle circulation!
    """
    print("=== ADVERSARY C4: CYCLIC GRAPH / RESIDUAL GRAPH BREAKDOWN ===")
    print("  1) Simple 4-vertex graph with 1 directed 2-cycle (1 <-> 2), w = 0:")
    A = np.zeros((4, 4))
    A[0, 1] = 1.0; A[1, 2] = 1.0; A[2, 1] = 1.0; A[2, 3] = 1.0
    rho = max(abs(np.linalg.eigvals(A)))
    print(f"     Spectral radius rho(A) = {rho:.4f} >= 1.0 => (I - A^T) is SINGULAR / sum_k A^k DIVERGES!")

    print("  2) Damped cyclic path s=0 <-> 1 <-> ... <-> D=t (w_e = lam = 0.8 => rho(A) < 1):")
    print(f"     {'D':>5s} | {'rho(A)':>8s} | {'PowerIters(1e-6)':>16s} | {'Iters/D':>8s} | {'CycleLeakage(f_rev/f_fwd)':>25s}")
    print("     " + "-" * 72)
    lam = 0.8  # exp(-0.8) = 0.4493 < 0.5 so rho(A) < 1 on a 2-regular path!
    a = math.exp(-lam)
    for D in [16, 32, 64, 128]:
        n = D + 1
        A = np.zeros((n, n))
        for i in range(D):
            A[i, i + 1] = a
            if i > 0:
                A[i + 1, i] = a  # reverse edge (like a residual graph!)
        rho = float(max(abs(np.linalg.eigvals(A))))
        # Exact solution via dense linear solve (NOT O(m)!)
        e_s = np.zeros(n); e_s[0] = 1.0
        e_t = np.zeros(n); e_t[D] = 1.0
        psi_fwd = np.linalg.solve(np.eye(n) - A.T, e_s)
        psi_bwd = np.linalg.solve(np.eye(n) - A, e_t)
        Z = psi_fwd[D]
        # Flow on forward edge (D//2 -> D//2+1) vs backward cycle edge (D//2+1 -> D//2)
        mid = D // 2
        f_fwd = psi_fwd[mid] * a * psi_bwd[mid + 1] / Z
        f_rev = psi_fwd[mid + 1] * a * psi_bwd[mid] / Z
        # Count power-iteration O(m) passes to converge psi_fwd[D] to 1e-6 relative error
        cur = e_s.copy()
        acc = e_s.copy()
        iters = 0
        while iters < 2000:
            iters += 1
            cur = A.T @ cur
            acc += cur
            if abs(acc[D] - Z) / Z < 1e-6:
                break
        print(f"     {D:5d} | {rho:8.4f} | {iters:16d} | {iters/D:8.2f} | {f_rev/f_fwd:25.4f}")
    print("     (Notice: PowerIters = Theta(D) — exact causal light-cone wall returns! AND")
    print("      25% of flow circulates illegally backward around 2-cycles even at lam=0.8!)\n")


def run_redteam():
    print("=== HOSTILE RED-TEAM OF PRIMITIVE 1 (COLE-HOPF) — Target: F_feas >= 0.99 * F* ===")
    tests = []
    for R in [8, 16, 32]:
        tests.append((f"BrokenMarkov-RC({R})", build_broken_markov_rc(R)))
    for R in [16, 32, 64, 128, 256]:
        tests.append((f"SparseHubChain({R})", build_sparse_hub_chain(R)))
    for R in [8, 16, 32, 64]:
        tests.append((f"CompactRC({R})", build_compact_rc(R)))
    for k in [8, 16, 32, 64]:
        tests.append((f"NestedDiamond({k})", build_nested_diamond(k)))

    header = f"{'Adversary':22s} | {'m':>6s} | {'F*':>6s} | {'APG-U':>10s} | {'LBFGS-U':>10s} | {'LBFGS-M':>10s} | {'LBFGS-U/m':>9s}"
    print(header)
    print("-" * len(header))
    for name, (n, edges, s, t) in tests:
        assert verify_dag(n, edges) is not None
        fstar = exact_max_flow_nx(n, edges, s, t)
        dag_u = ColeHopfDAG(n, edges, s, t, prior="uniform")
        dag_m = ColeHopfDAG(n, edges, s, t, prior="markov")
        mp = 2000
        r_apg = solve_ch_apg(dag_u, fstar, eps=1e-2, max_passes=mp)
        r_lbu = solve_ch_lbfgs(dag_u, fstar, eps=1e-2, max_passes=mp)
        r_lbm = solve_ch_lbfgs(dag_m, fstar, eps=1e-2, max_passes=mp)

        def fmt(r):
            return f"{r['passes']:>10d}" if r["converged"] else f">{r['passes']}({r['best_ratio']:.2f})"

        print(
            f"{name:22s} | {len(edges):6d} | {fstar:6.0f} | "
            f"{fmt(r_apg):>10s} | {fmt(r_lbu):>10s} | {fmt(r_lbm):>10s} | {r_lbu['passes']/len(edges):9.3f}",
            flush=True,
        )
    print()

    # Exact Hessian spectrum on SparseHubChain(R = 4, 8, 16, 32)
    print("=== HESSIAN SPECTRUM OF COLE-HOPF DUAL ON SparseHubChain(R) ===")
    print(f"{'R':>4s} | {'m':>4s} | {'n_act':>5s} | {'lmax_act':>10s} | {'lmin_act':>10s} | {'cond_act':>12s} | {'LBFGS_passes':>12s}")
    print("-" * 74)
    for R in [4, 8, 16, 32]:
        n, edges, s, t = build_sparse_hub_chain(R)
        fstar = exact_max_flow_nx(n, edges, s, t)
        dag = ColeHopfDAG(n, edges, s, t, prior="uniform")
        # Solve to high precision to inspect Hessian near optimum
        inv_cap = 1.0 / dag.cap
        def fg(z):
            lZ, p = dag.eval(z * inv_cap, tau=1.0)
            return float(np.sum(z)) + (0.99 * fstar) * lZ, 1.0 - (0.99 * fstar) * (p * inv_cap)
        res = minimize(fg, np.zeros(dag.m), method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * dag.m,
                       options={"maxiter": 2000, "ftol": 1e-14, "gtol": 1e-10})
        w_opt = res.x * inv_cap
        r_lb = solve_ch_lbfgs(dag, fstar, eps=1e-2, max_passes=2000)
        sp_info = compute_fd_hessian_spectrum(dag, w_opt, 0.99 * fstar)
        print(
            f"{R:4d} | {dag.m:4d} | {sp_info['n_active']:5d} | {sp_info['lmax_act']:10.2e} | "
            f"{sp_info['lmin_act']:10.2e} | {sp_info['cond_act']:12.2e} | {r_lb['passes']:12d}"
        )
    print()
    test_cyclic_breakdown()


if __name__ == "__main__":
    run_redteam()
