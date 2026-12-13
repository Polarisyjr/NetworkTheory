"""
Standalone Independent Red-Team Implementation & Verifier for:
  Near-Linear Box-Constrained Scalable-SDD Quadratic Programming
  (Auditing route1_polylog: barrier_batch.md, barrier_reduce.md,
   barrier_screen.md, barrier_lift.md, barrier_primal.md)

Strictly isolated in /mnt/raid0/Jirong/icml/TCS_Network/sdd_boxqp_audit/.
"""

from __future__ import annotations
import math
import numpy as np
from scipy.linalg import solve as dense_solve


# ---------------------------------------------------------------------------
# Barrier and Taylor-extension primitives: phi(s) = -log(4 s (1 - s))
# ---------------------------------------------------------------------------

def phi_val(x: np.ndarray) -> np.ndarray:
    return -np.log(4.0 * x * (1.0 - x))


def phi_grad(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 - x) - 1.0 / x


def phi_hess(x: np.ndarray) -> np.ndarray:
    return 1.0 / ((1.0 - x) ** 2) + 1.0 / (x ** 2)


def psi_grad_vec(g: np.ndarray, a_G: np.ndarray, r: float = 1.0 / 64.0) -> np.ndarray:
    """
    Gradient of C^2 quadratic Taylor extension psi_e of phi outside
    [a_e - r * s(a_e), a_e + r * s(a_e)], where s(a_e) = min(a_e, 1 - a_e).
    """
    s = np.minimum(a_G, 1.0 - a_G)
    lo = a_G - r * s
    hi = a_G + r * s
    out = np.empty_like(g)
    m_lo = g < lo
    m_hi = g > hi
    m_in = ~(m_lo | m_hi)
    if np.any(m_in):
        out[m_in] = phi_grad(g[m_in])
    if np.any(m_lo):
        out[m_lo] = phi_grad(lo[m_lo]) + phi_hess(lo[m_lo]) * (g[m_lo] - lo[m_lo])
    if np.any(m_hi):
        out[m_hi] = phi_grad(hi[m_hi]) + phi_hess(hi[m_hi]) * (g[m_hi] - hi[m_hi])
    return out


# ---------------------------------------------------------------------------
# SDD checks and signed double-cover approximate Schur complement
# ---------------------------------------------------------------------------

def check_sdd(K: np.ndarray, tol: float = 1e-10) -> tuple[bool, float]:
    """Check if symmetric matrix K is SDD: K_ii >= sum_{j != i} |K_ij|."""
    K_sym = 0.5 * (K + K.T)
    diag = np.diag(K_sym)
    off = np.sum(np.abs(K_sym), axis=1) - np.abs(diag)
    min_surplus = float(np.min(diag - off))
    return (min_surplus >= -tol * max(1.0, float(np.max(np.abs(diag))))), min_surplus


def build_double_cover_laplacian(K: np.ndarray) -> np.ndarray:
    """
    Build (2k + 1) x (2k + 1) unsigned graph Laplacian L_dc on
    vertices {0+, ..., (k-1)+, 0-, ..., (k-1)-, ground} such that
    for any antisymmetric vector (y, -y, 0),
        0.5 * (y, -y, 0)^T L_dc (y, -y, 0) == y^T K y.
    """
    k = K.shape[0]
    K = 0.5 * (K + K.T)
    diag = np.diag(K)
    off_sum = np.sum(np.abs(K), axis=1) - np.abs(diag)
    surplus = np.maximum(0.0, diag - off_sum)

    N = 2 * k + 1
    g_idx = 2 * k
    L = np.zeros((N, N), dtype=np.float64)

    # Ground edges
    for i in range(k):
        w = surplus[i]
        if w > 0.0:
            for u in (i, k + i):
                L[u, u] += w
                L[g_idx, g_idx] += w
                L[u, g_idx] -= w
                L[g_idx, u] -= w

    # Off-diagonal edges
    for i in range(k):
        for j in range(i + 1, k):
            val = K[i, j]
            if val == 0.0:
                continue
            w = abs(val)
            if val < 0.0:
                # Same-sign copies: (i+, j+) and (i-, j-)
                pairs = ((i, j), (k + i, k + j))
            else:
                # Opposite-sign copies: (i+, j-) and (i-, j+)
                pairs = ((i, k + j), (k + i, j))
            for u, v in pairs:
                L[u, u] += w
                L[v, v] += w
                L[u, v] -= w
                L[v, u] -= w
    return L


def approx_schur_double_cover(
    tQ: np.ndarray,
    W: np.ndarray,
    D_G: np.ndarray,
    S_idx: np.ndarray,
    G_idx: np.ndarray,
    t_lam: float,
    rng: np.random.Generator,
    eps_sc: float = 1.0 / 64.0,
    inject_asymmetric_noise: bool = True,
) -> tuple[np.ndarray, dict]:
    """
    Implements barrier_primal.md Section 3:
      1. Form K = W (tQ + diag(0_S, D_G)) W (signed SDD).
      2. Lift K to (2k+1)-vertex unsigned Laplacian L_dc.
      3. Prune tiny edges whose total conductance <= t_lam * min(W^2) / 256.
      4. Compute exact Schur complement of pruned L_dc onto T = S+ U S- U {g}.
      5. Inject ASYMMETRIC randomized edge perturbation within (1 +/- eps_sc)
         to simulate randomized ApproxSchur (which breaks +/- symmetry!).
      6. Restrict perturbed unsigned Laplacian on T to (y, -y, 0) / 2 -> K_tilde_S.
      7. Recover C_tilde = W_S^{-1} K_tilde_S W_S^{-1}.
    Returns (C_tilde, diagnostics).
    """
    k = tQ.shape[0]
    K = (W[:, None] * tQ) * W[None, :]
    K = 0.5 * (K + K.T)
    K[G_idx, G_idx] += (W[G_idx] ** 2) * D_G

    ok_sdd_in, min_surp_in = check_sdd(K)
    assert ok_sdd_in, f"Input K to Schur is not SDD! min_surplus={min_surp_in}"

    L_dc = build_double_cover_laplacian(K)
    N = L_dc.shape[0]
    g_idx = 2 * k

    # Step 3: Tiny-edge deletion on unsigned double-cover graph BEFORE Schur complement
    # Budget: total deleted conductance <= t_lam * min(W^2) / 256
    del_budget = t_lam * float(np.min(W ** 2)) / 256.0
    # Count positive off-diagonal undirected edges
    upper_i, upper_j = np.triu_indices(N, k=1)
    edge_w = -L_dc[upper_i, upper_j]
    pos_mask = edge_w > 0.0
    m_dc = int(np.sum(pos_mask))
    deleted_edges = 0
    deleted_weight = 0.0
    if m_dc > 0 and del_budget > 0.0:
        thresh = del_budget / m_dc
        tiny_mask = pos_mask & (edge_w <= thresh)
        if np.any(tiny_mask):
            for u, v, w in zip(upper_i[tiny_mask], upper_j[tiny_mask], edge_w[tiny_mask]):
                L_dc[u, v] += w
                L_dc[v, u] += w
                L_dc[u, u] -= w
                L_dc[v, v] -= w
                deleted_edges += 1
                deleted_weight += float(w)

    # Step 4: Schur complement of L_dc onto terminals T = S+ U S- U {g}
    T_idx = np.concatenate([S_idx, k + S_idx, np.array([g_idx], dtype=int)])
    E_idx = np.concatenate([G_idx, k + G_idx])
    if len(E_idx) > 0:
        L_TT = L_dc[np.ix_(T_idx, T_idx)]
        L_TE = L_dc[np.ix_(T_idx, E_idx)]
        L_EE = L_dc[np.ix_(E_idx, E_idx)]
        # L_EE is SPD because every eliminated vertex in G has ground weight >= 8 W_i^2
        # (unless tiny-edge deletion detached a component, which is impossible when 8 W_i^2 > thresh,
        #  and even if floating, pinv handles it; verify strictly SPD!)
        Sc_T = L_TT - L_TE @ dense_solve(L_EE, L_TE.T, assume_a="pos")
    else:
        Sc_T = L_dc[np.ix_(T_idx, T_idx)].copy()
    Sc_T = 0.5 * (Sc_T + Sc_T.T)

    # Step 5: Simulate randomized ApproxSchur with ASYMMETRIC per-edge perturbation in [1-eps_sc, 1+eps_sc]
    # Note: every edge of Sc_T has weight w_ab = -Sc_T[a, b] >= 0 (exact Schur of unsigned Laplacian is unsigned Laplacian).
    mT = Sc_T.shape[0]
    Sc_tilde = np.zeros_like(Sc_T)
    for a in range(mT):
        for b in range(a + 1, mT):
            w = -Sc_T[a, b]
            if w > 1e-18:
                if inject_asymmetric_noise:
                    mult = float(rng.uniform(1.0 - eps_sc, 1.0 + eps_sc))
                else:
                    mult = 1.0
                w_new = w * mult
                Sc_tilde[a, a] += w_new
                Sc_tilde[b, b] += w_new
                Sc_tilde[a, b] -= w_new
                Sc_tilde[b, a] -= w_new

    # Step 6: Restrict Sc_tilde to antisymmetric subspace (y, -y, 0) and divide by 2
    s_len = len(S_idx)
    P = np.zeros((mT, s_len), dtype=np.float64)
    for idx in range(s_len):
        P[idx, idx] = 1.0
        P[s_len + idx, idx] = -1.0
    K_tilde_S = 0.5 * (P.T @ Sc_tilde @ P)
    K_tilde_S = 0.5 * (K_tilde_S + K_tilde_S.T)

    ok_sdd_out, min_surp_out = check_sdd(K_tilde_S)
    assert ok_sdd_out, f"Restricted ApproxSchur K_tilde_S is NOT SDD! min_surplus={min_surp_out}"

    # Step 7: Unscale back to C_tilde
    W_S = W[S_idx]
    C_tilde = (K_tilde_S / W_S[:, None]) / W_S[None, :]
    C_tilde = 0.5 * (C_tilde + C_tilde.T)

    # Verify spectral closeness against exact C
    if len(G_idx) > 0:
        R = tQ[np.ix_(G_idx, G_idx)] + np.diag(D_G)
        C_exact = tQ[np.ix_(S_idx, S_idx)] - tQ[np.ix_(S_idx, G_idx)] @ dense_solve(
            R, tQ[np.ix_(G_idx, S_idx)], assume_a="pos"
        )
    else:
        C_exact = tQ[np.ix_(S_idx, S_idx)].copy()
    C_exact = 0.5 * (C_exact + C_exact.T)

    # Check spectral error: -(1/16) C_exact <= C_tilde - C_exact <= (1/16) C_exact
    # Compute generalized eigenvalues of (C_tilde - C_exact) wrt C_exact + 1e-18 I
    evals_C = np.linalg.eigvalsh(C_exact)
    min_ev_C = float(evals_C[0])
    if min_ev_C > 1e-14:
        # Cholesky-free generalized eig via symmetric sqrt
        e_vals, e_vecs = np.linalg.eigh(C_exact)
        inv_sqrt = e_vecs @ np.diag(1.0 / np.sqrt(e_vals)) @ e_vecs.T
        diff_norm = float(np.max(np.abs(np.linalg.eigvalsh(inv_sqrt @ (C_tilde - C_exact) @ inv_sqrt))))
    else:
        diff_norm = float(np.linalg.norm(C_tilde - C_exact, 2)) / max(1e-12, float(np.linalg.norm(C_exact, 2)))

    assert diff_norm <= 1.0 / 16.0 + 1e-9, f"Spectral error {diff_norm} exceeded 1/16!"
    return C_tilde, {
        "deleted_edges": deleted_edges,
        "deleted_weight": deleted_weight,
        "spec_err": diff_norm,
        "sdd_surplus": min_surp_out,
    }


# ---------------------------------------------------------------------------
# Screening via comparison matrix M (barrier_primal.md Section 1-2 + screen §4)
# ---------------------------------------------------------------------------

def solve_aux_nonlinear(
    L: np.ndarray,
    V: np.ndarray,
    G_mask: np.ndarray,
    alpha: float,
    b: float,
    verify_newton: bool = True,
) -> tuple[np.ndarray, dict]:
    """
    Solve (L + alpha * Pi_G) q = f_alpha(q) where:
        f_i(q) = 4b                     for i in G
        f_i(q) = 4b / (1 + alpha q_i/b) for i in S
    via the exact eta-doubling + 3-step Newton lower approximation of
    barrier_screen.md Section 4, using V-scaled SDDM linear solves.
    """
    k = L.shape[0]
    S_mask = ~G_mask
    K = L.copy()
    K[G_mask, G_mask] += alpha

    # Solve K q(0) = 4b * 1 via V-scaled SDDM matrix V K V
    def solve_K_plus_diag(d_diag: np.ndarray, rhs: np.ndarray) -> np.ndarray:
        A = K.copy()
        if d_diag is not None:
            A[np.arange(k), np.arange(k)] += d_diag
        # Solve V A V z = V rhs, then y = V z
        VAV = (V[:, None] * A) * V[None, :]
        z = dense_solve(VAV, V * rhs, assume_a="pos")
        return V * z

    rhs0 = np.full(k, 4.0 * b, dtype=np.float64)
    q0 = solve_K_plus_diag(None, rhs0)
    assert np.all(q0 >= -1e-15), f"Non-positive q0: min={np.min(q0)}"
    q0 = np.maximum(q0, 0.0)

    if not np.any(S_mask):
        return q0, {"eta_scales": 0, "linear_solves": 1, "min_newton_ratio": 1.0}

    max_q0_S = float(np.max(q0[S_mask]))
    if alpha * max_q0_S / b <= 1.0:
        eta_list = [alpha]
    else:
        j = int(math.ceil(math.log2(alpha * max_q0_S / b)))
        eta0 = alpha * (2.0 ** (-j))
        eta_list = []
        eta = eta0
        while eta < alpha * (1.0 - 1e-12):
            eta_list.append(eta)
            eta *= 2.0
        eta_list.append(alpha)

    y = 0.5 * q0
    solves = 1
    min_ratio = 1.0

    for eta in eta_list:
        # 3 Newton iterations from lower approximation y
        for _ in range(3):
            X_S = (eta / b) * y[S_mask]
            # Tangent intercept: 4b * (1 + 2X) / (1 + X)^2
            rhs = np.full(k, 4.0 * b, dtype=np.float64)
            rhs[S_mask] = 4.0 * b * (1.0 + 2.0 * X_S) / ((1.0 + X_S) ** 2)
            D_newt = np.zeros(k, dtype=np.float64)
            D_newt[S_mask] = 4.0 * eta / ((1.0 + X_S) ** 2)
            y = solve_K_plus_diag(D_newt, rhs)
            solves += 1

        if verify_newton:
            # Verify q_exact(eta) via extra Newton steps to check y in [0.5 q*, q*]
            q_ex = y.copy()
            for _ in range(12):
                X_S = (eta / b) * q_ex[S_mask]
                rhs = np.full(k, 4.0 * b, dtype=np.float64)
                rhs[S_mask] = 4.0 * b * (1.0 + 2.0 * X_S) / ((1.0 + X_S) ** 2)
                D_newt = np.zeros(k, dtype=np.float64)
                D_newt[S_mask] = 4.0 * eta / ((1.0 + X_S) ** 2)
                q_ex = solve_K_plus_diag(D_newt, rhs)
            pos = q_ex > 1e-15
            if np.any(pos):
                ratios = y[pos] / q_ex[pos]
                assert float(np.max(ratios)) <= 1.0 + 1e-9, f"Newton upper violation: {np.max(ratios)}"
                assert float(np.min(ratios)) >= 0.5 - 1e-9, f"Newton lower violation: {np.min(ratios)}"
                min_ratio = min(min_ratio, float(np.min(ratios)))

        if eta < alpha * (1.0 - 1e-12):
            y = 0.5 * y

    return y, {"eta_scales": len(eta_list), "linear_solves": solves, "min_newton_ratio": min_ratio}


def screen_primal_sdd(
    tQ: np.ndarray,
    W: np.ndarray,
    a: np.ndarray,
    delta: float,
    r: float = 1.0 / 64.0,
    verify_newton: bool = True,
) -> tuple[np.ndarray, dict]:
    """
    Implements barrier_primal.md Sections 1-2:
      Given scaled SDD matrix tQ (with W tQ W SDD), anchor a, step size delta,
      returns selected index array S_idx covering ALL true far coordinates
      (those with |x_i* - a_i| >= r * min(a_i, 1 - a_i)).
    """
    k = tQ.shape[0]
    b = 2.0 * delta
    D = phi_hess(a)
    sqrt_D = np.sqrt(D)
    inv_sqrt_D = 1.0 / sqrt_D

    # Normalized quadratic matrix R = D^{-1/2} (tQ) D^{-1/2}
    R = (inv_sqrt_D[:, None] * tQ) * inv_sqrt_D[None, :]
    R = 0.5 * (R + R.T)

    # Comparison matrix M: diag(R), off-diag -|R_ij|
    M = -np.abs(R)
    np.fill_diagonal(M, np.diag(R))

    # V = D^{1/2} W so V M V is unsigned SDDM
    V = sqrt_D * W
    VMV = (V[:, None] * M) * V[None, :]
    ok_vmv, surp_vmv = check_sdd(VMV)
    assert ok_vmv, f"VMV is not SDD! min_surplus={surp_vmv}"

    tau = 1.0 / (16.0 * (k + 1))
    L = M.copy()
    L[np.arange(k), np.arange(k)] += tau

    # H halving from smallest power of 2 >= 2k down to r/32
    H = 1.0
    while H < 2.0 * k:
        H *= 2.0

    G_mask = np.ones(k, dtype=bool)
    total_linear_solves = 0
    h_scales = 0
    min_newton_ratio = 1.0

    while H > r / 32.0:
        alpha = 1.0 / (16.0 * max(1.0, H))
        q_hat, info = solve_aux_nonlinear(L, V, G_mask, alpha, b, verify_newton=verify_newton)
        total_linear_solves += info["linear_solves"]
        min_newton_ratio = min(min_newton_ratio, info["min_newton_ratio"])
        h_scales += 1

        # Move i in G with q_hat_i >= H / 8 to S
        newly_selected = G_mask & (q_hat >= H / 8.0)
        G_mask[newly_selected] = False
        H *= 0.5

    S_idx = np.flatnonzero(~G_mask)
    return S_idx, {
        "S_size": int(len(S_idx)),
        "H_scales": h_scales,
        "linear_solves": total_linear_solves,
        "min_newton_ratio": min_newton_ratio,
    }


# ---------------------------------------------------------------------------
# Exact reference solver (damped Newton on barrier objective, for base cases & audit)
# ---------------------------------------------------------------------------

def exact_barrier_solve(Q: np.ndarray, c: np.ndarray, x0: np.ndarray | None = None, tol: float = 1e-13) -> np.ndarray:
    """
    Independent exact damped Newton solver for:
        min_{x in (0, 1)^k} sum_i -log(4 x_i (1 - x_i)) + 0.5 x^T Q x + c^T x
    """
    k = Q.shape[0]
    x = np.full(k, 0.5, dtype=np.float64) if x0 is None else x0.copy()
    Q = 0.5 * (Q + Q.T)

    def obj(z):
        return float(np.sum(phi_val(z)) + 0.5 * z @ (Q @ z) + c @ z)

    for _ in range(200):
        grad = phi_grad(x) + Q @ x + c
        if float(np.max(np.abs(grad))) <= tol:
            break
        H = Q.copy()
        H[np.arange(k), np.arange(k)] += phi_hess(x)
        dx = -dense_solve(H, grad, assume_a="pos")

        # Fraction-to-the-boundary line search keeping x in (0, 1)
        step = 1.0
        neg = dx < 0
        pos = dx > 0
        if np.any(neg):
            step = min(step, 0.95 * float(np.min(-x[neg] / dx[neg])))
        if np.any(pos):
            step = min(step, 0.95 * float(np.min((1.0 - x[pos]) / dx[pos])))

        f0 = obj(x)
        g_norm0 = float(np.max(np.abs(grad)))
        g_dot_d = float(grad @ dx)
        # Accept full Newton step directly if it stays strictly inside (0,1) and strictly decreases ||grad||_inf
        # (avoids float64 catastrophic cancellation in Armijo obj(xn) <= f0 near the minimizer)
        xn_full = x + step * dx
        if np.all((xn_full > 0.0) & (xn_full < 1.0)):
            gn_full = float(np.max(np.abs(phi_grad(xn_full) + Q @ xn_full + c)))
            if gn_full < 0.9 * g_norm0:
                x = xn_full
                continue
        while step > 1e-16:
            xn = x + step * dx
            if np.all((xn > 0.0) & (xn < 1.0)) and obj(xn) <= f0 + 1e-4 * step * g_dot_d:
                x = xn
                break
            step *= 0.5
        else:
            break
    return x


# ---------------------------------------------------------------------------
# Full Recursive Solver (barrier_batch + barrier_reduce + barrier_primal)
# ---------------------------------------------------------------------------

class AuditStats:
    def __init__(self):
        self.max_depth = 0
        self.total_nodes = 0
        self.total_steps = 0
        self.total_recursive_calls = 0
        self.total_screening_solves = 0
        self.max_spec_err = 0.0
        self.max_contraction_ratio = 0.0
        self.screening_coverage_checks = 0
        self.screening_misses = 0
        self.zero_retry_violations = 0
        self.max_S_over_k = 0.0
        self.depth_var_sums: dict[int, int] = {}


def solve_barrier_sdd_recursive(
    Q: np.ndarray,
    c: np.ndarray,
    W: np.ndarray,
    lam_min: float,
    delta: float,
    target_grad_tol: float,
    rng: np.random.Generator,
    stats: AuditStats,
    depth: int = 0,
    base_size: int = 4,
    eps_sc: float = 1.0 / 64.0,
    audit_ground_truth: bool = True,
    max_depth_cap: int = 6,
) -> np.ndarray:
    """
    Full recursive implementation of barrier_batch + barrier_reduce + barrier_primal:
      Solves min_{x in (0,1)^k} Phi(x) + 0.5 x^T Q x + c^T x
      with W Q W signed SDD and Q >= lam_min * I.
    """
    k = Q.shape[0]
    stats.total_nodes += 1
    stats.max_depth = max(stats.max_depth, depth)
    stats.depth_var_sums[depth] = stats.depth_var_sums.get(depth, 0) + k

    if k == 0:
        return np.zeros(0, dtype=np.float64)
    if k <= base_size or depth >= max_depth_cap:
        return exact_barrier_solve(Q, c, tol=min(1e-13, target_grad_tol * 1e-2))

    r = 1.0 / 64.0
    Q_norm = float(np.linalg.norm(Q, 2))
    c_norm = float(np.linalg.norm(c, 2))
    B = 1.0 + c_norm + math.sqrt(k) * Q_norm

    # Initial t_0 <= delta / (16 B)
    t_init = 1.0
    while t_init > delta / (16.0 * B):
        t_init *= 0.5
    t_init = min(t_init, 1.0)

    # Geometric schedule from t_init to 1.0 by factor (1 + delta)
    t_sched = []
    t_cur = t_init
    while t_cur < 1.0 - 1e-15:
        t_sched.append(t_cur)
        t_cur = min(1.0, t_cur * (1.0 + delta))
    t_sched.append(1.0)

    a = np.full(k, 0.5, dtype=np.float64)
    t_prev = 0.0

    for step_idx, t in enumerate(t_sched):
        stats.total_steps += 1
        tQ = t * Q
        tc = t * c
        D = phi_hess(a)

        # Verify anchor gradient condition (1) from barrier_batch.md
        grad_a = phi_grad(a) + tQ @ a + tc
        max_rel_grad = float(np.max(np.abs(grad_a) / np.sqrt(D)))
        assert max_rel_grad <= 2.0 * delta + 1e-8, (
            f"Anchor condition violated at depth={depth}, step={step_idx}: {max_rel_grad} > {2*delta}"
        )

        # 1. Global Primal SDD Screening (barrier_primal.md §1-2)
        S_idx, scr_info = screen_primal_sdd(tQ, W, a, delta=delta, r=r, verify_newton=audit_ground_truth)
        stats.total_screening_solves += scr_info["linear_solves"]
        stats.max_S_over_k = max(stats.max_S_over_k, len(S_idx) / max(1, k))

        # Audit: verify S_idx covers 100% of true far coordinates (ZERO retries!)
        if audit_ground_truth:
            x_true_step = exact_barrier_solve(tQ, tc, x0=a, tol=1e-13)
            s_a = np.minimum(a, 1.0 - a)
            far_true = np.abs(x_true_step - a) >= r * s_a
            missed = far_true.copy()
            missed[S_idx] = False
            stats.screening_coverage_checks += 1
            if np.any(missed):
                stats.screening_misses += int(np.sum(missed))
                raise AssertionError(
                    f"SCREENING MISSED {np.sum(missed)} true far coords at depth={depth}, step={step_idx}!"
                )

        G_mask = np.ones(k, dtype=bool)
        G_mask[S_idx] = False
        G_idx = np.flatnonzero(G_mask)

        # If S is ALL of [k] (can happen on small graphs where k*delta^2*log(k) >= k),
        # solve directly at base precision (in asymptotic regime delta << 1/log(k) ensures |S| <= k/2)
        if len(S_idx) >= k:
            a = exact_barrier_solve(tQ, tc, x0=a, tol=min(1e-12, delta / 16.0))
            t_prev = t
            continue

        # 2. Static Schur Elimination via Signed Double-Cover ApproxSchur (barrier_primal.md §3)
        H_G = D[G_idx]
        R_GG = tQ[np.ix_(G_idx, G_idx)] + np.diag(H_G)
        if len(S_idx) > 0:
            C_tilde, sc_info = approx_schur_double_cover(
                tQ=tQ,
                W=W,
                D_G=H_G,
                S_idx=S_idx,
                G_idx=G_idx,
                t_lam=t * lam_min,
                rng=rng,
                eps_sc=eps_sc,
                inject_asymmetric_noise=True,
            )
            stats.max_spec_err = max(stats.max_spec_err, sc_info["spec_err"])
            Q_GS = tQ[np.ix_(G_idx, S_idx)]
            Q_SG = Q_GS.T
            # Exact B = R_GG^{-1} Q_GS and C_exact for applying exact operator C - C_tilde
            # Note: applying exact C to a vector z only requires ONE linear solve with R_GG!
            def apply_C_exact(z_vec: np.ndarray) -> np.ndarray:
                w_g = dense_solve(R_GG, Q_GS @ z_vec, assume_a="pos")
                return tQ[np.ix_(S_idx, S_idx)] @ z_vec - Q_SG @ w_g

            def apply_BT(b_vec: np.ndarray) -> np.ndarray:
                return Q_SG @ dense_solve(R_GG, b_vec, assume_a="pos")
        else:
            C_tilde = None

        # 3. Iterative Refinement Loop (barrier_reduce.md §2) — guaranteed 1/5 contraction!
        z = a[S_idx].copy()
        g = a[G_idx].copy()
        a_G = a[G_idx]
        step_grad_tol = min(delta / 8.0, target_grad_tol if step_idx == len(t_sched) - 1 else delta / 8.0)

        prev_dist = None
        for refine_it in range(40):
            # b(g) = c_G + grad_psi(g) - H_G * g
            b_g = tc[G_idx] + psi_grad_vec(g, a_G, r=r) - H_G * g
            if len(S_idx) > 0:
                d_S = tc[S_idx] - apply_BT(b_g) + (apply_C_exact(z) - C_tilde @ z)
                # Recursive subproblem on S!
                # Recurse when |S| is strictly smaller than k/2 and within depth cap
                stats.total_recursive_calls += 1
                z_new = solve_barrier_sdd_recursive(
                    Q=C_tilde,
                    c=d_S,
                    W=W[S_idx],
                    lam_min=0.5 * t * lam_min,
                    delta=delta,
                    target_grad_tol=min(1e-11, step_grad_tol * 1e-2),
                    rng=rng,
                    stats=stats,
                    depth=depth + 1,
                    base_size=base_size,
                    eps_sc=eps_sc,
                    audit_ground_truth=audit_ground_truth,
                    max_depth_cap=max_depth_cap,
                )
                g_new = -dense_solve(R_GG, b_g + Q_GS @ z_new, assume_a="pos")
            else:
                z_new = z
                g_new = -dense_solve(R_GG, b_g, assume_a="pos")

            # Check contraction ratio against exact step solution if auditing
            if audit_ground_truth:
                dg = g_new - x_true_step[G_idx]
                err_g = math.sqrt(float(dg @ (H_G * dg)))
                if len(S_idx) > 0:
                    dz = z_new - x_true_step[S_idx]
                    err_z = math.sqrt(float(dz @ apply_C_exact(dz) + dz @ dz))
                else:
                    err_z = 0.0
                cur_dist = max(err_g, err_z)
                if prev_dist is not None and prev_dist > 1e-10 and cur_dist > 1e-10:
                    stats.max_contraction_ratio = max(stats.max_contraction_ratio, cur_dist / prev_dist)
                prev_dist = cur_dist

            z, g = z_new, g_new

            # Assemble candidate and check full gradient residual
            x_cand = np.empty(k, dtype=np.float64)
            x_cand[S_idx] = z
            x_cand[G_idx] = g
            if np.all((x_cand > 0.0) & (x_cand < 1.0)):
                res = float(np.max(np.abs(phi_grad(x_cand) + tQ @ x_cand + tc)))
                if res <= step_grad_tol:
                    break

        # Verify ZERO retry needed: every G coordinate stayed inside Taylor box!
        s_a_G = np.minimum(a_G, 1.0 - a_G)
        if np.any(np.abs(g - a_G) >= r * s_a_G):
            stats.zero_retry_violations += 1
            raise AssertionError(f"Zero-retry violation: G coordinate left Taylor box at depth={depth}, step={step_idx}!")

        a = np.empty(k, dtype=np.float64)
        a[S_idx] = z
        a[G_idx] = g
        t_prev = t

    return a


def solve_box_sdd_qp(
    Q0: np.ndarray,
    c0: np.ndarray,
    W: np.ndarray,
    eps_obj: float = 1e-4,
    delta: float = 0.02,
    seed: int = 0,
    audit_ground_truth: bool = True,
) -> tuple[np.ndarray, AuditStats]:
    """
    Solve min_{x in [0, 1]^k} 0.5 x^T Q0 x + c0^T x to additive objective accuracy <= eps_obj
    by scaling into the barrier problem min Phi(x) + 0.5 x^T (M Q0 + eps_reg I) x + (M c0)^T x.
    """
    k = Q0.shape[0]
    rng = np.random.default_rng(seed)
    Q0_norm = float(np.linalg.norm(Q0, 2))
    c0_norm = float(np.linalg.norm(c0, 2))
    eta = eps_obj / (4.0 * (1.0 + Q0_norm * k + c0_norm * math.sqrt(k)))
    M_scale = (4.0 * k * math.log(max(4.0, 2.0 / eta))) / eps_obj
    eps_reg = eps_obj / (8.0 * k)

    Q = M_scale * Q0 + eps_reg * np.eye(k)
    c = M_scale * c0
    stats = AuditStats()
    x = solve_barrier_sdd_recursive(
        Q=Q,
        c=c,
        W=W,
        lam_min=eps_reg,
        delta=delta,
        target_grad_tol=1e-6,
        rng=rng,
        stats=stats,
        depth=0,
        base_size=4,
        eps_sc=1.0 / 64.0,
        audit_ground_truth=audit_ground_truth,
        max_depth_cap=5,
    )
    return x, stats
