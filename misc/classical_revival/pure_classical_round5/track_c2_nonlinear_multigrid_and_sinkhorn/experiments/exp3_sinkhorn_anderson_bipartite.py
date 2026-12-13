"""
Part II Experiment 3:
1967 Sinkhorn-Knopp / Bregman Scaling + 1964 Polyak Momentum + 1965 Anderson Acceleration
+ 1958 Dulmage-Mendelsohn & 1981 Karp-Sipser Peeling on Sparse Bipartite Matching (m = O(n)).

Tests 5 Sparse Bipartite Matching Families:
  1. 3D Grid Bipartite (L = 4, 6, 8, 10)  [n = 32..500 per side, D = Theta(L), gamma = Theta(1/L^2)]
  2. DinicTower Bipartite (k = 8, 16, 24) [long alternating paths, 2-core (no trivial leaves!)]
  3. Random d-Regular Bipartite (n = 64, 128, 256, 512, d = 4) [expander: gamma = Theta(1), D = O(log n)]
  4. Alternating-Path / Asymmetric Cycle Chain (n = 32, 64, 128, 256) [1D worst-case: gamma = Theta(1/n^2)]
  5. Imperfect Dulmage-Mendelsohn Core Bipartite (n = 64, 128, 256) [non-trivial D, A, C components!]

Tests 4 Purely O(m)-Per-Step Classical Algorithms (ZERO Laplacian Solves!):
  (S1) Plain Sinkhorn-Knopp / Bregman Inequality Scaling (1967)
  (S2) Sinkhorn + Over-Relaxation / Polyak Momentum (1964)
  (S3) Sinkhorn + Safeguarded Anderson Acceleration (1965, m_AA = 5, 10, 20)
  (S4) Entropic tau-Homotopy + Anderson Acceleration + Karp-Sipser / DM Peeling + Exact Rounding Check

Cross-checks EVERY rounded matching against exact Hopcroft-Karp |M*| via scipy.sparse.csgraph!
Also measures exact local Sinkhorn Jacobian spectral gap gamma = 1 - lambda_2!
"""

import math
import time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import maximum_bipartite_matching
import scipy.sparse.linalg as spla


# ---------------------------------------------------------------------------
# Ground-Truth Exact Matching & 1958 Dulmage-Mendelsohn Decomposition
# ---------------------------------------------------------------------------
def exact_matching_and_dm(nL, nR, u_arr, v_arr):
    """
    Compute exact maximum cardinality matching |M*| and exact 1958 Dulmage-Mendelsohn
    decomposition (D_L, A_R, C_L, D_R, A_L, C_R) via Hopcroft-Karp + alternating BFS.
    """
    m = len(u_arr)
    A = sp.csr_matrix((np.ones(m, dtype=np.int8), (u_arr, v_arr)), shape=(nL, nR))
    match_L = maximum_bipartite_matching(A, perm_type="column")  # match_L[i] = j or -1
    M_star = int(np.sum(match_L >= 0))

    match_R = np.full(nR, -1, dtype=np.int64)
    for i, j in enumerate(match_L):
        if j >= 0:
            match_R[j] = i

    # Build adjacency lists
    adjL = [[] for _ in range(nL)]
    adjR = [[] for _ in range(nR)]
    for u, v in zip(u_arr, v_arr):
        adjL[int(u)].append(int(v))
        adjR[int(v)].append(int(u))

    # Alternating BFS from unmatched L vertices -> D_L (reachable in L) and A_R (reachable in R)
    visL = np.zeros(nL, dtype=bool)
    visR = np.zeros(nR, dtype=bool)
    q = []
    for i in range(nL):
        if match_L[i] < 0:
            visL[i] = True
            q.append(i)
    for i in q:
        for j in adjL[i]:
            if not visR[j]:
                visR[j] = True
                i2 = int(match_R[j])
                if i2 >= 0 and not visL[i2]:
                    visL[i2] = True
                    q.append(i2)
    D_L = visL
    A_R = visR

    # Alternating BFS from unmatched R vertices -> D_R (reachable in R) and A_L (reachable in L)
    visL2 = np.zeros(nL, dtype=bool)
    visR2 = np.zeros(nR, dtype=bool)
    q2 = []
    for j in range(nR):
        if match_R[j] < 0:
            visR2[j] = True
            q2.append(j)
    for j in q2:
        for i in adjR[j]:
            if not visL2[i]:
                visL2[i] = True
                j2 = int(match_L[i])
                if j2 >= 0 and not visR2[j2]:
                    visR2[j2] = True
                    q2.append(j2)
    D_R = visR2
    A_L = visL2
    C_L = (~D_L) & (~A_L)
    C_R = (~D_R) & (~A_R)
    return M_star, (int(D_L.sum()), int(A_R.sum()), int(C_L.sum()), int(D_R.sum()), int(A_L.sum()), int(C_R.sum()))


# ---------------------------------------------------------------------------
# 1981 Karp-Sipser O(m) Degree-1 Peeling
# ---------------------------------------------------------------------------
def karp_sipser_peel(nL, nR, u_arr, v_arr):
    """
    Exact O(m) Karp-Sipser (1981) peeling of degree-1 vertices.
    Any degree-1 vertex has a provably optimal greedy match (never decreases |M*|!).
    Returns (peeled_matches, rem_nL, rem_nR, rem_u, rem_v, orig_L_idx, orig_R_idx).
    """
    adjL = [[] for _ in range(nL)]
    adjR = [[] for _ in range(nR)]
    for u, v in zip(u_arr, v_arr):
        adjL[int(u)].append(int(v))
        adjR[int(v)].append(int(u))

    degL = [len(adjL[i]) for i in range(nL)]
    degR = [len(adjR[j]) for j in range(nR)]
    aliveL = [True] * nL
    aliveR = [True] * nR

    qL = [i for i in range(nL) if degL[i] == 1]
    qR = [j for j in range(nR) if degR[j] == 1]
    matches = []

    def remove_L(u):
        aliveL[u] = False
        for v in adjL[u]:
            if aliveR[v]:
                degR[v] -= 1
                if degR[v] == 1:
                    qR.append(v)

    def remove_R(v):
        aliveR[v] = False
        for u in adjR[v]:
            if aliveL[u]:
                degL[u] -= 1
                if degL[u] == 1:
                    qL.append(u)

    while qL or qR:
        while qL:
            u = qL.pop()
            if not aliveL[u] or degL[u] != 1:
                continue
            # Find the unique alive neighbor
            nb = -1
            for v in adjL[u]:
                if aliveR[v]:
                    nb = v
                    break
            if nb >= 0:
                matches.append((u, nb))
                remove_L(u)
                remove_R(nb)
        while qR:
            v = qR.pop()
            if not aliveR[v] or degR[v] != 1:
                continue
            nb = -1
            for u in adjR[v]:
                if aliveL[u]:
                    nb = u
                    break
            if nb >= 0:
                matches.append((nb, v))
                remove_L(nb)
                remove_R(v)

    remL = [i for i in range(nL) if aliveL[i] and degL[i] > 0]
    remR = [j for j in range(nR) if aliveR[j] and degR[j] > 0]
    mapL = {u: idx for idx, u in enumerate(remL)}
    mapR = {v: idx for idx, v in enumerate(remR)}
    ru, rv = [], []
    for u, v in zip(u_arr, v_arr):
        ui, vi = int(u), int(v)
        if ui in mapL and vi in mapR:
            ru.append(mapL[ui])
            rv.append(mapR[vi])
    return matches, len(remL), len(remR), np.array(ru, dtype=np.int64), np.array(rv, dtype=np.int64)


# ---------------------------------------------------------------------------
# Sparse Bipartite Matching Benchmark Suite (5 Classical Families)
# ---------------------------------------------------------------------------
def build_3d_grid_bipartite(L):
    """L x L x L 3D Grid split by parity (x+y+z) mod 2. Even L => nL = nR = L^3/2, perfect matching."""
    idx_L = {}
    idx_R = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                if (x + y + z) % 2 == 0:
                    idx_L[(x, y, z)] = len(idx_L)
                else:
                    idx_R[(x, y, z)] = len(idx_R)
    u_list, v_list = [], []
    for (x, y, z), u in idx_L.items():
        for dx, dy, dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
            nb = (x + dx, y + dy, z + dz)
            if nb in idx_R:
                u_list.append(u)
                v_list.append(idx_R[nb])
    return len(idx_L), len(idx_R), np.array(u_list, dtype=np.int64), np.array(v_list, dtype=np.int64)


def build_alternating_cycle_chain(n):
    """
    1D worst-case spectral gap (gamma = Theta(1/n^2), D = Theta(n)) bipartite 2-core!
    Even cycle u_i -- v_i -- u_{i+1} (all degree 2) PLUS an asymmetric shortcut chord
    and a slight degree-3 bump at the ends so it is NON-REGULAR (non-trivial Sinkhorn scaling!)
    with a unique or near-unique max matching structure and O(n) augmenting path propagation!
    Actually: build a 1D chain of n pairs (u_i, v_i) where:
      - matching edges (u_i, v_i) for i=0..n-1
      - alternating edges (u_{i+1}, v_i) for i=0..n-2
      - to make it a 2-core (no Karp-Sipser degree-1 leaves!) while STILL keeping D = Theta(n):
        attach a small 4-cycle gadget at u_0 and at v_{n-1} so ALL vertices have degree >= 2,
        while information from the two ends MUST travel across all n links!
    """
    u_list, v_list = [], []
    # Main chain: u_0..u_{n-1}, v_0..v_{n-1}
    for i in range(n):
        u_list.append(i); v_list.append(i)
        if i + 1 < n:
            u_list.append(i + 1); v_list.append(i)
    # Add small asymmetric degree-3/2-core caps at both ends (so min deg >= 2, NO cycle wrap-around!)
    # Left cap: u_0 connects to v_1 (creating 2-core without wrapping around!)
    u_list.append(0); v_list.append(1)
    # Right cap: u_{n-2} connects to v_{n-1}
    u_list.append(n - 2); v_list.append(n - 1)
    # Deduplicate
    edges = sorted(set(zip(u_list, v_list)))
    u_arr = np.array([e[0] for e in edges], dtype=np.int64)
    v_arr = np.array([e[1] for e in edges], dtype=np.int64)
    return n, n, u_arr, v_arr


def build_dinic_tower_bipartite(k):
    """
    Bipartite DinicTower(k): k parallel alternating ladders of lengths 4, 6, ..., 2k+2
    sharing a small hub core (L_hub, R_hub), min degree >= 2 (no trivial Karp-Sipser peeling!).
    Forces multi-scale alternating path propagation up to length Theta(k).
    """
    edges = set()
    # Core hubs: 0 on L, 0 on R, plus 1 on L, 1 on R
    nL = 2
    nR = 2
    edges.add((0, 0)); edges.add((0, 1)); edges.add((1, 0)); edges.add((1, 1))
    for j in range(1, k + 1):
        # Chain of length L_j = j + 1 pairs connecting hub 0 to hub 1
        L_j = j + 1
        l_nodes = [nL + i for i in range(L_j)]
        r_nodes = [nR + i for i in range(L_j)]
        nL += L_j
        nR += L_j
        # Connect chain to hubs
        edges.add((0, r_nodes[0]))
        edges.add((l_nodes[-1], 1))
        for i in range(L_j):
            edges.add((l_nodes[i], r_nodes[i]))
            if i + 1 < L_j:
                edges.add((l_nodes[i], r_nodes[i + 1]))
        # Close degree-2 at endpoints without shortcutting the length
        edges.add((l_nodes[0], r_nodes[1] if L_j > 1 else 0))
        edges.add((l_nodes[-2] if L_j > 1 else 1, r_nodes[-1]))
    edges = sorted(edges)
    return nL, nR, np.array([e[0] for e in edges], dtype=np.int64), np.array([e[1] for e in edges], dtype=np.int64)


def build_random_d_regular_bipartite(n, d=4, seed=42):
    """Random d-regular bipartite expander (n per side, d=4). Perfect matching guaranteed by Hall's theorem."""
    rng = np.random.RandomState(seed)
    edges = set()
    # Guarantee perfect matching by including identity permutation + (d-1) random permutations
    for i in range(n):
        edges.add((i, i))
    for _ in range(d - 1):
        perm = rng.permutation(n)
        for i in range(n):
            edges.add((i, int(perm[i])))
    edges = sorted(edges)
    return n, n, np.array([e[0] for e in edges], dtype=np.int64), np.array([e[1] for e in edges], dtype=np.int64)


def build_imperfect_dm_core(n, seed=77):
    """
    Imperfect Bipartite Graph with non-trivial 1958 Dulmage-Mendelsohn (D, A, C) decomposition!
    - Component 1 (Over-constrained L: D_L of size n/2 matched to A_R of size n/4, all deg >= 2)
    - Component 2 (Square 2-core C: n/4 x n/4 non-regular ladder/grid)
    - Component 3 (Under-constrained R: A_L of size n/4 matched to D_R of size n/2, all deg >= 2)
    - Plus ONE-WAY forbidden DM edges from A_L -> C_R, C_L -> A_R, A_L -> A_R (which NEVER belong
      to any max matching and MUST be driven to 0 by Sinkhorn / Bregman scaling!).
    Total size: nL = nR = n, |M*| = 3n/4 < n, min-deg >= 2 (pure 2-core!).
    """
    rng = np.random.RandomState(seed)
    q = n // 4
    nL = 4 * q
    nR = 4 * q
    # Partition L: D_L = [0..2q), C_L = [2q..3q), A_L = [3q..4q)
    # Partition R: A_R = [0..q),  C_R = [q..2q),  D_R = [2q..4q)
    edges = set()

    # D_L (2q) <-> A_R (q): every u in D_L connects to 3 nodes in A_R (Hall deficiency = q!)
    for i in range(2 * q):
        edges.add((i, i % q))
        edges.add((i, (i + 1) % q))
        edges.add((i, (i + 3) % q))

    # C_L (q) <-> C_R (q): non-regular bipartite chain/ladder (perfect matching of size q)
    for i in range(q):
        edges.add((2 * q + i, q + i))
        if i + 1 < q:
            edges.add((2 * q + i + 1, q + i))
    edges.add((2 * q, q + 1))
    edges.add((2 * q + q - 2, q + q - 1))

    # A_L (q) <-> D_R (2q): every v in D_R connects to 3 nodes in A_L
    for j in range(2 * q):
        edges.add((3 * q + (j % q), 2 * q + j))
        edges.add((3 * q + ((j + 1) % q), 2 * q + j))
        edges.add((3 * q + ((j + 3) % q), 2 * q + j))

    # Forbidden cross-DM edges (NEVER in any max matching, confuse naive greedy & test DM discovery!)
    # C_L -> A_R (legal in DM!), A_L -> C_R (legal in DM!), A_L -> A_R (legal in DM!)
    for i in range(q):
        edges.add((2 * q + i, i % q))          # C_L -> A_R
        edges.add((3 * q + i, q + (i % q)))    # A_L -> C_R
        edges.add((3 * q + i, (i + 1) % q))    # A_L -> A_R

    edges = sorted(edges)
    return nL, nR, np.array([e[0] for e in edges], dtype=np.int64), np.array([e[1] for e in edges], dtype=np.int64)


# ---------------------------------------------------------------------------
# Fast Vectorized O(m) Sparse Log-Sum-Exp & Bregman/Sinkhorn Operator T(c)
# ---------------------------------------------------------------------------
def sparse_logsumexp_by_group(vals, group_idx, n_groups):
    """Exact numerically stable segmented logsumexp in O(m) vectorized NumPy."""
    max_g = np.full(n_groups, -np.inf, dtype=np.float64)
    np.maximum.at(max_g, group_idx, vals)
    shifted = np.exp(vals - max_g[group_idx])
    sum_g = np.bincount(group_idx, weights=shifted, minlength=n_groups)
    out = np.full(n_groups, -np.inf, dtype=np.float64)
    valid = sum_g > 0.0
    out[valid] = max_g[valid] + np.log(sum_g[valid])
    return out


def sinkhorn_bregman_step(c, nL, nR, u_arr, v_arr, log_K, ineq_mode=True):
    """
    One exact O(m) Sinkhorn-Knopp / Bregman inequality pass:
      r_i = min(0, -logsumexp_{j~i}(c_j + log_K_{ij}))   [or without min(0,.) if equality mode]
      c_j_new = min(0, -logsumexp_{i~j}(r_i + log_K_{ij}))
    Returns (r, c_new).
    """
    lse_r = sparse_logsumexp_by_group(c[v_arr] + log_K, u_arr, nL)
    if ineq_mode:
        r = np.minimum(0.0, -lse_r)
        r = np.where(np.isfinite(lse_r), r, 0.0)
    else:
        r = np.where(np.isfinite(lse_r), -lse_r, 0.0)

    lse_c = sparse_logsumexp_by_group(r[u_arr] + log_K, v_arr, nR)
    if ineq_mode:
        c_new = np.minimum(0.0, -lse_c)
        c_new = np.where(np.isfinite(lse_c), c_new, 0.0)
    else:
        c_new = np.where(np.isfinite(lse_c), -lse_c, 0.0)
        # Fix gauge for equality mode: shift mean(c) = 0
        c_new -= np.mean(c_new)
    return r, c_new


def compute_primal_and_violation(r, c, nL, nR, u_arr, v_arr, log_K, ineq_mode=True):
    """Compute sparse primal matrix X_e = exp(r[u] + c[v] + log_K) and L1 marginal error."""
    log_x = r[u_arr] + c[v_arr] + log_K
    # Clip for safety
    x = np.exp(np.clip(log_x, -500.0, 50.0))
    row_s = np.bincount(u_arr, weights=x, minlength=nL)
    col_s = np.bincount(v_arr, weights=x, minlength=nR)
    if ineq_mode:
        # KKT residual: violation of <= 1 AND complementary slackness r_i * (1 - row_s_i) = 0
        row_viol = np.maximum(0.0, row_s - 1.0) + np.where(r < -1e-9, np.abs(row_s - 1.0), 0.0)
        col_viol = np.maximum(0.0, col_s - 1.0) + np.where(c < -1e-9, np.abs(col_s - 1.0), 0.0)
        err = float(np.sum(row_viol) + np.sum(col_viol)) / max(1, nL)
    else:
        err = float(np.sum(np.abs(row_s - 1.0)) + np.sum(np.abs(col_s - 1.0))) / max(1, nL)
    return x, err


def greedy_round_matching(nL, nR, u_arr, v_arr, x_vals):
    """O(m log m) greedy rounding of fractional Sinkhorn matrix X to a valid integral matching."""
    order = np.argsort(-x_vals)
    usedL = np.zeros(nL, dtype=bool)
    usedR = np.zeros(nR, dtype=bool)
    cnt = 0
    for idx in order:
        if x_vals[idx] <= 1e-12:
            break
        u = int(u_arr[idx])
        v = int(v_arr[idx])
        if not usedL[u] and not usedR[v]:
            usedL[u] = True
            usedR[v] = True
            cnt += 1
    return cnt


def compute_sinkhorn_spectral_gap(nL, nR, u_arr, v_arr, x_vals):
    """
    Compute exact second largest eigenvalue lambda_2 of the Sinkhorn local contraction
    matrix M = D_c^{-1} X^T D_r^{-1} X (symmetrized S = D_c^{-1/2} X^T D_r^{-1} X D_c^{-1/2})!
    """
    X = sp.csr_matrix((x_vals, (u_arr, v_arr)), shape=(nL, nR))
    dr = np.asarray(X.sum(axis=1)).ravel()
    dc = np.asarray(X.sum(axis=0)).ravel()
    inv_dr = np.where(dr > 1e-12, 1.0 / dr, 0.0)
    inv_sqrt_dc = np.where(dc > 1e-12, 1.0 / np.sqrt(dc), 0.0)

    # S is nR x nR symmetric PSD with eigenvalues in [0, 1]
    A = X.T.multiply(inv_sqrt_dc[:, None]).tocsr()
    S = (A.multiply(inv_dr[None, :])).dot(A.T).tocsr()
    if nR <= 600:
        evals = np.linalg.eigvalsh(S.toarray())
        evals = np.sort(evals)[::-1]
    else:
        try:
            evals = spla.eigsh(S, k=min(6, nR - 2), which="LA", return_eigenvectors=False)
            evals = np.sort(evals)[::-1]
        except Exception:
            return float("nan")
    # Find largest eigenvalue strictly < 1 - 1e-9 (handles multiple connected components if any)
    for ev in evals[1:]:
        if ev < 1.0 - 1e-9:
            return max(0.0, 1.0 - float(ev))
    return max(0.0, 1.0 - float(evals[1])) if len(evals) > 1 else 1.0


# ---------------------------------------------------------------------------
# 4 Purely O(m)-Per-Step Classical Scaling Solvers (S1, S2, S3, S4)
# ---------------------------------------------------------------------------
def run_s1_plain(nL, nR, u_arr, v_arr, log_K, ineq_mode=True, tol=1e-4, max_passes=5000, c_init=None):
    c = np.zeros(nR) if c_init is None else c_init.copy()
    r = np.zeros(nL)
    for it in range(1, max_passes + 1):
        r, c_new = sinkhorn_bregman_step(c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
        c = c_new
        if it <= 30 or it % 5 == 0:
            x, err = compute_primal_and_violation(r, c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
            if err < tol:
                return it, r, c, x, err
    x, err = compute_primal_and_violation(r, c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
    return None, r, c, x, err


def run_s2_overrelax(nL, nR, u_arr, v_arr, log_K, beta=1.65, ineq_mode=True, tol=1e-4, max_passes=5000, c_init=None):
    """Sinkhorn + Classical Over-Relaxation / Polyak Momentum (1964) in log-potential space."""
    c = np.zeros(nR) if c_init is None else c_init.copy()
    r = np.zeros(nL)
    for it in range(1, max_passes + 1):
        r, c_t = sinkhorn_bregman_step(c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
        c_next = (1.0 - beta) * c + beta * c_t
        if ineq_mode:
            c_next = np.minimum(0.0, c_next)
        else:
            c_next -= np.mean(c_next)
        # Safeguard against divergence on stiff graphs
        if not np.all(np.isfinite(c_next)) or np.max(np.abs(c_next)) > 1e6:
            c_next = c_t
            beta = max(1.0, 0.5 * (1.0 + beta))
        c = c_next
        if it <= 30 or it % 5 == 0:
            r_chk, _ = sinkhorn_bregman_step(c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
            x, err = compute_primal_and_violation(r_chk, c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
            if err < tol:
                return it, r_chk, c, x, err
    r_chk, _ = sinkhorn_bregman_step(c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
    x, err = compute_primal_and_violation(r_chk, c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
    return None, r_chk, c, x, err


def run_s3_anderson(nL, nR, u_arr, v_arr, log_K, m_aa=10, ineq_mode=True, tol=1e-4, max_passes=3000, c_init=None, reg=1e-10):
    """
    1965 Anderson Acceleration (Type-II, Walker-Ni 2011) on Sinkhorn/Bregman fixed point c = T(c).
    Cost per pass: 1 sparse Sinkhorn pass O(m) + tiny m_aa x m_aa least-squares O(m_aa^2 n).
    ZERO graph Laplacian solves!
    """
    c = np.zeros(nR) if c_init is None else c_init.copy()
    r = np.zeros(nL)
    C_hist = []  # past iterates c_k
    G_hist = []  # past residuals g_k = T(c_k) - c_k
    best_gnorm = float("inf")

    for it in range(1, max_passes + 1):
        r, Tc = sinkhorn_bregman_step(c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
        g = Tc - c
        gnorm = float(np.linalg.norm(g))

        # Convergence check
        if it <= 30 or it % 3 == 0 or gnorm < 1e-2:
            x, err = compute_primal_and_violation(r, Tc, nL, nR, u_arr, v_arr, log_K, ineq_mode)
            if err < tol:
                return it, r, Tc, x, err

        # Safeguard restart if AA spiked wildly
        if gnorm > 20.0 * max(best_gnorm, 1e-8) and len(G_hist) > 1:
            C_hist.clear()
            G_hist.clear()
            c = Tc
            continue
        if gnorm < best_gnorm:
            best_gnorm = gnorm

        C_hist.append(c.copy())
        G_hist.append(g.copy())
        if len(C_hist) > m_aa + 1:
            C_hist.pop(0)
            G_hist.pop(0)

        k = len(G_hist) - 1
        if k == 0:
            c = Tc
        else:
            # Solve min || dG * gamma - g_k ||^2 + reg ||gamma||^2 via normal equations (k x k)
            dG = np.column_stack([G_hist[i + 1] - G_hist[i] for i in range(k)])  # nR x k
            dC = np.column_stack([C_hist[i + 1] - C_hist[i] for i in range(k)])  # nR x k
            H = dG.T @ dG
            scale = max(float(np.trace(H)) / k, 1e-20)
            H_reg = H + reg * scale * np.eye(k)
            rhs = dG.T @ g
            try:
                gamma = np.linalg.solve(H_reg, rhs)
            except np.linalg.LinAlgError:
                gamma = np.linalg.lstsq(H_reg, rhs, rcond=None)[0]
            # Anderson update: c_new = Tc - (dC + dG) @ gamma
            c_aa = Tc - (dC + dG) @ gamma
            if ineq_mode:
                c_aa = np.minimum(0.0, c_aa)
            else:
                c_aa -= np.mean(c_aa)
            if np.all(np.isfinite(c_aa)) and np.max(np.abs(c_aa)) < 1e6:
                c = c_aa
            else:
                C_hist.clear()
                G_hist.clear()
                c = Tc

    r, Tc = sinkhorn_bregman_step(c, nL, nR, u_arr, v_arr, log_K, ineq_mode)
    x, err = compute_primal_and_violation(r, Tc, nL, nR, u_arr, v_arr, log_K, ineq_mode)
    return None, r, Tc, x, err


def run_s4_homotopy_aa_peel(nL, nR, u_arr, v_arr, M_star, seed=99):
    """
    (S4) Full Classical Pipeline:
      1. 1981 Karp-Sipser degree-1 peeling (O(m), 0 passes)
      2. Entropic tau-Homotopy (tau: 0.5 -> 0.15 -> 0.05 -> 0.015 -> 0.005)
         with small tie-breaking weights w_e = 1 - eps_tie * U(0,1)
         and 1965 Anderson Acceleration (m_AA = 10)
      3. Check exact greedy rounding after each stage -> stop as soon as |M_rounded| == |M*|!
    Returns (total_passes, peeled_cnt, final_matched, exact_hit).
    """
    peeled, rnL, rnR, ru, rv = karp_sipser_peel(nL, nR, u_arr, v_arr)
    peeled_cnt = len(peeled)
    if peeled_cnt >= M_star or len(ru) == 0:
        return 0, peeled_cnt, peeled_cnt, (peeled_cnt == M_star)

    rng = np.random.RandomState(seed)
    # Small tie-breaking cost in [0, 0.05] so unique integral optimum emerges as tau -> 0
    w_edge = 1.0 - 0.05 * rng.rand(len(ru))

    c = np.zeros(rnR)
    tot_passes = 0
    best_M = peeled_cnt
    # Homotopy schedule
    schedule = [(0.5, 1e-2, 400), (0.15, 5e-3, 500), (0.05, 2e-3, 800), (0.015, 1e-3, 1200), (0.005, 1e-3, 1500)]
    prev_tau = None
    for tau, stage_tol, stage_max in schedule:
        if prev_tau is not None:
            # Rescale log-potential c ~ -beta / tau for exact warm start!
            c = c * (prev_tau / tau)
        prev_tau = tau
        log_K = w_edge / tau
        it, r, c, x, err = run_s3_anderson(
            rnL, rnR, ru, rv, log_K, m_aa=10, ineq_mode=True, tol=stage_tol, max_passes=stage_max, c_init=c
        )
        used = it if it is not None else stage_max
        tot_passes += used
        m_rnd = peeled_cnt + greedy_round_matching(rnL, rnR, ru, rv, x)
        if m_rnd > best_M:
            best_M = m_rnd
        if best_M == M_star:
            return tot_passes, peeled_cnt, best_M, True
    return tot_passes, peeled_cnt, best_M, (best_M == M_star)


def fmt(v):
    return "FAIL" if v is None else f"{v}"


def main():
    print("=" * 124)
    print("PART II-A: Fixed-Temperature Entropic Scaling (tau = 0.2, slight tie-break, tol = 1e-4) — Exact Rate vs Spectral Gap gamma!")
    print("=" * 124)
    hdr = (
        f"{'Instance':22s} {'n':>4s} {'m':>5s} {'M*':>4s} {'gamma':>8s} | "
        f"{'S1:Plain':>8s} | {'S2:OR1.65':>9s} | "
        f"{'S3:AA(5)':>8s} {'S3:AA(10)':>9s} {'S3:AA(20)':>9s} | "
        f"{'S4:Hom+AA+KS[M/M*]':>20s}"
    )
    print(hdr)
    print("-" * len(hdr))

    cases = [
        ("3DGridBip(L=4)", build_3d_grid_bipartite(4), False),
        ("3DGridBip(L=6)", build_3d_grid_bipartite(6), False),
        ("3DGridBip(L=8)", build_3d_grid_bipartite(8), False),
        ("3DGridBip(L=10)", build_3d_grid_bipartite(10), False),
        ("DinicTowerBip(k=8)", build_dinic_tower_bipartite(8), False),
        ("DinicTowerBip(k=16)", build_dinic_tower_bipartite(16), False),
        ("DinicTowerBip(k=24)", build_dinic_tower_bipartite(24), False),
        ("Rand4Reg(n=64)", build_random_d_regular_bipartite(64, 4), False),
        ("Rand4Reg(n=128)", build_random_d_regular_bipartite(128, 4), False),
        ("Rand4Reg(n=256)", build_random_d_regular_bipartite(256, 4), False),
        ("Rand4Reg(n=512)", build_random_d_regular_bipartite(512, 4), False),
        ("AltChain(n=32)", build_alternating_cycle_chain(32), False),
        ("AltChain(n=64)", build_alternating_cycle_chain(64), False),
        ("AltChain(n=128)", build_alternating_cycle_chain(128), False),
        ("AltChain(n=256)", build_alternating_cycle_chain(256), False),
        ("ImperfectDM(n=64)", build_imperfect_dm_core(64), True),
        ("ImperfectDM(n=128)", build_imperfect_dm_core(128), True),
        ("ImperfectDM(n=256)", build_imperfect_dm_core(256), True),
    ]

    for name, (nL, nR, u_arr, v_arr), is_imperfect in cases:
        t0 = time.time()
        M_star, dm_stats = exact_matching_and_dm(nL, nR, u_arr, v_arr)
        rng = np.random.RandomState(123)
        # Fixed temperature tau = 0.2 with small tie-breaking cost c_e in [0, 0.2]
        # (so even d-regular graphs are non-trivial scaling problems!)
        tau = 0.2
        w_edge = 1.0 - 0.2 * rng.rand(len(u_arr))
        log_K = w_edge / tau

        # Run S1, S2, S3 (all in exact inequality Bregman mode for imperfect, equality mode for perfect!)
        ineq = is_imperfect
        it1, _, _, x1, _ = run_s1_plain(nL, nR, u_arr, v_arr, log_K, ineq_mode=ineq, tol=1e-4, max_passes=6000)
        it2, _, _, _, _ = run_s2_overrelax(nL, nR, u_arr, v_arr, log_K, beta=1.65, ineq_mode=ineq, tol=1e-4, max_passes=6000)
        it3_5, _, _, _, _ = run_s3_anderson(nL, nR, u_arr, v_arr, log_K, m_aa=5, ineq_mode=ineq, tol=1e-4, max_passes=3000)
        it3_10, _, _, x3, _ = run_s3_anderson(nL, nR, u_arr, v_arr, log_K, m_aa=10, ineq_mode=ineq, tol=1e-4, max_passes=3000)
        it3_20, _, _, _, _ = run_s3_anderson(nL, nR, u_arr, v_arr, log_K, m_aa=20, ineq_mode=ineq, tol=1e-4, max_passes=3000)

        # Compute exact local Sinkhorn Jacobian spectral gap gamma = 1 - lambda_2 at converged X*
        gamma = compute_sinkhorn_spectral_gap(nL, nR, u_arr, v_arr, x3)

        # Run S4 full exact-matching pipeline (tau-homotopy + AA + Karp-Sipser + Exact Rounding!)
        p4, ks_peel, m4, hit4 = run_s4_homotopy_aa_peel(nL, nR, u_arr, v_arr, M_star)

        s4_str = f"{p4}({m4}/{M_star}){'OK' if hit4 else '!!'}"
        dt = time.time() - t0
        print(
            f"{name:22s} {nL:4d} {len(u_arr):5d} {M_star:4d} {gamma:8.2e} | "
            f"{fmt(it1):>8s} | {fmt(it2):>9s} | "
            f"{fmt(it3_5):>8s} {fmt(it3_10):>9s} {fmt(it3_20):>9s} | "
            f"{s4_str:>20s}  ({dt:.1f}s)",
            flush=True,
        )
        if is_imperfect:
            dl, ar, cl, dr, al, cr = dm_stats
            print(f"    DM(D_L,A_R,C_L,D_R,A_L,C_R) = ({dl},{ar},{cl},{dr},{al},{cr}), KS_peeled={ks_peel}", flush=True)


if __name__ == "__main__":
    main()
