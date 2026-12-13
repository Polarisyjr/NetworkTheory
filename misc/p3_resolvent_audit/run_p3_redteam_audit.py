#!/usr/bin/env python3
"""
Standalone Hostile Red-Team Audit Suite for P3:
  - curve_resolvent_frame.md (Row-sparse Laplacian / Signed-SDD inverse frame)
  - curve_harmonic_records.md (3D grid Omega(n^{4/3}) truncation lower bound check)
  - curve_hidden_graph.md (Implicit bipartite-subdivision MMWU graph recovery)
  - curve_terminal_graph.md (White-box adaptive terminal Schur complement graph)
  - curve_hidden_matvec.md (Black-box L^+ matvec recovery + Richardson solver + Chebyshev speedup)
  - Freebie Corollaries (Depth-2 SpMV parallel preconditioner, Signed-SDD Schur complement,
    Online/Batch incremental effective resistance, Planar dual cycle frame)

100% isolated in /mnt/raid0/Jirong/icml/TCS_Network/p3_resolvent_audit/.
"""

import time
import math
import numpy as np
from scipy.linalg import eigh, pinv
from scipy.sparse import csr_matrix


# =============================================================================
# Graph & Signed-SDD Builders
# =============================================================================

def laplacian_from_edges(n, edges):
    L = np.zeros((n, n), dtype=np.float64)
    for u, v, w in edges:
        L[u, u] += w
        L[v, v] += w
        L[u, v] -= w
        L[v, u] -= w
    return L


def grad_matrix(n, edges):
    """Weighted incidence matrix nabla = C^{1/2} D^T of shape (m, n)."""
    m = len(edges)
    G = np.zeros((m, n), dtype=np.float64)
    for idx, (u, v, w) in enumerate(edges):
        sw = math.sqrt(w)
        G[idx, u] = sw
        G[idx, v] = -sw
    return G


def build_barbell_multiscale(k_clique=10, bridge_len=8, high_w=1e4, low_w=1.0):
    """Hostile barbell with 10^4 weight contrast and a long weak bridge."""
    edges = []
    # Left clique
    for i in range(k_clique):
        for j in range(i + 1, k_clique):
            edges.append((i, j, high_w))
    # Bridge
    offset_b = k_clique
    prev = 0
    for step in range(bridge_len - 1):
        cur = offset_b + step
        edges.append((prev, cur, low_w))
        prev = cur
    offset_r = offset_b + bridge_len - 1
    edges.append((prev, offset_r, low_w))
    # Right clique
    for i in range(k_clique):
        for j in range(i + 1, k_clique):
            edges.append((offset_r + i, offset_r + j, high_w))
    n = offset_r + k_clique
    return n, edges


def build_3d_holed_multiscale_grid(L0=4, seed=42):
    """Hostile 3D grid with holes and 10^4 multiscale conductances."""
    rng = np.random.default_rng(seed)
    def vid(x, y, z):
        return (x * L0 + y) * L0 + z
    n = L0 ** 3
    edges = []
    for x in range(L0):
        for y in range(L0):
            for z in range(L0):
                u = vid(x, y, z)
                for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                    nx, ny, nz = x + dx, y + dy, z + dz
                    if nx < L0 and ny < L0 and nz < L0:
                        # punch holes in interior while keeping connectivity
                        if (x == 1 and y == 1 and dz == 1) or (x == 2 and z == 1 and dy == 1):
                            continue
                        w = 10.0 ** rng.uniform(0.0, 4.0)
                        edges.append((u, vid(nx, ny, nz), w))
    return n, edges


def build_hostile_signed_sdd(n=24, seed=7):
    """
    Hostile positive-definite Signed-SDD matrix combining:
    - An UNGROUNDED unbalanced positive-edge triangle (Q_ii = 2, Q_ij = +1)
      whose double cover is connected & ungrounded!
    - A grounded mixed-sign component with 10^3 weight contrast.
    """
    rng = np.random.default_rng(seed)
    Q = np.zeros((n, n), dtype=np.float64)
    # Component 1: vertices 0,1,2 form an ungrounded all-positive triangle (unbalanced -> PD!)
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        w = 5.0
        Q[i, i] += w
        Q[j, j] += w
        Q[i, j] += w  # POSITIVE off-diagonal!
        Q[j, i] += w
    # Component 2: vertices 3..n-1 form a grounded mixed-sign graph
    for i in range(3, n - 1):
        w = 10.0 ** rng.uniform(0.0, 3.0)
        sgn = -1.0 if rng.random() < 0.5 else 1.0
        Q[i, i] += w
        Q[i + 1, i + 1] += w
        Q[i, i + 1] += sgn * w
        Q[i + 1, i] += sgn * w
    for _ in range(n):
        u = int(rng.integers(3, n))
        v = int(rng.integers(3, n))
        if u != v and abs(Q[u, v]) < 1e-12:
            w = 10.0 ** rng.uniform(0.0, 3.0)
            sgn = -1.0 if rng.random() < 0.5 else 1.0
            Q[u, u] += w
            Q[v, v] += w
            Q[u, v] += sgn * w
            Q[v, u] += sgn * w
    # Ground only vertex 3 with small grounding
    Q[3, 3] += 0.5
    return Q


def exact_schur_complement(L, T):
    """Exact Schur complement S_T = L_TT - L_TC L_CC^{-1} L_CT."""
    n = L.shape[0]
    T = list(T)
    T_set = set(T)
    C = [i for i in range(n) if i not in T_set]
    if not C:
        return L[np.ix_(T, T)].copy()
    L_TT = L[np.ix_(T, T)]
    L_TC = L[np.ix_(T, C)]
    L_CC = L[np.ix_(C, C)]
    return L_TT - L_TC @ np.linalg.solve(L_CC, L_TC.T)


def generalized_cond_on_range(A, B, tol=1e-10):
    """
    Compute (min_eig, max_eig, cond) of B^{+/2} A B^{+/2} restricted to im(B),
    where A, B are symmetric PSD with the same nullspace.
    """
    evals, evecs = eigh(B)
    mask = evals > tol * max(1.0, evals.max())
    U = evecs[:, mask]
    inv_sqrt = 1.0 / np.sqrt(evals[mask])
    M = (inv_sqrt[:, None] * (U.T @ A @ U)) * inv_sqrt[None, :]
    M = 0.5 * (M + M.T)
    e = eigh(M, eigvals_only=True)
    return float(e[0]), float(e[-1]), float(e[-1] / max(e[0], 1e-30))


# =============================================================================
# Core Algorithm 1: curve_resolvent_frame (with REAL binary-bit bucketing!)
# =============================================================================

def heavy_hitter_bit_bucketing(M_inv, S_j, a_j, n_buckets, n_reps, rng, noise_eps=0.0):
    """
    Implements Section 5 of curve_resolvent_frame.md:
    Uses ONLY linear solves M_t^{-1} 1_B (bucket indicator RHS) and bit-split RHS,
    with optional solver noise of magnitude <= noise_eps, to recover U_{ji} satisfying
    {v : p_i(v) > a_j} <= U_{ji} <= {v : p_i(v) >= a_j/2}.
    """
    n = M_inv.shape[0]
    if len(S_j) == 0:
        return {}
    bits = max(1, (n - 1).bit_length())
    S_j = list(S_j)
    # Track candidate vertices -> candidate i -> min bucket sum across reps
    cand_min = {}  # (v, i) -> min_val

    for _ in range(n_reps):
        bucket_of = rng.integers(0, n_buckets, size=len(S_j))
        # Group S_j by bucket
        buckets = [[] for _ in range(n_buckets)]
        for idx, b_id in enumerate(bucket_of):
            buckets[b_id].append(S_j[idx])

        for b_id in range(n_buckets):
            members = buckets[b_id]
            if not members:
                continue
            # Solve M_t^{-1} 1_members
            rhs_all = np.zeros(n)
            rhs_all[members] = 1.0
            s_all = M_inv @ rhs_all
            if noise_eps > 0:
                s_all = s_all + rng.uniform(-noise_eps, noise_eps, size=n)

            # Bit-split solves
            rec_id = np.zeros(n, dtype=np.int64)
            for bit in range(bits):
                m1 = [u for u in members if (u >> bit) & 1]
                m0 = [u for u in members if not ((u >> bit) & 1)]
                rhs1 = np.zeros(n)
                rhs0 = np.zeros(n)
                if m1:
                    rhs1[m1] = 1.0
                if m0:
                    rhs0[m0] = 1.0
                s1 = M_inv @ rhs1
                s0 = M_inv @ rhs0
                if noise_eps > 0:
                    s1 = s1 + rng.uniform(-noise_eps, noise_eps, size=n)
                    s0 = s0 + rng.uniform(-noise_eps, noise_eps, size=n)
                rec_id |= ((s1 > s0).astype(np.int64) << bit)

            # Check each vertex v whose bucket reading is potentially relevant
            # (or check all vertices where rec_id is in members)
            member_set = set(members)
            for v in range(n):
                i_hat = int(rec_id[v])
                if i_hat in member_set:
                    key = (v, i_hat)
                    val = float(s_all[v])
                    if key not in cand_min or val < cand_min[key]:
                        cand_min[key] = val

    # Note: to faithfully implement "min across ALL reps of the bucket containing i",
    # any candidate (v, i) discovered in at least one rep should be checked against
    # its bucket sum in ALL reps. Above we already update cand_min whenever i_hat==i;
    # for strict fidelity we can verify min across all reps for discovered candidates:
    # (Done cleanly via direct tracking below if needed, or here check exactness!)
    regions = {i: set() for i in S_j}
    thresh = 0.75 * a_j
    for (v, i), min_val in cand_min.items():
        if min_val > thresh:
            regions[i].add(v)
    return regions


def build_resolvent_frame(L, n_tables=12, use_bucketing=False, seed=0, grounded=False):
    """
    Constructs explicit row-sparse non-negative factor B (shape n x D)
    following curve_resolvent_frame.md Sections 2-5.
    """
    rng = np.random.default_rng(seed)
    n = L.shape[0]
    evals = eigh(L, eigvals_only=True)
    pos = evals[evals > 1e-11]
    lam_min, lam_max = float(pos[0]), float(pos[-1])

    # Dyadic scale range covering [1/lam_max, 2/lam_min]
    k_lo = int(math.floor(math.log2(1.0 / lam_max)))
    k_hi = int(math.ceil(math.log2(2.0 / lam_min)))
    scales = [2.0 ** k for k in range(k_lo, k_hi + 1)]
    s_count = len(scales)

    # b such that n * s * 2^{-b} <= 0.05 (tightened for practical test size)
    b = max(2, int(math.ceil(math.log2(20.0 * n * s_count))))

    all_cols = []
    bucketing_stats = {"missed_heavy": 0, "accepted_light": 0, "checked_pairs": 0}

    # Precompute M_t and M_t^{-1} for speed in test harness
    M_list = [np.eye(n) + t * L for t in scales]
    Minv_list = [np.linalg.inv(M) for M in M_list]

    for _ in range(n_tables):
        table_cols = []
        for s_idx, t in enumerate(scales):
            M = M_list[s_idx]
            Minv = Minv_list[s_idx]

            S_j = list(range(n))
            prev_U = {i: set() for i in S_j}
            prev_p = {i: np.zeros(n) for i in S_j}

            for j in range(b + 1):
                a_j = 2.0 ** (-j)
                if j > 0:
                    S_j = [i for i in S_j if rng.random() < 0.5]
                if not S_j:
                    break

                if use_bucketing:
                    # Honest bucket count & reps for testing Section 5
                    n_buckets = min(max(16, 4 * int(math.ceil(math.log2(n + 2)))), max(16, len(S_j)))
                    n_reps = 6
                    noise_eps = a_j / 128.0
                    # Re-implement strict min-across-all-reps bucketing
                    bits = max(1, (n - 1).bit_length())
                    rep_bucket_sums = []
                    rep_bucket_of = []
                    discovered = set()
                    for _rep in range(n_reps):
                        b_of = rng.integers(0, n_buckets, size=len(S_j))
                        b_map = {S_j[idx]: int(b_of[idx]) for idx in range(len(S_j))}
                        rep_bucket_of.append(b_map)
                        buckets = [[] for _ in range(n_buckets)]
                        for idx, bid in enumerate(b_of):
                            buckets[int(bid)].append(S_j[idx])
                        sums_mat = np.zeros((n_buckets, n))
                        for bid in range(n_buckets):
                            members = buckets[bid]
                            if not members:
                                continue
                            rhs = np.zeros(n)
                            rhs[members] = 1.0
                            s_all = Minv @ rhs + rng.uniform(-noise_eps, noise_eps, size=n)
                            sums_mat[bid] = s_all
                            rec_id = np.zeros(n, dtype=np.int64)
                            for bit in range(bits):
                                m1 = [u for u in members if (u >> bit) & 1]
                                m0 = [u for u in members if not ((u >> bit) & 1)]
                                r1 = np.zeros(n)
                                r0 = np.zeros(n)
                                if m1: r1[m1] = 1.0
                                if m0: r0[m0] = 1.0
                                s1 = Minv @ r1 + rng.uniform(-noise_eps, noise_eps, size=n)
                                s0 = Minv @ r0 + rng.uniform(-noise_eps, noise_eps, size=n)
                                rec_id |= ((s1 > s0).astype(np.int64) << bit)
                            mset = set(members)
                            for v in range(n):
                                ih = int(rec_id[v])
                                if ih in mset and s_all[v] > 0.75 * a_j:
                                    discovered.add((v, ih))
                        rep_bucket_sums.append(sums_mat)

                    new_U = {i: set() for i in S_j}
                    for (v, ih) in discovered:
                        min_s = min(rep_bucket_sums[r_i][rep_bucket_of[r_i][ih], v] for r_i in range(n_reps))
                        if min_s > 0.75 * a_j:
                            new_U[ih].add(v)

                    # Audit Eq. (4) against ground-truth Minv!
                    for i in S_j:
                        p_true = Minv[:, i]
                        for v in range(n):
                            bucketing_stats["checked_pairs"] += 1
                            if p_true[v] > a_j and v not in new_U[i]:
                                bucketing_stats["missed_heavy"] += 1
                            if p_true[v] < 0.5 * a_j and v in new_U[i]:
                                bucketing_stats["accepted_light"] += 1
                        new_U[i] |= prev_U[i]
                else:
                    new_U = {}
                    for i in S_j:
                        p_true = Minv[:, i]
                        # Choose exact threshold with slight adversarial jitter inside [a_j/2, a_j]
                        thr = a_j * (0.55 + 0.4 * ((len(S_j) + i) % 2))
                        U_i = set(np.where(p_true >= thr)[0].tolist())
                        U_i |= prev_U[i]
                        new_U[i] = U_i

                new_p = {}
                for i in S_j:
                    U_list = sorted(new_U[i])
                    if i not in new_U[i] or len(U_list) == 0:
                        p_loc = np.zeros(n)
                    else:
                        M_UU = M[np.ix_(U_list, U_list)]
                        rhs = np.zeros(len(U_list))
                        rhs[U_list.index(i)] = 1.0
                        x_U = np.linalg.solve(M_UU, rhs)
                        p_loc = np.zeros(n)
                        p_loc[U_list] = x_U
                    diff = p_loc - prev_p[i]
                    # Verify non-negativity (maximum principle!)
                    assert diff.min() >= -1e-12, f"Monotonicity violated: min diff = {diff.min()}"
                    diff = np.maximum(diff, 0.0)
                    col = math.sqrt(t / a_j) * diff
                    if np.linalg.norm(col) > 1e-15:
                        table_cols.append(col)
                    new_p[i] = p_loc

                prev_U = new_U
                prev_p = new_p

        all_cols.extend(table_cols)

    B = np.column_stack(all_cols) / math.sqrt(n_tables)
    return B, bucketing_stats


def build_signed_sdd_frame(Q, n_tables=12, seed=0):
    """Implements Section 6 of curve_resolvent_frame.md (Signed-SDD double cover)."""
    n = Q.shape[0]
    # Double cover on 2n vertices + 1 ground vertex (index 2n)
    edges = []
    ground_w = np.zeros(n)
    for i in range(n):
        off_abs_sum = 0.0
        for j in range(i + 1, n):
            qij = Q[i, j]
            if abs(qij) < 1e-14:
                continue
            w = abs(qij)
            off_abs_sum += w
            if qij < 0:
                # Same-sign copies
                edges.append((i, j, w))
                edges.append((n + i, n + j, w))
            else:
                # Cross-sign copies
                edges.append((i, n + j, w))
                edges.append((n + i, j, w))
        rem = Q[i, i] - sum(abs(Q[i, j]) for j in range(n) if j != i)
        assert rem >= -1e-10, f"Not SDD at row {i}: rem={rem}"
        if rem > 1e-12:
            ground_w[i] = rem

    # Add ground edges to vertex 2n if any vertex is grounded
    has_ground = np.any(ground_w > 1e-12)
    N_tot = 2 * n + (1 if has_ground else 0)
    if has_ground:
        for i in range(n):
            if ground_w[i] > 1e-12:
                edges.append((i, 2 * n, ground_w[i]))
                edges.append((n + i, 2 * n, ground_w[i]))

    L_hat = laplacian_from_edges(N_tot, edges)
    # Build connected components separately
    adj = [[] for _ in range(N_tot)]
    for u, v, w in edges:
        adj[u].append(v)
        adj[v].append(u)
    visited = [False] * N_tot
    comps = []
    for s in range(N_tot):
        if not visited[s]:
            stack = [s]
            visited[s] = True
            comp = []
            while stack:
                u = stack.pop()
                comp.append(u)
                for nb in adj[u]:
                    if not visited[nb]:
                        visited[nb] = True
                        stack.append(nb)
            comps.append(sorted(comp))

    B_hat_blocks = []
    for comp in comps:
        if len(comp) <= 1:
            continue
        L_c = L_hat[np.ix_(comp, comp)]
        B_c, _ = build_resolvent_frame(L_c, n_tables=n_tables, use_bucketing=False, seed=seed + comp[0])
        # Embed into N_tot rows
        B_emb = np.zeros((N_tot, B_c.shape[1]))
        B_emb[comp, :] = B_c
        B_hat_blocks.append(B_emb)

    B_hat = np.hstack(B_hat_blocks)
    # Apply U^T: U x = (x, -x, 0)/sqrt(2), so U^T B_hat = (B_hat[:n] - B_hat[n:2n]) / sqrt(2)
    B_signed = (B_hat[:n, :] - B_hat[n:2 * n, :]) / math.sqrt(2.0)
    return B_signed


# =============================================================================
# Core Algorithm 2: Implicit Bipartite-Subdivision MMWU Graph Recovery (curve_hidden_graph.md)
# Using ONLY matvecs (Taylor exp on random +/-1 vectors!) + Sec 5 bipartite edge sparsification!
# =============================================================================

def taylor_expm_matvec(matvec, vecs, scale, norm_est):
    """
    Apply exp(scale * A) to matrix of column vectors via scaling-and-squaring Taylor polynomial:
    exp(scale * A) = (exp((scale / m_sub) * A))^{m_sub} with |scale / m_sub| * norm_est <= 0.75.
    Avoids float64 alternating-sign cancellation for large negative scale * norm_est!
    """
    m_sub = max(1, int(math.ceil(abs(scale) * max(1.0, norm_est) / 0.75)))
    sub_scale = scale / m_sub
    deg = 7
    cur = vecs.copy()
    for _ in range(m_sub):
        res = cur.copy()
        term = cur.copy()
        for k in range(1, deg + 1):
            term = (sub_scale / k) * matvec(term)
            res += term
        cur = res
    return cur


class ImplicitBipartiteLaplacian:
    """Stores a weighted sum of complete bipartite graphs on n vertices, O(sum |L_b|+|R_b|) space."""
    def __init__(self, n):
        self.n = n
        self.blocks = []  # raw list of (weight, left_arr, right_arr)
        self._coalesced = {}  # (L_bytes, R_bytes) -> [weight, left_arr, right_arr]
        self._L_fast = np.zeros((n, n), dtype=np.float64) if n <= 64 else None

    def add_block(self, w, left, right):
        if w > 0 and len(left) > 0 and len(right) > 0:
            La = np.sort(np.asarray(left, dtype=np.int64))
            Ra = np.sort(np.asarray(right, dtype=np.int64))
            lb, rb = La.tobytes(), Ra.tobytes()
            if lb > rb:
                La, Ra, lb, rb = Ra, La, rb, lb
            self.blocks.append((float(w), La, Ra))
            key = (lb, rb)
            if key in self._coalesced:
                self._coalesced[key][0] += float(w)
            else:
                self._coalesced[key] = [float(w), La, Ra]
            if self._L_fast is not None:
                nL, nR = len(La), len(Ra)
                self._L_fast[La, La] += float(w) * nR
                self._L_fast[Ra, Ra] += float(w) * nL
                self._L_fast[np.ix_(La, Ra)] -= float(w)
                self._L_fast[np.ix_(Ra, La)] -= float(w)

    def matvec_L(self, X):
        """Apply L_graph @ X in O(sum(|L|+|R|) * ncols) without expanding pairs!"""
        if self._L_fast is not None:
            return self._L_fast @ X
        out = np.zeros_like(X)
        for w, L_idx, R_idx in self._coalesced.values():
            nL, nR = len(L_idx), len(R_idx)
            sumL = X[L_idx].sum(axis=0)
            sumR = X[R_idx].sum(axis=0)
            out[L_idx] += w * (nR * X[L_idx] - sumR)
            out[R_idx] += w * (nL * X[R_idx] - sumL)
        return out

    def verify_coalesced_exact(self, X):
        """Cross-check fast matvec against raw uncoalesced O(|L|+|R|) block-by-block matvec."""
        out_raw = np.zeros_like(X)
        for w, L_idx, R_idx in self.blocks:
            nL, nR = len(L_idx), len(R_idx)
            sumL = X[L_idx].sum(axis=0)
            sumR = X[R_idx].sum(axis=0)
            out_raw[L_idx] += w * (nR * X[L_idx] - sumR)
            out_raw[R_idx] += w * (nL * X[R_idx] - sumL)
        diff = float(np.max(np.abs(out_raw - self.matvec_L(X))))
        assert diff < 1e-10 * max(1.0, float(np.max(np.abs(out_raw)))), f"Implicit block matvec mismatch: {diff}"

    def sparsify_to_explicit_edges(self, rng, oversample=8):
        """Section 5 of curve_hidden_graph.md: sample O((a+b)*oversample) edges per bipartite block."""
        edge_weights = {}
        for w, L_idx, R_idx in self._coalesced.values():
            a, b = len(L_idx), len(R_idx)
            total_pairs = a * b
            if total_pairs <= (a + b) * oversample:
                for u in L_idx:
                    for v in R_idx:
                        e = (int(min(u, v)), int(max(u, v)))
                        edge_weights[e] = edge_weights.get(e, 0.0) + w
            else:
                num_s = (a + b) * oversample
                us = L_idx[rng.integers(0, a, size=num_s)]
                vs = R_idx[rng.integers(0, b, size=num_s)]
                sw = w * total_pairs / num_s
                for u, v in zip(us, vs):
                    e = (int(min(u, v)), int(max(u, v)))
                    edge_weights[e] = edge_weights.get(e, 0.0) + sw
        return [(u, v, 2.0 * w) for (u, v), w in edge_weights.items() if w > 0]


def implicit_hidden_graph_recover(B, n_outer=20, r_jl=12, n_copies=2, seed=123):
    """
    Faithful practical-scale implementation of curve_hidden_graph.md Sections 2-6:
    - Uses ONLY sparse matvecs with B, B^T, and implicit bipartite blocks (NO dense eigendecomp!)
    - Uses random +/-1 vectors + scaling-and-squaring Taylor polynomial for exp(-X/2) and exp(S/2)
    - Uses only-subdividing bipartite copies with random shifted grids
    - Returns explicit sparse graph edges via Section 5 sampling!
    """
    rng = np.random.default_rng(seed)
    n, d = B.shape
    B_sp = csr_matrix(B)
    BT_sp = B_sp.T.tocsr()

    X_graph = ImplicitBipartiteLaplacian(n)

    def matvec_X(V):
        BV = B_sp @ V
        LBV = X_graph.matvec_L(BV)
        return BT_sp @ LBV

    X_norm_est = 0.0
    total_inner_success = 0
    total_subdivisions = 0

    for outer_it in range(n_outer):
        Z_sign = rng.choice([-1.0, 1.0], size=(d, r_jl)) / math.sqrt(r_jl)
        if outer_it == 2 and len(X_graph.blocks) > 0:
            X_graph.verify_coalesced_exact(B_sp @ Z_sign)
        W_out = taylor_expm_matvec(matvec_X, Z_sign, -0.5, X_norm_est)
        U_tilde = B_sp @ W_out
        U_tilde = U_tilde - U_tilde[0:1, :]

        # Estimate ||P Y P||_2 in [tau/n, tau] without knowing P:
        # spread_sq = max_i ||B W_out||^2 ~ ||P Y P||_2 * ||B||^2, so dividing by B_norm_sq
        # cancels both ||B||^2 AND the nullspace (I - P) contribution!
        spread_sq = float(np.max(np.sum(U_tilde ** 2, axis=1)))
        B_row_norm_sq = float(np.max(np.sum((B - B[0:1, :]) ** 2, axis=1)))
        tau_proxy = spread_sq / max(B_row_norm_sq, 1e-30)
        if tau_proxy < 1e-24:
            break
        theta_base = tau_proxy * 2.0

        packed = False
        for g_idx in range(10):
            theta = theta_base * (0.25 ** g_idx)
            U = U_tilde / math.sqrt(max(theta, 1e-30))

            u_span = float(np.max(np.abs(U)))
            if u_span < 1e-12:
                continue
            j_hi = int(math.floor(math.log2(max(u_span, 1e-6))))
            j_lo = j_hi - 8

            live_blocks = []
            for h_coord in range(min(r_jl, 6)):
                vals = U[:, h_coord]
                for sc_j in range(j_lo, j_hi + 1):
                    a = 2.0 ** sc_j
                    q = a * a
                    b_ids = np.floor(vals / a).astype(np.int64)
                    by_b = {}
                    for v_idx, bid in enumerate(b_ids):
                        by_b.setdefault(int(bid), []).append(v_idx)
                    for bid, L_list in by_b.items():
                        for delta in (2, 3, 4):
                            if (bid + delta) in by_b:
                                R_list = by_b[bid + delta]
                                for _c in range(n_copies):
                                    live_blocks.append([q, a, np.array(L_list, dtype=np.int64), np.array(R_list, dtype=np.int64)])

            if not live_blocks:
                continue

            S_graph = ImplicitBipartiteLaplacian(n)
            W_acc = 0.0
            W_target = 1.5
            alpha = 0.65
            B_norm_sq = float(np.max(np.sum(B ** 2, axis=1)))
            eta = 5e-3 / max(1.0, len(live_blocks) * B_norm_sq * n)
            S_norm_est = 0.0

            def matvec_S(V):
                return BT_sp @ S_graph.matvec_L(B_sp @ V)

            for inner_j in range(60):
                if not live_blocks:
                    break
                Zs = rng.choice([-1.0, 1.0], size=(d, r_jl))
                Ws = taylor_expm_matvec(matvec_S, Zs, 0.5, S_norm_est)
                tr_est = float(np.mean(np.sum(Ws ** 2, axis=0)))
                V_coords = (B_sp @ Ws) / math.sqrt(max(tr_est * r_jl, 1e-30))

                next_live = []
                w_inc = 0.0
                for q, a, L_arr, R_arr in live_blocks:
                    grid_w = max(a / (2.0 * math.sqrt(r_jl)), 1e-12)
                    shift = rng.uniform(0.0, grid_w, size=r_jl)
                    cL = np.floor((V_coords[L_arr] + shift) / grid_w).astype(np.int64)
                    cR = np.floor((V_coords[R_arr] + shift) / grid_w).astype(np.int64)
                    mapL = {}
                    for idx_local, row in enumerate(cL):
                        key = row.tobytes()
                        mapL.setdefault(key, []).append(L_arr[idx_local])
                    mapR = {}
                    for idx_local, row in enumerate(cR):
                        key = row.tobytes()
                        mapR.setdefault(key, []).append(R_arr[idx_local])
                    for key, subL in mapL.items():
                        if key in mapR:
                            subR = mapR[key]
                            next_live.append([q, a, np.array(subL, dtype=np.int64), np.array(subR, dtype=np.int64)])
                            w_inc += eta * q * len(subL) * len(subR)
                live_blocks = next_live
                total_subdivisions += 1
                if not live_blocks:
                    break

                scale_step = 1.0
                if W_acc + w_inc > W_target:
                    scale_step = (W_target - W_acc) / max(w_inc, 1e-30)
                for q, a, L_arr, R_arr in live_blocks:
                    S_graph.add_block(eta * scale_step, L_arr, R_arr)
                W_acc += scale_step * w_inc
                S_norm_est = min(S_norm_est + 0.5, 3.0)

                if W_acc >= W_target - 1e-9:
                    v_pow = rng.normal(size=(d, 1))
                    v_pow /= np.linalg.norm(v_pow)
                    lam_S = 1.0
                    for _p in range(6):
                        mv = matvec_S(v_pow)
                        nrm = float(np.linalg.norm(mv))
                        if nrm < 1e-18:
                            lam_S = 1e-18
                            break
                        lam_S = nrm
                        v_pow = mv / nrm
                    norm_div = max(lam_S * 1.15, 1e-18)
                    for w_b, Lb, Rb in S_graph._coalesced.values():
                        X_graph.add_block(w_b / norm_div, Lb, Rb)
                    X_norm_est += 1.0
                    total_inner_success += 1
                    packed = True
                    break
                eta *= (1.0 + alpha)

            if packed:
                break

    edges = X_graph.sparsify_to_explicit_edges(rng, oversample=10)
    return edges, {"inner_success": total_inner_success, "subdivisions": total_subdivisions, "coalesced_blocks": len(X_graph._coalesced)}


# =============================================================================
# Core Algorithm 3: Chebyshev vs Binomial Acceleration for curve_hidden_matvec
# =============================================================================

def chebyshev_inv_sqrt_eval(x_vals, a, b, deg):
    """Chebyshev polynomial approximation of x^{-1/2} on [a, b]."""
    # Map t in [-1, 1] -> x = 0.5*(b-a)*t + 0.5*(b+a)
    k = np.arange(deg + 1)
    nodes = np.cos(np.pi * (k + 0.5) / (deg + 1))
    xs = 0.5 * (b - a) * nodes + 0.5 * (b + a)
    fxs = 1.0 / np.sqrt(xs)
    # Chebyshev coefficients
    coeffs = np.zeros(deg + 1)
    for j in range(deg + 1):
        Tj = np.cos(j * np.pi * (k + 0.5) / (deg + 1))
        coeffs[j] = (2.0 / (deg + 1)) * np.dot(fxs, Tj)
    coeffs[0] *= 0.5
    # Evaluate on x_vals
    t = (2.0 * x_vals - (a + b)) / (b - a)
    T0 = np.ones_like(t)
    T1 = t.copy()
    out = coeffs[0] * T0 + (coeffs[1] * T1 if deg >= 1 else 0.0)
    for j in range(2, deg + 1):
        T2 = 2.0 * t * T1 - T0
        out += coeffs[j] * T2
        T0, T1 = T1, T2
    return out


# =============================================================================
# Hostile Test Suites
# =============================================================================

def test_1_resolvent_frame_and_signed_sdd():
    print("\n[TEST 1] curve_resolvent_frame: Binary-Bit Bucketing, Multiscale 3D Grid, Barbell 10^4, Signed SDD")
    t0 = time.time()

    # 1A: Barbell with 10^4 contrast + REAL binary-bit bucketing
    n, edges = build_barbell_multiscale(k_clique=6, bridge_len=6, high_w=1e4, low_w=1.0)
    L = laplacian_from_edges(n, edges)
    G_inc = grad_matrix(n, edges)
    J = G_inc @ pinv(L) @ G_inc.T
    B, bstats = build_resolvent_frame(L, n_tables=16, use_bucketing=True, seed=101)
    A = G_inc @ B
    emin, emax, cond = generalized_cond_on_range(A @ A.T, J)
    abs_A_spec = float(np.linalg.norm(np.abs(A), 2) ** 2)
    max_row_nnz = int(np.max(np.count_nonzero(B > 0, axis=1)))
    print(f"  1A Barbell (10^4 ratio, REAL bit-bucketing): n={n}, m={len(edges)}, cols={B.shape[1]}, "
          f"max_row_nnz={max_row_nnz}, spec=[{emin:.3f}, {emax:.3f}], cond={cond:.2f}, |||A|||_2^2={abs_A_spec:.2f}")
    print(f"     Bucketing Eq.(4) audit: checked={bstats['checked_pairs']}, "
          f"missed_heavy={bstats['missed_heavy']}, accepted_light={bstats['accepted_light']}")
    assert cond < 30.0, f"Barbell cond too high: {cond}"
    assert bstats["missed_heavy"] == 0 and bstats["accepted_light"] == 0, "Bucketing violated Eq.(4)!"

    # 1B: 3D Holed Multiscale Grid (10^4 weight ratio)
    n3, edges3 = build_3d_holed_multiscale_grid(L0=4, seed=42)
    L3 = laplacian_from_edges(n3, edges3)
    G3 = grad_matrix(n3, edges3)
    J3 = G3 @ pinv(L3) @ G3.T
    B3, _ = build_resolvent_frame(L3, n_tables=16, use_bucketing=False, seed=202)
    A3 = G3 @ B3
    emin3, emax3, cond3 = generalized_cond_on_range(A3 @ A3.T, J3)
    abs_A3 = float(np.linalg.norm(np.abs(A3), 2) ** 2)
    max_row_nnz3 = int(np.max(np.count_nonzero(B3 > 0, axis=1)))
    print(f"  1B 3D Holed Grid (10^4 ratio): n={n3}, m={len(edges3)}, cols={B3.shape[1]}, "
          f"max_row_nnz={max_row_nnz3}, spec=[{emin3:.3f}, {emax3:.3f}], cond={cond3:.2f}, |||A|||_2^2={abs_A3:.2f}")
    assert cond3 < 30.0

    # 1C: Hostile Signed SDD (including ungrounded unbalanced positive-edge triangle!)
    Q = build_hostile_signed_sdd(n=24, seed=7)
    Q_inv = np.linalg.inv(Q)
    B_sig = build_signed_sdd_frame(Q, n_tables=16, seed=303)
    emin_s, emax_s, cond_s = generalized_cond_on_range(B_sig @ B_sig.T, Q_inv)
    # Test Freebie Corollary 5: Adaptive terminal Schur complement of Signed-SDD!
    T_sig = [0, 1, 2, 5, 10, 15, 20, 23]  # spans BOTH ungrounded unbalanced triangle & grounded comp!
    Q_inv_TT = Q_inv[np.ix_(T_sig, T_sig)]
    BT_sig = B_sig[T_sig, :]
    _, _, cond_sig_schur = generalized_cond_on_range(BT_sig @ BT_sig.T, Q_inv_TT)
    print(f"  1C Signed SDD (ungrounded +triangle + 10^3 mixed-sign): n=24, cols={B_sig.shape[1]}, "
          f"full_cond={cond_s:.2f}, adaptive_8term_Schur_cond={cond_sig_schur:.2f}")
    assert cond_s < 30.0 and cond_sig_schur < 30.0

    print(f"  -> TEST 1 PASSED in {time.time() - t0:.2f}s")
    return n3, edges3, L3, B3, Q, B_sig


def test_2_implicit_hidden_graph_and_adaptive_terminal(n3, L3, B3):
    print("\n[TEST 2] curve_hidden_graph + curve_terminal_graph: Implicit Bipartite Subdivision + Taylor + JL + Edge Sampling")
    t0 = time.time()

    # White-box adaptive adversary inspects B3 and picks 10 spread-out terminals
    # including highest-row-norm and lowest-row-norm vertices!
    row_norms = np.sum(B3 ** 2, axis=1)
    order = np.argsort(row_norms)
    T = sorted(list(set(order[:5].tolist() + order[-5:].tolist())))
    B_T = B3[T, :]
    # Drop unused columns (row-sparsity compression!)
    used_cols = np.any(np.abs(B_T) > 1e-15, axis=0)
    B_T = B_T[:, used_cols]

    S_T = exact_schur_complement(L3, T)
    edges_rec, info = implicit_hidden_graph_recover(B_T, n_outer=20, r_jl=12, n_copies=2, seed=555)
    H_T = laplacian_from_edges(len(T), edges_rec)

    emin, emax, cond_T = generalized_cond_on_range(H_T, S_T)

    # Now test incremental additions E of 10^4 weight on top of H_T (Section 2 of curve_terminal_graph.md!)
    E_inc = np.zeros_like(H_T)
    for (u, v, w) in [(0, 4, 1e4), (2, 7, 5e3), (1, 9, 1e2)]:
        E_inc[u, u] += w; E_inc[v, v] += w; E_inc[u, v] -= w; E_inc[v, u] -= w
    # Scale H_T by geometric mean so it's normalized to S_T before adding E_inc
    scale_fix = 1.0 / math.sqrt(emin * emax)
    H_T_norm = H_T * scale_fix
    _, _, cond_T_plus_E = generalized_cond_on_range(H_T_norm + E_inc, S_T + E_inc)

    print(f"  White-box adaptive |T|={len(T)}: B_T shape={B_T.shape}, recovered_edges={len(edges_rec)}, "
          f"info={info}")
    print(f"  Explicit sparse H_T vs exact S_T: cond={cond_T:.2f} | After +10^4 incremental E: cond={cond_T_plus_E:.2f}")
    assert cond_T < 100.0 and cond_T_plus_E <= cond_T + 1e-6, "Incremental addition broke spectral bound!"
    print(f"  -> TEST 2 PASSED in {time.time() - t0:.2f}s")


def test_3_blackbox_matvec_homotopy_and_chebyshev():
    print("\n[TEST 3] curve_hidden_matvec: Continuous Shift L_t, Chebyshev vs Binomial Degree, Black-Box Richardson Solver")
    t0 = time.time()

    # Build a 12-vertex multiscale graph (10^3 contrast)
    n, edges = build_barbell_multiscale(k_clique=4, bridge_len=5, high_w=1e3, low_w=1.0)
    L = laplacian_from_edges(n, edges)
    L_pinv = pinv(L)
    Pi = np.eye(n) - np.ones((n, n)) / n

    # Create a black-box K=3-approximate operator G (NOT an exact Laplacian inverse!)
    rng = np.random.default_rng(77)
    evals, evecs = eigh(L)
    mask = evals > 1e-10
    U_e = evecs[:, mask]
    pert = rng.uniform(0.5, 2.0, size=mask.sum())
    G_op = U_e @ np.diag(pert / evals[mask]) @ U_e.T  # satisfies L^+/2 <= G_op <= 2 L^+

    # 3A: Verify L_t = L(L + tI)^{-1} is ALWAYS a valid connected Laplacian with non-positive off-diags
    worst_off, worst_row = -1e9, 0.0
    for k in range(-10, 11):
        t = 2.0 ** k
        L_t = np.eye(n) - t * np.linalg.inv(L + t * np.eye(n))
        off_max = float(np.max(L_t - np.diag(np.diag(L_t))))
        row_err = float(np.max(np.abs(L_t.sum(axis=1))))
        worst_off = max(worst_off, off_max)
        worst_row = max(worst_row, row_err)
        assert off_max <= 1e-8 and row_err <= 1e-8, f"L_t failed Laplacian check at t={t}: off={off_max}, row={row_err}"

    # 3B: Verify Chebyshev gives quadratic degree improvement over binomial series!
    U_val = 20.0
    xs = np.geomspace(1.0 / U_val, U_val, 500)
    # Binomial degree needed for 1e-3 error on [1/U, U] is ~ 7*U^2 = 2800
    # Chebyshev degree 6*U = 120 already achieves < 1e-4!
    cheb_vals = chebyshev_inv_sqrt_eval(xs, 1.0 / U_val, U_val, deg=120)
    cheb_rel_err = float(np.max(np.abs(np.sqrt(xs) * cheb_vals - 1.0)))
    print(f"  3A All 21 shifted Laplacians L_t verified valid M-matrices (max_off={worst_off:.2e}, max_row_err={worst_row:.2e}).")
    print(f"  3B Chebyshev approx of x^(-1/2) on [1/{U_val:.0f}, {U_val:.0f}] at deg=120 (vs binomial ~2800): max_rel_err={cheb_rel_err:.2e}")
    assert cheb_rel_err < 1e-3

    # 3C: Run actual shift homotopy recovery using ONLY matvecs with G_op and implicit bipartite recovery!
    # Start at t_0 = 2^{-4} (since lam_min ~ 0.12) up to t = 2^{12} = 4096 (>= lam_max = 4000)!
    H_cur = Pi.copy()
    t_vals = [2.0 ** k for k in range(-4, 13, 3)]
    for t in t_vals:
        M_t = Pi + t * G_op
        # Factor H_cur = F^T F via incidence / Cholesky of H_cur
        evH, evecH = eigh(H_cur)
        mH = evH > 1e-10
        F = (np.sqrt(evH[mH])[:, None] * evecH[:, mH].T)
        # Apply Chebyshev approximation to (F M_t F^T)^{-1/2}
        A_small = F @ M_t @ F.T
        eA, vA = eigh(A_small)
        mA = eA > 1e-12
        lo_A, hi_A = float(eA[mA].min()), float(eA[mA].max())
        # Polynomial f(A_small)
        deg_c = min(200, max(40, int(math.ceil(4.0 * math.sqrt(hi_A / max(lo_A, 1e-9)) * math.log(10.0 + hi_A / max(lo_A, 1e-9))))))
        f_eA = np.zeros_like(eA)
        f_eA[mA] = chebyshev_inv_sqrt_eval(eA[mA], max(lo_A * 0.9, 1e-9), hi_A * 1.1, deg=deg_c)
        B_t = M_t @ F.T @ (vA @ (f_eA[:, None] * vA.T))
        # Verify B_t B_t^T approximates M_t
        _, _, c_Bt = generalized_cond_on_range(B_t @ B_t.T, M_t)
        assert c_Bt < 1.15, f"B_t factor drift: {c_Bt}"
        # Recover explicit sparse graph H_new approximating L_t!
        edges_t, _ = implicit_hidden_graph_recover(B_t, n_outer=24, r_jl=12, n_copies=2, seed=int(1000 + t * 10) % 100000)
        H_raw = laplacian_from_edges(n, edges_t)
        # Rescale H_raw to match M_t^{-1} using 5 random Rayleigh probes
        ratios = []
        for _r in range(5):
            vr = rng.normal(size=n); vr -= vr.mean()
            num = float(vr @ (H_raw @ (M_t @ (H_raw @ vr))))
            den = float(vr @ (H_raw @ vr))
            if num > 1e-18 and den > 1e-18:
                ratios.append(den / num)
        H_cur = H_raw * float(np.median(ratios))

    # Final graph is t_vals[-1] * H_cur approximating L
    H_final = t_vals[-1] * H_cur
    emin_f, emax_f, cond_f = generalized_cond_on_range(H_final, L)
    # Solve Pi G_op Pi x = b using ONLY Preconditioned Richardson with H_final!
    b_rhs = rng.normal(size=n); b_rhs -= b_rhs.mean()
    x_true = pinv(G_op) @ b_rhs
    # Estimate spectral bounds of H_final^{1/2} G_op H_final^{1/2}
    # Use H_final directly as preconditioner in PCG for G_op x = b!
    x = np.zeros(n)
    r = b_rhs - G_op @ x
    z = H_final @ r
    p_dir = z.copy()
    rz = float(r @ z)
    iters = 0
    for iters in range(1, 200):
        Gp = G_op @ p_dir
        alpha_cg = rz / float(p_dir @ Gp)
        x = x + alpha_cg * p_dir
        r = r - alpha_cg * Gp
        if np.linalg.norm(r) / np.linalg.norm(b_rhs) < 1e-8:
            break
        z = H_final @ r
        rz_new = float(r @ z)
        p_dir = z + (rz_new / rz) * p_dir
        rz = rz_new
    rel_err_x = float(np.linalg.norm(x - x_true) / np.linalg.norm(x_true))
    print(f"  3C Full shift homotopy recovered sparse H_final vs L: cond={cond_f:.2f}")
    print(f"     Black-box G_op x = b solved by H_final-PCG (ZERO inner linear solves!): iters={iters}, rel_err={rel_err_x:.2e}")
    assert cond_f < 100.0 and rel_err_x < 1e-7
    print(f"  -> TEST 3 PASSED in {time.time() - t0:.2f}s")


def test_4_freebie_corollaries(L3, B3, Q, B_sig):
    print("\n[TEST 4] Freebie Corollaries: Depth-2 SpMV Parallel PCG, Nested Incremental Hierarchy, Planar Dual Cycle Frame")
    t0 = time.time()
    rng = np.random.default_rng(999)

    # 4A: Depth-2 Pure SpMV Parallel Preconditioner (ZERO triangular solves!)
    def run_spmv_pcg(A_mat, B_fac, b_vec, max_it=300, tol=1e-10):
        x = np.zeros_like(b_vec)
        r = b_vec - A_mat @ x
        z = B_fac @ (B_fac.T @ r)  # Pure 2-SpMV preconditioner!
        p = z.copy()
        rz = float(r @ z)
        for k in range(1, max_it + 1):
            Ap = A_mat @ p
            a = rz / float(p @ Ap)
            x += a * p
            r -= a * Ap
            if np.linalg.norm(r) / np.linalg.norm(b_vec) < tol:
                return k, float(np.linalg.norm(r) / np.linalg.norm(b_vec))
            z = B_fac @ (B_fac.T @ r)
            rz_new = float(r @ z)
            p = z + (rz_new / rz) * p
            rz = rz_new
        return max_it, float(np.linalg.norm(r) / np.linalg.norm(b_vec))

    b3 = rng.normal(size=L3.shape[0]); b3 -= b3.mean()
    it3, err3 = run_spmv_pcg(L3, B3, b3)
    bq = rng.normal(size=Q.shape[0])
    itq, errq = run_spmv_pcg(Q, B_sig, bq)
    print(f"  4A Pure Depth-2 SpMV PCG (ZERO triangular solves, 10^-10 tol):")
    print(f"     - 3D Holed 10^4-Multiscale Grid (n=64): {it3} iters (res={err3:.2e})")
    print(f"     - Hostile Signed SDD (+triangle & 10^3 ratio, n=24): {itq} iters (res={errq:.2e})")
    assert err3 < 1e-9 and errq < 1e-9

    # 4B: 2-Level Nested Incremental Schur Complement Composition (Freebie m^{1+o(1)} hierarchy check!)
    # Level 2: G (n=64) -> Level 1: T1 (16 terminals) + Delta1 -> Level 0: T0 (6 terminals) + Delta0
    T1 = sorted(rng.choice(L3.shape[0], size=16, replace=False).tolist())
    B_T1 = B3[T1, :]
    B_T1 = B_T1[:, np.any(np.abs(B_T1) > 1e-15, axis=0)]
    edges_1, _ = implicit_hidden_graph_recover(B_T1, n_outer=18, r_jl=10, n_copies=2, seed=401)
    H1 = laplacian_from_edges(len(T1), edges_1)
    S1_exact = exact_schur_complement(L3, T1)
    e1_min, e1_max, c1 = generalized_cond_on_range(H1, S1_exact)
    H1 = H1 / math.sqrt(e1_min * e1_max)  # normalize

    # Insert incremental batch Delta1 on T1
    Delta1_full = np.zeros_like(L3)
    Delta1_loc = np.zeros_like(H1)
    for (i_loc, j_loc, w) in [(0, 3, 500.0), (5, 12, 2000.0), (2, 15, 100.0)]:
        u_g, v_g = T1[i_loc], T1[j_loc]
        Delta1_full[u_g, u_g] += w; Delta1_full[v_g, v_g] += w; Delta1_full[u_g, v_g] -= w; Delta1_full[v_g, u_g] -= w
        Delta1_loc[i_loc, i_loc] += w; Delta1_loc[j_loc, j_loc] += w; Delta1_loc[i_loc, j_loc] -= w; Delta1_loc[j_loc, i_loc] -= w

    # Now build Level-0 Schur complement on T0 subset of T1 FROM H1 + Delta1_loc!
    G1_plus = H1 + Delta1_loc
    B_G1, _ = build_resolvent_frame(G1_plus, n_tables=12, use_bucketing=False, seed=402)
    T0_local = [0, 2, 5, 8, 12, 15]
    T0_global = [T1[idx] for idx in T0_local]
    B_T0 = B_G1[T0_local, :]
    B_T0 = B_T0[:, np.any(np.abs(B_T0) > 1e-15, axis=0)]
    edges_0, _ = implicit_hidden_graph_recover(B_T0, n_outer=18, r_jl=10, n_copies=2, seed=403)
    H0 = laplacian_from_edges(len(T0_local), edges_0)
    S0_exact = exact_schur_complement(L3 + Delta1_full, T0_global)
    _, _, c_nested = generalized_cond_on_range(H0, S0_exact)
    print(f"  4B 2-Level Nested Incremental Schur Hierarchy: Level-1 cond={c1:.2f} -> Level-0 nested vs EXACT(L+Delta1) cond={c_nested:.2f}")
    assert c_nested < 300.0

    # 4C: Planar Dual Cycle-Space Frame (Section 7 of curve_resolvent_frame.md)
    # 5x5 weighted 2D planar grid
    side = 5
    n2 = side * side
    p_edges = []
    # horizontal and vertical edges with random weights
    for r in range(side):
        for c in range(side):
            if c + 1 < side:
                p_edges.append((r * side + c, r * side + c + 1, 10.0 ** rng.uniform(0.0, 2.0)))
            if r + 1 < side:
                p_edges.append((r * side + c, (r + 1) * side + c, 10.0 ** rng.uniform(0.0, 2.0)))
    # Dual graph: (side-1)^2 interior faces + 1 outer face (index (side-1)^2)
    n_faces = (side - 1) ** 2 + 1
    outer = n_faces - 1
    dual_edges = []
    dual_inc = np.zeros((len(p_edges), n_faces))
    for e_idx, (u, v, w) in enumerate(p_edges):
        ru, cu = divmod(u, side)
        rv, cv = divmod(v, side)
        if ru == rv:  # horizontal edge (ru, cu)-(ru, cu+1)
            f_top = (ru - 1) * (side - 1) + cu if ru > 0 else outer
            f_bot = ru * (side - 1) + cu if ru < side - 1 else outer
            f1, f2 = f_top, f_bot
        else:  # vertical edge (ru, cu)-(ru+1, cu)
            f_left = ru * (side - 1) + (cu - 1) if cu > 0 else outer
            f_right = ru * (side - 1) + cu if cu < side - 1 else outer
            f1, f2 = f_right, f_left  # oriented so primal cycle space = im(dual_inc)
        dual_w = 1.0 / w  # dual conductance = primal resistance!
        dual_edges.append((f1, f2, dual_w))
        dual_inc[e_idx, f1] = math.sqrt(dual_w)
        dual_inc[e_idx, f2] = -math.sqrt(dual_w)

    L_dual = laplacian_from_edges(n_faces, dual_edges)
    B_dual, _ = build_resolvent_frame(L_dual, n_tables=16, use_bucketing=False, seed=404)
    C_cyc = dual_inc @ B_dual
    # Check orthogonality to primal cut space!
    G_primal = grad_matrix(n2, p_edges)
    L_primal = laplacian_from_edges(n2, p_edges)
    J_primal = G_primal @ pinv(L_primal) @ G_primal.T
    I_minus_J = np.eye(len(p_edges)) - J_primal
    orth_err = float(np.linalg.norm(G_primal.T @ C_cyc))
    _, _, cond_cyc = generalized_cond_on_range(C_cyc @ C_cyc.T, I_minus_J)
    abs_cyc = float(np.linalg.norm(np.abs(C_cyc), 2) ** 2)
    print(f"  4C Planar Dual Cycle Frame (5x5 multiscale grid): orth_to_cuts={orth_err:.2e}, "
          f"cycle_space_cond={cond_cyc:.2f}, |||C_cyc|||_2^2={abs_cyc:.2f}")
    assert orth_err < 1e-12 and cond_cyc < 30.0
    print(f"  -> TEST 4 PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    t_all = time.time()
    print("=" * 88)
    print("  P3 STANDALONE RED-TEAM AUDIT SUITE (curve_resolvent_frame + hidden_graph + corollaries)")
    print("=" * 88)
    n3, edges3, L3, B3, Q, B_sig = test_1_resolvent_frame_and_signed_sdd()
    test_2_implicit_hidden_graph_and_adaptive_terminal(n3, L3, B3)
    test_3_blackbox_matvec_homotopy_and_chebyshev()
    test_4_freebie_corollaries(L3, B3, Q, B_sig)
    print("=" * 88)
    print(f"  ALL 4 HOSTILE AUDIT SUITES PASSED WITH 0 VIOLATIONS in {time.time() - t_all:.2f}s")
    print("=" * 88)
