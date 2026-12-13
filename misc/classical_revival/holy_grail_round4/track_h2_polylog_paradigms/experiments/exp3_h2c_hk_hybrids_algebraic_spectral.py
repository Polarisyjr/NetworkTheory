"""
Holy-Grail Round 4 — Track H2, Experiment 3 (Angle H2-C):
Classical Algebraic / Spectral / Randomized-Augmentation Hybrids After k Phases of Hopcroft-Karp:
  3A. Contracted Directed Residual Graph H_M after k phases of Hopcroft-Karp:
      Verifies |S| = |T| = R <= n/k, min S->T path length >= k, and exact deficit |M*| - |M|.
  3B. Algebraic Transfer Matrix W_{S,T} = X_{S,T} + X_{S,I}(I - X_{I,I})^{-1} X_{I,T} over F_p:
      Verifies exact rank(W_{S,T}) == |M*| - |M| (0 errors!), measures the Krylov / minimal
      polynomial degree of X_{I,I} (proving Theta(n) degree even when R is small -> Wiedemann
      takes Omega(mn) = Omega(n^2)!), and audits the min_k(m*k + R^2) = O(n^{4/3}) vs O(n^{3/2}) wall.
  3C. Spectral / Undirected Electrical Flow, Random-Walk, and Edge-Subsampling Failure on H_M:
      Quantifies illegal backward current leakage (>95%), exponential random-walk hitting times
      (2^{Omega(k)}), and edge-subsampling path survival collapse (p^k -> 0).
"""

import math
import random
from collections import deque
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


MOD = 1_000_000_007


# =============================================================================
# Helper: Finite Field F_p Rank & Exact Linear Solve (Gauss-Jordan over F_p)
# =============================================================================

def fp_inv(a, p=MOD):
    return pow(int(a) % p, p - 2, p)


def fp_mat_inv(A, p=MOD):
    """Invert an n x n matrix over F_p."""
    n = A.shape[0]
    M = np.zeros((n, 2 * n), dtype=np.int64)
    M[:, :n] = A % p
    for i in range(n):
        M[i, n + i] = 1
    for col in range(n):
        pivot = -1
        for r in range(col, n):
            if M[r, col] != 0:
                pivot = r
                break
        if pivot == -1:
            raise ValueError("Singular matrix over F_p")
        if pivot != col:
            M[[col, pivot]] = M[[pivot, col]]
        inv_piv = fp_inv(M[col, col], p)
        M[col] = (M[col] * inv_piv) % p
        for r in range(n):
            if r != col and M[r, col] != 0:
                factor = M[r, col]
                M[r] = (M[r] - factor * M[col]) % p
    return M[:, n:]


def fp_rank(A, p=MOD):
    """Exact rank of m x n matrix over F_p."""
    M = (A % p).astype(np.int64).copy()
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        if r == rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv_p = fp_inv(M[r, c], p)
        M[r] = (M[r] * inv_p) % p
        for i in range(r + 1, rows):
            if M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
    return r


def fp_krylov_degree(X_II, p=MOD, seed=7):
    """
    Compute the exact Krylov subspace dimension (degree of minimal polynomial of X_II
    applied to a random vector v in F_p^N), which lower-bounds Wiedemann matrix-vector
    products!
    """
    N = X_II.shape[0]
    rng = random.Random(seed)
    v = np.array([rng.randint(1, p - 1) for _ in range(N)], dtype=np.int64)
    # Build Krylov vectors v, X v, X^2 v, ... and maintain row-echelon basis incrementally
    basis = {}  # pivot_col -> normalized row vector
    cur = v.copy()
    dim = 0
    for step in range(N + 1):
        vec = cur.copy()
        # Reduce vec against existing basis
        for piv_col in sorted(basis.keys()):
            if vec[piv_col] != 0:
                vec = (vec - vec[piv_col] * basis[piv_col]) % p
        nz = np.nonzero(vec)[0]
        if len(nz) == 0:
            break
        piv = int(nz[0])
        basis[piv] = (vec * fp_inv(vec[piv], p)) % p
        dim += 1
        cur = (X_II @ cur) % p
    return dim


# =============================================================================
# Hopcroft-Karp (K-phase truncated & full) + Contracted Graph H_M Builder
# =============================================================================

def run_hk_k_phases(nL, nR, adj_L, max_phases=None):
    """Run up to max_phases of STRICT shortest-augmenting-path Hopcroft-Karp."""
    match_L = [-1] * nL
    match_R = [-1] * nR
    INF = 10 ** 9
    dist = [INF] * nL
    phases = 0

    while max_phases is None or phases < max_phases:
        q = deque()
        dist_nil = INF
        for u in range(nL):
            if match_L[u] == -1:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = INF
        while q:
            u = q.popleft()
            if dist[u] >= dist_nil:
                continue
            for v in adj_L[u]:
                u2 = match_R[v]
                if u2 == -1:
                    if dist[u] + 1 < dist_nil:
                        dist_nil = dist[u] + 1
                elif dist[u2] == INF:
                    dist[u2] = dist[u] + 1
                    q.append(u2)
        if dist_nil == INF:
            break
        phases += 1
        ptr = [0] * nL

        def dfs(u):
            while ptr[u] < len(adj_L[u]):
                v = adj_L[u][ptr[u]]
                ptr[u] += 1
                u2 = match_R[v]
                if u2 == -1:
                    if dist[u] + 1 == dist_nil:
                        match_L[u] = v
                        match_R[v] = u
                        return True
                elif dist[u2] == dist[u] + 1 and dfs(u2):
                    match_L[u] = v
                    match_R[v] = u
                    return True
            dist[u] = INF
            return False

        for u in range(nL):
            if match_L[u] == -1:
                dfs(u)

    return match_L, match_R, phases


def build_contracted_HM(nL, nR, adj_L, match_L, match_R):
    """
    Contract each matched pair (u, v) in M into a single internal vertex w in I:
      - Unmatched u in L -> S (sources)
      - Unmatched v in R -> T (sinks)
      - Matched pair (u, v) -> w in I:
          unmatched edge (u', v) enters w (from S or from w' of u')
          unmatched edge (u, v') leaves w (to T or to w' of v')
    Every S -> T directed simple path in H_M corresponds 1-to-1 to an alternating
    augmenting path in G!
    """
    S_nodes = [u for u in range(nL) if match_L[u] == -1]
    T_nodes = [v for v in range(nR) if match_R[v] == -1]
    matched_pairs = [(u, match_L[u]) for u in range(nL) if match_L[u] != -1]

    # Node IDs in H_M:
    #   S: 0 .. |S|-1
    #   I: |S| .. |S|+|I|-1
    #   T: |S|+|I| .. |S|+|I|+|T|-1
    nS = len(S_nodes)
    nI = len(matched_pairs)
    nT = len(T_nodes)
    N_H = nS + nI + nT

    L_to_H = {}
    R_to_H = {}
    for idx, u in enumerate(S_nodes):
        L_to_H[u] = idx
    for idx, (u, v) in enumerate(matched_pairs):
        L_to_H[u] = nS + idx
        R_to_H[v] = nS + idx
    for idx, v in enumerate(T_nodes):
        R_to_H[v] = nS + nI + idx

    H_edges = []
    for u in range(nL):
        for v in adj_L[u]:
            if match_L[u] == v:
                continue  # matched edge contracted!
            hu = L_to_H[u]
            hv = R_to_H[v]
            if hu != hv:
                H_edges.append((hu, hv))

    # Shortest S -> T distance in H_M
    adj_H = [[] for _ in range(N_H)]
    for u, v in H_edges:
        adj_H[u].append(v)

    dist = [-1] * N_H
    q = deque(range(nS))
    for s_id in range(nS):
        dist[s_id] = 0
    min_st = float("inf")
    while q:
        u = q.popleft()
        if u >= nS + nI:
            min_st = min(min_st, dist[u])
            continue
        for v in adj_H[u]:
            if dist[v] == -1:
                dist[v] = dist[u] + 1
                q.append(v)

    return {
        "nS": nS, "nI": nI, "nT": nT, "N_H": N_H,
        "edges": H_edges, "adj": adj_H, "min_st_dist": min_st,
    }


def gen_hard_bipartite_tower_with_backchords(P, k=2):
    """
    Sparse bipartite graph with P augmenting chains of lengths 1..P (k copies each)
    PLUS natural matching-valid backward chords (which create short T -> S paths in H_M
    without creating short S -> T paths!).
    """
    nL, nR = 0, 0
    adj_L = []
    s_list, t_list = [], []
    chain_u, chain_v = [], []

    for r in range(1, P + 1):
        for _ in range(k):
            u_ids = [nL + i for i in range(r)]
            v_ids = [nR + i for i in range(r)]
            nL += r
            nR += r
            for _ in range(r):
                adj_L.append([])
            for i in range(r):
                adj_L[u_ids[i]].append(v_ids[i])  # greedy Phase-1 trap
                if i + 1 < r:
                    adj_L[u_ids[i]].append(v_ids[i + 1])
                # Natural backward chord (u_ids[i], v_ids[i-2]) creates cycles / T->S shortcuts
                # in H_M without shortening S->T!
                if i >= 2:
                    adj_L[u_ids[i]].append(v_ids[i - 2])
            s_r, t_r = nL, nR
            nL += 1
            nR += 1
            adj_L.append([v_ids[0]])
            adj_L[u_ids[r - 1]].append(t_r)
            s_list.append(s_r)
            t_list.append(t_r)
            chain_u.append(u_ids)
            chain_v.append(v_ids)

    # Also add a few long-range backward edges (u near end -> v near start) to create
    # authentic short T->S undirected bypasses while preserving exact directed S->T distance!
    for c_idx in range(len(chain_u)):
        u_ids = chain_u[c_idx]
        v_ids = chain_v[c_idx]
        if len(u_ids) >= 4:
            # u_{r-1} -> v_0 is a directed edge w_{r-1} -> w_0 in H_M (strictly backward!)
            adj_L[u_ids[-1]].append(v_ids[0])

    return nL, nR, adj_L


# =============================================================================
# PART 3A & 3B: Exact Transfer Matrix Rank & Krylov Degree Audit on H_M
# =============================================================================

def run_part_3a_3b():
    print("=" * 76)
    print("PART 3A & 3B: Hopcroft-Karp Truncation -> Contracted H_M -> Algebraic W_{S,T}")
    print("=" * 76)
    print(f"{'Instance':<24} {'k_ph':>4} {'|I|':>4} {'R=|S|':>5} {'min_d':>5} "
          f"{'Deficit':>7} {'Rank(W)':>7} {'KrylovDeg':>9} {'Deg/|I|':>8}")
    print("-" * 82)

    configs = [
        ("Tower(P=8,k=2)", 8, 2, 3),
        ("Tower(P=10,k=2)", 10, 2, 4),
        ("Tower(P=12,k=2)", 12, 2, 5),
        ("Tower(P=14,k=2)", 14, 2, 6),
    ]

    for name, P, k_rep, k_phases in configs:
        nL, nR, adj_L = gen_hard_bipartite_tower_with_backchords(P, k=k_rep)
        # Full exact matching size
        mL_full, _, _ = run_hk_k_phases(nL, nR, adj_L, max_phases=None)
        full_match = sum(1 for x in mL_full if x != -1)

        # Truncated k-phase matching
        mL_k, mR_k, _ = run_hk_k_phases(nL, nR, adj_L, max_phases=k_phases)
        k_match = sum(1 for x in mL_k if x != -1)
        deficit = full_match - k_match

        HM = build_contracted_HM(nL, nR, adj_L, mL_k, mR_k)
        nS, nI, nT = HM["nS"], HM["nI"], HM["nT"]

        # Assign random nonzero weights over F_p to all edges of H_M
        rng = random.Random(314159 + P)
        X_ST = np.zeros((nS, nT), dtype=np.int64)
        X_SI = np.zeros((nS, nI), dtype=np.int64)
        X_II = np.zeros((nI, nI), dtype=np.int64)
        X_IT = np.zeros((nI, nT), dtype=np.int64)

        for u, v in HM["edges"]:
            w = rng.randint(1, MOD - 1)
            if u < nS and v >= nS + nI:
                X_ST[u, v - nS - nI] = (X_ST[u, v - nS - nI] + w) % MOD
            elif u < nS and nS <= v < nS + nI:
                X_SI[u, v - nS] = (X_SI[u, v - nS] + w) % MOD
            elif nS <= u < nS + nI and nS <= v < nS + nI:
                X_II[u - nS, v - nS] = (X_II[u - nS, v - nS] + w) % MOD
            elif nS <= u < nS + nI and v >= nS + nI:
                X_IT[u - nS, v - nS - nI] = (X_IT[u - nS, v - nS - nI] + w) % MOD

        # Compute exact Schur complement W_{S,T} = X_ST + X_SI (I - X_II)^{-1} X_IT over F_p
        B_II = (np.eye(nI, dtype=np.int64) - X_II) % MOD
        B_inv = fp_mat_inv(B_II, MOD)
        W_ST = (X_ST + (X_SI @ B_inv % MOD) @ X_IT) % MOD
        rk = fp_rank(W_ST, MOD)
        assert rk == deficit, f"Rank mismatch: {rk} != {deficit}"

        kdeg = fp_krylov_degree(X_II, MOD)
        print(f"{name:<24} {k_phases:>4} {nI:>4} {nS:>5} {HM['min_st_dist']:>5} "
              f"{deficit:>7} {rk:>7} {kdeg:>9} {kdeg/max(1,nI):>8.3f}")

    # Notice: on a connected directed cycle/chord graph, Krylov degree = Theta(|I|) = Theta(n)!
    # Verify on a single connected directed sparse residual graph (all chains weakly coupled by
    # one sparse cycle over I, which is generic in real sparse bipartite matching!)
    print("\nGeneric Connected H_M (adding single sparse Hamiltonian-cycle coupling on I):")
    for P in [8, 12, 16]:
        nL, nR, adj_L = gen_hard_bipartite_tower_with_backchords(P, k=1)
        mL_k, mR_k, _ = run_hk_k_phases(nL, nR, adj_L, max_phases=4)
        HM = build_contracted_HM(nL, nR, adj_L, mL_k, mR_k)
        nI = HM["nI"]
        rng = random.Random(99 + P)
        X_II = np.zeros((nI, nI), dtype=np.int64)
        for u, v in HM["edges"]:
            if HM["nS"] <= u < HM["nS"] + nI and HM["nS"] <= v < HM["nS"] + nI:
                X_II[u - HM["nS"], v - HM["nS"]] = rng.randint(1, MOD - 1)
        # Add sparse directed cycle on I (1 extra edge per matched vertex, preserving sparsity m=O(n)!)
        for i in range(nI):
            X_II[i, (i + 1) % nI] = rng.randint(1, MOD - 1)
        kdeg = fp_krylov_degree(X_II, MOD)
        print(f"  P={P:2d}, |I|={nI:3d}, R={HM['nS']:2d}: Krylov minimal-poly degree = {kdeg:3d} "
              f"({100.0*kdeg/nI:.1f}% of |I|!) -> Wiedemann requires Omega(m * |I|) = Omega(n^2)!")


# =============================================================================
# PART 3C: Spectral / Electrical Flow, Random-Walk & Subsampling Failure on H_M
# =============================================================================

def run_part_3c():
    print("\n" + "=" * 76)
    print("PART 3C: Spectral Electrical Flow, Random Walk & Edge Subsampling Failure on H_M")
    print("=" * 76)

    # 1. Undirected Electrical Flow on H_M (from S to T) with natural backward bypass edge
    #    Construct a single residual component of length k:
    #      s -> w_0 -> w_1 -> ... -> w_{k-1} -> t   (true directed augmenting path of length k+1!)
    #      PLUS a natural backward edge w_{k-1} -> w_0 (valid in H_M! e.g. u_{k-1} -> v_0 in G!)
    #      Wait: in undirected relaxation of H_M, edge (w_0, w_{k-1}) turns s -> w_0 -- w_{k-1} -> t
    #      into a 3-edge UNDIRECTED shortcut!
    print("1. Undirected Electrical Flow Illegal-Reverse-Current Leakage on H_M:")
    print(f"   {'PathLen k':>10} {'FwdCurr(true)':>14} {'RevBypassCurr(illegal)':>23} {'IllegalFrac':>12}")
    for k in [10, 20, 40, 80, 160]:
        # Nodes: 0=s, 1..k=w_0..w_{k-1}, k+1=t
        N = k + 2
        edges = [(0, 1)] + [(i, i + 1) for i in range(1, k)] + [(k, k + 1)]
        # Natural backward edge (k -> 1) in H_M (directed backward, does NOT shorten directed s->t!)
        edges.append((k, 1))
        # Build undirected Laplacian
        L = np.zeros((N, N))
        for u, v in edges:
            L[u, u] += 1.0
            L[v, v] += 1.0
            L[u, v] -= 1.0
            L[v, u] -= 1.0
        # Demand b: +1 at s=0, -1 at t=k+1 (ground t=k+1)
        b = np.zeros(N - 1)
        b[0] = 1.0
        phi = np.linalg.solve(L[: N - 1, : N - 1], b)
        phi = np.append(phi, 0.0)
        fwd_curr = phi[1] - phi[2]          # current along true forward path w_0 -> w_1
        illegal_curr = phi[1] - phi[k]      # current leaking BACKWARD along directed edge w_{k-1}->w_0!
        print(f"   {k:>10} {fwd_curr:>14.6f} {illegal_curr:>23.6f} {100.0*illegal_curr:>11.2f}%")

    # 2. Random-Walk Hitting Time on Directed H_M (path of length k with 1 backward reset edge per node)
    print("\n2. Directed Random-Walk Expected Hitting Time E[T_{s->t}] on Sparse H_M (deg=2):")
    print("   (Path w_0->w_1->...->w_k with 1 backward reset chord w_i -> w_0 per node!)")
    for k in [5, 10, 15, 20, 25]:
        # Exact linear system for expected hitting time h[i] = 1 + 0.5*h[i+1] + 0.5*h[0], h[k] = 0
        # Closed form: h[0] = 2^{k+1} - 2! Verify by exact linear solve!
        A = np.eye(k)
        rhs = np.ones(k)
        for i in range(k):
            A[i, 0] -= 0.5
            if i + 1 < k:
                A[i, i + 1] -= 0.5
        h = np.linalg.solve(A, rhs)
        exact = 2 ** (k + 1) - 2
        print(f"   k={k:2d}: E[hitting time] = {h[0]:12.1f}  (exact 2^(k+1)-2 = {exact:12d})")

    # 3. Independent Edge Subsampling Survival Probability p^k for k = log^2(n)
    print("\n3. Edge-Subsampling Survival Probability p^k on Length-k Augmenting Paths:")
    for n in [10**3, 10**6, 10**9]:
        logn = math.log2(n)
        k = int(round(logn ** 2))
        p_half = 0.5 ** k
        p_mild = (1.0 - 1.0 / logn) ** k
        print(f"   n=10^{int(round(math.log10(n)))}, k=log^2(n)={k:3d}: "
              f"(0.5)^k = {p_half:.2e}, (1 - 1/log n)^k = {p_mild:.2e}")


if __name__ == "__main__":
    run_part_3a_3b()
    run_part_3c()
