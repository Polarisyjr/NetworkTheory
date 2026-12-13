"""Idealised outer loop (end_to_end sec 2): exact cache h=floor(T f)/T, all cuts enumerated.
Checks per step: gain >= 1/(32 J^2), V <= S^-16, Q>=0; per stage: on exit (no cut passes) E <= 48 b m,
entry bound 98/100 b m, step cap; final: scan 2s<1 gives optimal tree and max flow.  Integer arithmetic,
logs only for the analysis quantities."""
import sys, math, random, itertools
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from reduction_lib import build, mincost, dual_from_flow, is_spanning_tree, tree_solve, maxflow

def lg(num, den):  # natural log of num/den for big ints
    return math.log(num) - math.log(den)

def run(n, arcs, s, t, seed, J=32, verbose=True):
    rng = random.Random(seed)
    U, aug, N, o, p, Tarcs = build(n, arcs, s, t)
    A_ = [(a, b) for a, b, _ in Tarcs]; w0 = [c for _, _, c in Tarcs]; m = len(A_)
    d = [N * p[v] + 1 for v in range(N)]; d[o] -= N
    r = 1
    while r < 8 * m: r *= 2
    D = sum(abs(x) for x in d) // 2
    A = 1 + r * (N - 1) * D
    n1 = 1
    while n1 < N + m: n1 *= 2
    S = 16
    while S < max(n1, D, A * (4 * U + 1) + r): S *= 2
    b = S.bit_length() - 1
    assert J <= S
    c = [A * w0[i] + rng.randint(1, r) for i in range(m)]
    fopt = mincost(N, A_, c, d); O = sum(x * y for x, y in zip(fopt, c))
    assert O <= 2 * S * S
    T = S ** 48; tauI = T // S ** 32           # tau*T
    y = [0] * N                                # units 1/T
    cI = [x * T for x in c]
    LAM0 = S ** 4                              # lambda = 2^i = lamI / LAM0
    def slacks():
        return [cI[e] - y[A_[e][0]] + y[A_[e][1]] for e in range(m)]
    def sumL(sl):
        tot = 0.0
        for sI in sl:
            uI = max(sI, tauI)
            tot += lg(uI, T) + (sI / uI if sI != uI else 1.0) - 1.0
        return tot
    def G(lamI):  # lambda (O - d^T y) exact Fraction
        return Fr(lamI, LAM0) * (O - Fr(sum(a * bb for a, bb in zip(d, y)), T))
    nodes = [v for v in range(N) if v != o]
    subsets = []
    for k in range(1, N):
        for X in itertools.combinations(nodes, k): subsets.append(frozenset(X))
    total_steps = 0; maxV = 0
    qualified_prev = True
    for i in range(-4 * b, 8 * b + 1):
        lamI = 2 ** (i + 4 * b)
        dy = sum(a * bb for a, bb in zip(d, y))
        if dy < 0:
            y = [0] * N
        sl = slacks()
        E = float(G(lamI)) - sumL(sl)
        Q0 = float(Fr(lamI, LAM0) * Fr(sum(a * bb for a, bb in zip(d, y)), T)) + sumL(sl)
        assert Q0 >= -1e-6, ("Q negative at entry", Q0)
        if i == -4 * b: assert E <= 2 / S ** 2 + 1e-9
        else: assert E <= 100 * b * m + 1e-6, (i, E)
        steps = 0
        while True:
            sl = slacks()
            V = max(0, -min(sl)); maxV = max(maxV, V)
            assert V * S ** 16 <= T, "V > S^-16"
            hI = [T * T // max(x, tauI) for x in sl]      # h*T, rounded down to grid
            assert all(5 * S * h >= T and h <= S ** 32 * T for h in hI)
            wI = [1 << (h - 1).bit_length() for h in hI]
            best = None
            for X in subsets:
                gX = lamI * sum(d[v] for v in X) * T      # lambda d(X) * T * LAM0
                C = 0
                for e in range(m):
                    a, bb = A_[e]
                    if (a in X) != (bb in X):
                        C += wI[e]
                        gX -= (hI[e] if a in X else -hI[e]) * LAM0
                # g(X) = gX/(T*LAM0), C = C/T ; pass if |g| > C/J
                for sign in (1, -1):
                    if sign * gX * J > C * LAM0:
                        score = Fr(sign * gX, C)
                        if best is None or score > best[0]: best = (score, X, sign, C, gX)
            if best is None: break
            _, X, sign, C, gX = best
            assert 0 < C < 3 * J * S ** 33 * T
            etaI = T * T // (8 * J * C)                  # eta*T
            assert 16 * J * etaI * C >= T * T and 8 * J * etaI * C <= T * T
            before = sumL(sl); 
            lin = Fr(lamI, LAM0) * Fr(sign * etaI * sum(d[v] for v in X), T)
            for v in X: y[v] += sign * etaI
            gain = float(lin) + (sumL(slacks()) - before)
            assert gain >= 1 / (32 * J * J) * (1 - 1e-6) - 1e-9, ("gain", gain, 1 / (32 * J * J))
            steps += 1
            assert steps < 16384 * J * J * b * m
        total_steps += steps
        sl = slacks()
        E = float(G(lamI)) - sumL(sl)
        assert E <= 48 * b * m + 1e-6, ("stage exit not qualified", i, E)
        assert E >= -1 - 2 * b * m
    # final
    sl = slacks()
    assert G(2 ** (12 * b)) <= 50 * b * m
    scan = [e for e in range(m) if 2 * sl[e] < T]
    supp = [e for e in range(m) if fopt[e] > 0]
    ystar = dual_from_flow(N, A_, c, fopt, o)
    red = [c[e] - ystar[A_[e][0]] + ystar[A_[e][1]] for e in range(m)]
    unique = is_spanning_tree(N, A_, supp) and all(red[e] >= 1 for e in range(m) if e not in set(supp))
    res = dict(S=S, b=b, m=m, N=N, steps=total_steps, maxV_log2=(math.log2(maxV / T) if maxV else None), unique=unique)
    if unique:
        assert set(scan) == set(supp), "scan != tree"
        g = tree_solve(N, A_, scan, p, o)
        assert all(v >= 0 for v in g.values())
        F = g.get(2 * len(arcs), 0)
        assert F == maxflow(n, arcs, s, t)
        res['flow'] = F
    if verbose: print(res)
    return res

if __name__ == '__main__':
    J = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    run(2, [(0, 1, 1)], 0, 1, 1, J)
    run(2, [(0, 1, 3)], 0, 1, 2, J)
    run(2, [(1, 0, 2)], 0, 1, 3, J)
    run(2, [(0, 1, 0)], 0, 1, 4, J)
