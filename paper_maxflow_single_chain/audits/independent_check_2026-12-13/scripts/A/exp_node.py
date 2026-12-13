"""Independent exact-rational sanity checks of the single-node lemmas (sweep, decay, expansion)."""
import random, itertools, sys
from fractions import Fraction as Fr

def rand_graph(n, d, rng, clusters=2, p_in=0.9, p_out=0.08, par=2):
    lab = [rng.randrange(clusters) for _ in range(n)]
    deg = [0]*n; E = []
    pairs = [(u, v) for u in range(n) for v in range(u+1, n)]
    rng.shuffle(pairs)
    for u, v in pairs:
        p = p_in if lab[u] == lab[v] else p_out
        for _ in range(rng.randint(1, par)):
            if rng.random() < p and deg[u] < d and deg[v] < d:
                E.append((u, v)); deg[u] += 1; deg[v] += 1
    return E

def avg_step(x, E, R, d):
    y = [2*d*z for z in x]
    for u, v in E:
        if u in R and v in R:
            t = x[u]-x[v]; y[u] -= t; y[v] += t
    return [z/Fr(2*d) for z in y]

def replay(x, L, E, d):
    for R in L:            # oldest first
        x = avg_step(x, E, R, d)
    return x

def matrix(n, L, E, d):
    cols = [replay([Fr(int(i == j)) for i in range(n)], L, E, d) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]   # F[i][j]

def centered_rows(F, R, n):
    r = len(R)
    mu = [sum(F[i][j] for i in R)/r for j in range(n)]
    return {i: [F[i][j]-mu[j] for j in range(n)] for i in R}

def phi(A):
    return sum(a*a for row in A.values() for a in row)

def sweep(x, R, E, d, psi):
    """x centred on R (dict). Returns the level set at the minimal good threshold, or None."""
    Z = sum(v*v for v in x.values())
    pos = sum(v*v for v in x.values() if v > 0); neg = Z-pos
    s = 1 if neg <= pos else -1
    w = {i: (max(s*x[i], 0))**2 for i in R}
    b = Z/(8*len(R))
    best = None
    for t in sorted(set(w.values())):
        if t < b: continue
        S = {i for i in R if w[i] >= t}
        cut = sum((u in S) != (v in S) for u, v in E if u in R and v in R)
        if cut <= psi*d*len(S):
            best = S; break       # minimal good threshold = largest good level set
    return best, Z, w

def decide(g, L, R, E, d, psi, n):
    x = replay([Fr(v) for v in g], L, E, d)
    m = sum(x[i] for i in R)/len(R)
    xc = {i: x[i]-m for i in R}
    Z = sum(v*v for v in xc.values())
    En = sum((xc[u]-xc[v])**2 for u, v in E if u in R and v in R)
    if 128*En >= psi*psi*d*Z:
        return 'avg', L+[frozenset(R)], set(R), None, Z
    S, Z2, w = sweep(xc, R, E, d, psi)
    assert S is not None, 'sweep found no admissible level'
    assert 0 < len(S) and 9*len(S) <= 8*len(R), 'size'
    assert 4*sum(xc[i]**2 for i in S) >= Z, 'capture'
    return 'rem', L, set(R)-S, S, Z

def check_expansion(n, L, R, E, d, t, stats):
    cnt = 0
    Rl = sorted(R)
    for k in range(1, len(Rl)//2+1):
        for X in itertools.combinations(Rl, k):
            Xs = set(X)
            bd = sum((u in Xs) != (v in Xs) for u, v in E)
            assert d*k <= 2*t*bd, ('expansion violated', X, bd, t)
            cnt += 1
    stats['exp_sets'] += cnt

def run(seed, n, d, psi, rounds, stats, enum_every=3):
    rng = random.Random(seed)
    E = rand_graph(n, d, rng, clusters=rng.choice([1, 2, 3]), p_out=rng.choice([0.0, 0.05, 0.2]))
    L, R = [], set(range(n))
    bd_bound_ok = True
    for t in range(1, rounds+1):
        if len(R) <= 1: break
        F = matrix(n, L, E, d)
        A = centered_rows(F, R, n)
        P = phi(A)
        # exhaustive expected decay check (all 2^n sign vectors)
        if P > 0 and t % enum_every == 1:
            tot = Fr(0); EZ = Fr(0)
            for g in itertools.product((1, -1), repeat=n):
                kind, L2, R2, S, Z = decide(g, L, R, E, d, psi, n)
                EZ += Z
                P2 = phi(centered_rows(matrix(n, L2, E, d) if kind == 'avg' else F, R2, n)) if len(R2) else Fr(0)
                assert P2 <= P, 'potential increased'
                tot += P2
            tot /= 2**n; EZ /= 2**n
            assert EZ == P, 'E Z != Phi'
            assert tot <= (1-psi*psi/49152)*P, ('decay violated', float(tot/P))
            stats['decay_checks'] += 1
            stats['max_ratio'] = max(stats['max_ratio'], float(tot/P))
            stats['min_ratio'] = min(stats['min_ratio'], float(tot/P))
        if P <= Fr(1, 16):
            check_expansion(n, L, R, E, d, max(len(L), 1), stats)
            stats['lowphi_states'] += 1
        g = [rng.choice((1, -1)) for _ in range(n)]
        kind, L, R, S, Z = decide(g, L, R, E, d, psi, n)
        stats[kind] += 1
        if kind == 'rem':
            cutw = sum((u in S) != (v in S) for u, v in E if (u in R or u in S) and (v in R or v in S))
            assert cutw <= psi*d*len(S), 'width'
        bdR = sum((u in R) != (v in R) for u, v in E)
        assert bdR <= psi*d*(n-len(R)), 'cheap invariant'

if __name__ == '__main__':
    from collections import Counter
    stats = Counter(); stats['max_ratio'] = 0.0; stats['min_ratio'] = 1.0
    seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    for seed in range(seeds):
        rng = random.Random(1000+seed)
        n = rng.choice([5, 6, 7])
        d = rng.choice([4, 8, 16, 64])
        psi = rng.choice([Fr(1), Fr(1, 2), Fr(1, 4)])
        run(seed, n, d, psi, rounds=rng.choice([6, 12, 30]), stats=stats)
    print(dict(stats))
