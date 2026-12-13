"""Own implementation of the height pruner of heights.md (static case b=c=8t) on tiny graphs.
Checks, by brute force: thin band exists at the cap, every pruned vertex has q>=14D, trim inequality (1),
bill (2), positive-height vertices keep q>15D (no descent needed), and the stable cut inequality at the end."""
import random, itertools, math, sys
from collections import Counter

def prune(n, D, E, ext, b, stats):
    c = b; K = 16*c
    g = math.ceil(math.log2(1+D*n)); r = 1+K*g; H = K*r
    live = set(range(n)); h = [0]*n; lost = list(ext); alive = [True]*len(E)
    inc = [[] for _ in range(n)]
    for k, (u, v) in enumerate(E): inc[u].append(k); inc[v].append(k)
    other = lambda k, v: E[k][1] if E[k][0] == v else E[k][0]
    def q(v):
        return 16*b*lost[v]-sum(max(-K, min(K, h[v]-h[other(k, v)])) for k in inc[v] if alive[k])
    L0 = sum(ext); P = 0; qs = {v: q(v) for v in live}; it = 0
    while True:
        it += 1
        if it % 500 == 1:
            assert all(qs[v] == q(v) for v in live)
            assert all(qs[v] > 15*D for v in live if h[v] > 0), 'positive height with q<=15D'
        over = [v for v in live if qs[v] > 16*D]
        if not over: break
        v = max(over, key=lambda x: h[x])
        if h[v] < H:
            q0 = qs[v]
            nb = [other(k, v) for k in inc[v] if alive[k]]
            diffs = [h[v]-h[o] for o in nb]
            mov = sum(1 for x in diffs if -K <= x < K)
            gaps = [K-x for x in diffs if -K <= x < K]+[-K-x for x in diffs if x < -K]
            step = min(gaps) if gaps else H-h[v]
            if mov: step = min(step, (q0-16*D-1)//mov+1)   # each unit raise inside starts with q>16D
            step = max(1, min(step, H-h[v]))
            h[v] += step; stats['raises'] += step
            qs[v] = q(v)
            for o in set(nb): qs[o] = q(o)
            assert qs[v] == q0-step*mov and qs[v] > 15*D
            continue
        vol = Counter()
        for x in live:
            if h[x] > 0: vol[(h[x]-1)//K+1] += D
        j = r; acc = 0; chosen = None
        while j >= 1:
            acc += vol[j]
            if K*vol[j] <= acc: chosen = j; break
            j -= 1
        assert chosen is not None, 'no thin band'
        t0 = (chosen-1)*K+1
        S = {x for x in live if h[x] >= t0}
        assert S and all(qs[x] >= 14*D for x in S)
        a = sum(lost[x] for x in S)
        w = sum(1 for k, (u, vv) in enumerate(E) if alive[k] and ((u in S) != (vv in S)))
        assert 13*D*len(S)+16*c*w <= 16*b*a, ('trim inequality', len(S), w, a)
        for k, (u, vv) in enumerate(E):
            if alive[k] and (u in S or vv in S):
                alive[k] = False
                if u not in S: lost[u] += 1
                if vv not in S: lost[vv] += 1
        live -= S; P += D*len(S); stats['trims'] += 1; stats['trimmed'] += len(S)
        qs = {x: q(x) for x in live}
        assert sum(16*b*lost[x] for x in live)+13*P <= 16*b*L0, 'bill (2)'
        assert all(qs[x] >= 0 for x in live)
    return live

def main(cases):
    rng = random.Random(7); stats = Counter()
    for case in range(cases):
        n = rng.randint(3, 8); D = rng.choice([4, 8]); t = rng.choice([1, 1, 2]); b = 8*t
        deg = [0]*n; E = []; dens = rng.choice([0.3, 0.7])
        for u in range(n):
            for v in range(u+1, n):
                for _ in range(rng.randint(1, 2)):
                    if rng.random() < dens and deg[u] < D and deg[v] < D:
                        E.append((u, v)); deg[u] += 1; deg[v] += 1
        ext = [rng.choice([0, 0, 0, rng.randint(0, D-deg[v])]) for v in range(n)]
        C = prune(n, D, E, ext, b, stats)
        bdC = sum(ext[v] for v in C)+sum((u in C) != (v in C) for u, v in E)
        assert bdC <= sum(ext)
        Cl = sorted(C)
        lostC = {v: ext[v]+sum(1 for (a, bb) in E if (a == v and bb not in C) or (bb == v and a not in C)) for v in C}
        for k in range(1, len(Cl)+1):
            for X in itertools.combinations(Cl, k):
                Xs = set(X)
                w = sum((u in Xs) != (v in Xs) for u, v in E if u in C and v in C)
                l = sum(lostC[v] for v in X)
                assert b*l <= D*k+b*w, ('stable', X, l, w)
                stats['cuts'] += 1
        stats['cases'] += 1; stats['nonempty_core'] += bool(C); stats['with_ext'] += bool(sum(ext))
        if case % 20 == 0: print(case, dict(stats), flush=True)
    print('FINAL', dict(stats))
main(int(sys.argv[1]) if len(sys.argv) > 1 else 100)
