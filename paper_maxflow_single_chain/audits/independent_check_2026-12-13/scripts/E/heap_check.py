"""Cross-check the repository's Selector (copied, unmodified) against brute force:
best() is None  <=>  every retained edge fails J|g_now(X_e)| > 2u_e, with *current* gradient
(arbitrary changes at roots) and brute-force rootless sides."""
import random, sys
sys.path.insert(0, 'theirs')
from paths_copy import Selector

rng = random.Random(3); none = some = 0
for t in range(4000):
    n = rng.randrange(2, 14)
    par = [None] + [rng.randrange(v) for v in range(1, n)]
    cap = {v: rng.choice([0, 1, 1, 2, 3, 5]) for v in range(1, n)}
    g = [rng.randrange(-3, 4) for _ in range(n)]
    g[0] -= sum(g)
    J = rng.choice([1, 2, 3, 8])
    S = Selector(par, cap, g, J)
    cur = list(g)
    for step in range(rng.randrange(0, n + 2)):
        x = rng.randrange(n)
        S.mark(x)
        # arbitrary gradient change at a current root
        r = rng.choice(sorted(S.roots)); dlt = rng.randrange(-5, 6)
        cur[r] += dlt; S.add_root_mass(r, dlt)
        # brute force
        adj = {v: [] for v in range(n)}
        for v in range(1, n):
            if v not in S.cut:
                adj[v].append(par[v]); adj[par[v]].append(v)
        passing = {}
        for e in range(1, n):
            if e in S.cut: continue
            sides = []
            for s in (e, par[e]):
                seen = {s}; todo = [s]
                for a in todo:
                    for c in adj[a]:
                        if {a, c} == {e, par[e]} or c in seen: continue
                        seen.add(c); todo.append(c)
                sides.append(seen)
            X = [s for s in sides if not (s & S.roots)]
            assert len(X) == 1
            gx = sum(cur[v] for v in X[0])
            sc = J * abs(gx) - 2 * cap[e]
            if sc > 0: passing[e] = (sc, X[0], gx)
        b = S.best()
        if b is None:
            none += 1; assert not passing
        else:
            some += 1
            e, v, z, cost = b
            assert e in passing and v in passing[e][1] and z == passing[e][2]
            assert passing[e][0] == max(p[0] for p in passing.values())
        # root masses
        for r in S.roots:
            comp = {r}; todo = [r]
            for a in todo:
                for c in adj[a]:
                    if c not in comp: comp.add(c); todo.append(c)
            assert S.mass[r] == sum(cur[v] for v in comp)
print('states with no candidate', none, 'with candidate', some)
