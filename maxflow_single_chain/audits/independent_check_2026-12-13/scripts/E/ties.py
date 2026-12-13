"""Heavy-tie variant: all true weights equal, tree-like graphs, no sparsifier noise, so that many u_e tie."""
import random
from collections import defaultdict
import sim_levels as S
tot = defaultdict(int)
for seed in range(200):
    rng = random.Random(777 + seed)
    n = rng.randrange(8, 40)
    C = S.Chain.__new__(S.Chain)
    C.rng = rng; C.n = n; C.depth = rng.choice([1, 2, 3]); C.noise = False; C.n_exc = rng.randrange(0, 5); C.forward_old = True
    C.E = [[rng.randrange(v), v, 2] for v in range(1, n)] + [[rng.randrange(n), rng.randrange(n), 2] for _ in range(rng.randrange(0, 3))]
    C.g = [0] * n
    for _ in range(n):
        a, b = rng.randrange(n), rng.randrange(n); C.g[a] += 1; C.g[b] -= 1
    C.levels = []; C.install_from(0)
    st = defaultdict(int); C.check(st)
    ties = sum(1 for L in C.levels for e in L.u for f in L.u if e < f and L.u[e] == L.u[f])
    tot['tiepairs'] += ties
    for step in range(rng.randrange(3, 12)):
        C.snapshot_prebatch()
        # keep weights equal: only gradient changes (batch changes weights; restore them)
        C.batch(rng.randrange(1, 4))
        C.check(st)
    for k, v in st.items(): tot[k] += v
print(dict(tot))
