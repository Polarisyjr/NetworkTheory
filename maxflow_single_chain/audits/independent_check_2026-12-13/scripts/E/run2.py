import random, sys
from collections import defaultdict
import sim_levels as S
def run(seed):
    rng = random.Random(10_000+seed)
    n = rng.randrange(30, 90)
    m = n - 1 + rng.randrange(0, 3 * n)
    depth = rng.choice([2, 3, 4, 5])
    C = S.Chain(n, m, depth, rng, noise=rng.random() < 0.7, n_exc=rng.randrange(3, 12))
    stats = defaultdict(int)
    C.check(stats)
    sizes = [len(L.tree_verts) for L in C.levels]
    for step in range(rng.randrange(5, 25)):
        C.snapshot_prebatch()
        C.batch(rng.randrange(1, 5))
        C.check(stats)
        if rng.random() < 0.1 and C.levels:
            C.install_from(rng.randrange(len(C.levels)))
            C.check(stats)
    stats['lv%d' % len(C.levels)] += 1
    return stats, sizes
tot = defaultdict(int)
for seed in range(int(sys.argv[1])):
    st, sizes = run(seed)
    if seed < 5: print(sizes)
    for k, v in st.items():
        tot[k] = max(tot[k], v) if k == 'maxchg' else tot[k] + v
print(dict(tot))
