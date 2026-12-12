"""M126. Exhaust small recursive trees and exercise old and fresh requests."""
from collections import Counter
from itertools import product
from random import Random

from chain_snapshot import Snapshot, project
from local_rooted import LocalRooted


def exhaustive():
    histories = sides = heavy = 0
    for n in range(2, 6):
        for pars in product(*(range(i) for i in range(1, n))):
            tree = list(enumerate(pars, 1))
            for caps in product((1, 3), repeat=n-1):
                edges = [(a, b, c) for (a, b), c in zip(tree, caps)]
                f = LocalRooted(n, tree, edges)
                def visit():
                    nonlocal histories, sides, heavy
                    sides += f.audit(list(range(n)))
                    if len(f.roots) == n:
                        histories += 1
                        heavy += f.heavy
                    for x in range(1, n):
                        if x in f.roots:
                            continue
                        state = f.roots, f.choice, f.rep, f.cut, f.heavy
                        h = [r.copy() for r in f.hist]
                        f.mark(x)
                        visit()
                        f.roots, f.choice, f.rep, f.cut, f.heavy = state
                        f.hist = h
                visit()
    assert heavy
    print('recursive trees n=2..5, histories, sides, large detachments', histories, sides, heavy)


def run(rng, stats, depth=5, n=120):
    V0 = set(range(n))
    G = {i: (i, i+1, 1 << rng.randrange(8)) for i in range(n-1)}
    for i in range(n, n*3):
        a, b = rng.sample(range(n), 2)
        G[i] = (a, b, 1 << rng.randrange(10))
    layers = []
    y = list(range(n))
    for time in range(28):
        requests = set()
        if time:
            for _ in range(rng.randrange(1, 4)):
                e = rng.choice(sorted(G))
                a, b, w = G[e]
                G[e] = a, b, 1 << rng.randrange(15)
                requests.update((a, b))
        T = len(requests)
        V, real = V0, G
        cutoff = rng.randrange(depth) if time and rng.random() < .19 else depth
        layers = layers[:cutoff]
        prior = T
        for i in range(depth):
            if i == len(layers):
                tree = [(v, v-1 if time % 2 else rng.randrange(v)) for v in range(1, len(V))]
                L = Snapshot(V, real, y, rng, stats, tree, LocalRooted)
                for x in rng.sample(range(len(V)), len(V)//3):
                    L.f.mark(x)
                L.sync(V, real, set(), initial=True)
                layers.append(L)
                stats['install'] += 1
            else:
                L = layers[i]
                fresh = V-L.rep.keys()
                old = requests-fresh
                assert fresh <= requests and len(old) <= prior
                assert len(fresh) <= 4*i*T
                prior = len(old)
                before = L.rep
                roots = L.roots
                requests = L.sync(V, real, requests)
                assert requests & roots == {before[x] for x in old}
                assert requests-roots == L.roots-roots
                assert len(requests-roots) <= len(fresh)+4*len(old)
                assert len(requests) <= (1+4*(i+1))*T
                stats['fresh'] += len(fresh)
                stats['old'] += len(old)
            assert L.expand({v: y[v] for v in L.roots}) == {v: y[v] for v in V}
            before = real
            real = L.verify(real)
            assert real == project(before, L.rep)
            stats['sides'] += len(L.sides)
            V = L.roots


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    exhaustive()
    stats = Counter()
    for seed in range(12):
        run(Random(126+seed), stats)
    assert stats['fresh'] and stats['old'] and stats['renamed']
    print('12 five-level runs', sorted(stats.items()))
