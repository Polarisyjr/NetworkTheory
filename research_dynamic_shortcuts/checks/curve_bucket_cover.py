"""Check the cover in one partition on growing line distances, with grey answers."""
from collections import Counter
from random import Random

K, B, ALPHA, R = 3, 6, 2, 2
U = [0] * K
T = [0] * K
for j in reversed(range(K)):
    U[j] = 4 * ALPHA * (R if j == K - 1 else T[j+1])
    T[j] = 8 * ALPHA * U[j]
FAR = 16 * (128 * 10**3 + 1) * ALPHA * T[0]
stats = Counter()


class Block:
    def __init__(self, blocks, active, extra, parent=None):
        self.active, self.extra = active, extra
        self.j = next(j for j in reversed(range(K)) if len(active) < B**(K-j))
        self.family = parent.family if parent and self.j == parent.j else object()
        used = {b.color for b in blocks if b.family is self.family}
        self.color = min(set(range(B)) - used)
        self.key = self.j, self.color
        stats['same_family'] += bool(used)
        stats['reused'] += any(b.key == self.key for b in blocks)
        blocks.append(self)


def run(seed, shell=False):
    rng = Random(seed)
    if shell:
        # Scaled shell tolerance 1/4 to make nonempty shells possible on tiny tests.
        unit = T[0]
        line = list(range(18)) + [k*unit for k in range(1, 12)]
        pos = line + [3*FAR-x for x in reversed(line)]
    else:
        pos = [10*x + 1 for x in range(128)]
    n = len(pos)
    blocks = []
    Block(blocks, set(range(n)), set())

    def dist(x, y):
        return abs(pos[x] - pos[y])

    def query(x, marked, t, block=None, kind='active'):
        stats['calls'] += 1
        possible = [y for y in marked if dist(x, y) <= ALPHA*t]
        if block is not None:
            assert set(possible) <= getattr(block, kind)
        close = [y for y in possible if dist(x, y) <= t]
        if not close and (not possible or rng.randrange(3) == 0):
            stats['empty'] += 1
            return None
        y = max(possible, key=lambda z: dist(x, z)) if rng.randrange(2) else rng.choice(possible)
        stats['grey_hit'] += dist(x, y) > t
        return y

    def star(b, kind):
        return set().union(*(getattr(c, kind) for c in blocks if c.key == b.key))

    def verify():
        assert sum(len(b.active | b.extra) for b in blocks) == len(set().union(
            *(b.active | b.extra for b in blocks)))
        for b in blocks:
            assert b.active and b.active.isdisjoint(b.extra)
            for x in b.active:
                for y in range(len(pos)):
                    if dist(x, y) <= R:
                        assert y in b.active or y in b.extra
                for c in blocks:
                    if c is b:
                        continue
                    for y in c.active:
                        assert dist(x, y) > (ALPHA + 1)*R
                        if b.key == c.key:
                            assert dist(x, y) > ALPHA*T[b.j]
                    if b.key == c.key:
                        assert all(dist(x, y) > ALPHA*U[b.j] for y in c.extra)
        stats['snapshots'] += 1

    def grow(b, root):
        marks = star(b, 'active') - {root}
        core = seen = {root}
        front = [root]
        while True:
            for _ in range(2):
                nxt = []
                for x in front:
                    while True:
                        y = query(x, marks, T[b.j], b)
                        yield None
                        if y is None:
                            break
                        marks.remove(y)
                        nxt.append(y)
                front, seen = nxt, seen.union(nxt)
            if len(seen)*2 > len(b.active):
                return
            divisor = 4 if shell else 16*10**2
            if len(seen) <= 2*len(core) and divisor*len(seen-core) <= len(core):
                yield core, seen-core
                return
            core = seen

    def assign(b, active):
        marks, hits = star(b, 'extra'), set()
        for x in sorted(active):
            while True:
                y = query(x, marks, U[b.j], b, 'extra')
                if y is None:
                    yield None
                    break
                hits.add(y)
                marks.remove(y)
                yield None
        yield hits

    def race(a, b):
        tasks = [a, b]
        calls = [0, 0]
        while any(tasks):
            for i in range(2):
                if tasks[i]:
                    try:
                        result = next(tasks[i])
                    except StopIteration:
                        tasks[i] = None
                        continue
                    if result is not None:
                        return i, result, calls
                    calls[i] += 1
        raise AssertionError('no successful search')

    def split(b, x, y):
        assert dist(x, y) > FAR
        reps = []
        for z in (x, y):
            a = z if z in b.active else query(z, star(b, 'active'), R, b)
            if a is None:
                b.extra.remove(z)
                stats['dropped'] += 1
                return
            reps.append(a)
        i, (left, halo), calls = race(*(grow(b, a) for a in reps))
        assert sum(calls) <= 8*len(left)+1
        right = b.active - left - halo
        assert reps[i] in left and reps[1-i] in right
        assert all(dist(a, d) > T[b.j] for a in left for d in right)
        stats['demoted'] += len(halo)
        b.active -= halo
        b.extra |= halo
        sides = [left, right]
        k, hits, calls = race(*(assign(b, side) for side in sides))
        extras = [None, None]
        extras[k], extras[1-k] = hits, b.extra-hits
        sizes = [len(sides[l])+len(extras[l]) for l in range(2)]
        assert calls[k] == sizes[k] and sum(calls) <= 2*min(sizes)+1
        for l in range(2):
            assert all(dist(a, z) > U[b.j] for a in sides[l] for z in extras[1-l])
            assert (x, y)[i ^ l] in sides[l] | extras[l]
        stats['splits_'+str(b.j)] += 1
        blocks.remove(b)
        for side, ex in zip(sides, extras):
            Block(blocks, side, ex, b)

    def add(x):
        y = len(pos)
        pos.append(x)
        center = query(y, set.union(*(b.active for b in blocks)), R)
        if center is not None:
            next(b for b in blocks if center in b.active).extra.add(y)
            stats['attached'] += 1

    if shell:
        split(blocks[0], 0, n-1)
        verify()
        return
    for _ in range(70):
        add(pos[rng.randrange(n)] + rng.choice([-4, -2, 1, 3, 6]))
    for step in range(45):
        b = max(blocks, key=lambda c: len(c.active))
        ordered = sorted(b.active, key=pos.__getitem__)
        a = ordered[rng.randint(len(ordered)//3, 2*len(ordered)//3)]
        # Increase one gap. Sometimes cut immediately next to a satellite.
        gap = pos[a] - rng.choice([0, 0, 1, 3])
        pos = [z + (2*FAR if z >= gap else 0) for z in pos]
        while True:
            seq = sorted(b.active | b.extra, key=pos.__getitem__)
            if dist(seq[0], seq[-1]) <= FAR or b not in blocks:
                break
            split(b, seq[0], seq[-1])
        add(pos[rng.randrange(n)] + rng.choice([1, 2, 4]))
        verify()
    # A satellite can lose all protection after a further increase in distance.
    for b in blocks:
        for x in sorted(b.extra):
            if pos[x] > max(pos[y] for y in b.active):
                gap = pos[x]
                pos = [z + (2*FAR if z >= gap else 0) for z in pos]
                split(b, x, min(b.active))
                verify()
                return


for seed in range(12):
    run(seed)
    run(seed, True)
assert all(stats[k] for k in ('demoted', 'dropped', 'attached', 'same_family', 'reused',
                             'grey_hit', 'splits_0', 'splits_1', 'splits_2'))
print('single partition, growing distances, exact checks of all grey candidates')
for k in sorted(stats):
    print(k, stats[k])
