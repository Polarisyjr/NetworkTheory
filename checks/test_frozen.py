"""M136. Exhaust withdrawal orders, then attack full samples adaptively."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from random import Random
from types import SimpleNamespace
from frozen import Frozen, FrozenBlock


def sides(n):
    for mask in range(1, 1 << (n-1)):
        yield {v for v in range(n) if mask >> v & 1}


def width(E, X):
    return sum(w for a, b, w in E if (a in X) != (b in X))


def ordered():
    n = 8
    rng = Random(136)
    mat = [[0]*n for _ in range(n)]
    for a, b in combinations(range(n), 2):
        mat[a][b] = mat[b][a] = rng.randrange(-9, 10)
    z = max(Fraction(abs(sum(mat[a][b] for a in X for b in set(range(n))-X)),
                     min(len(X), n-len(X))) for X in sides(n))
    checks = 0
    for seq in permutations(range(n)):
        cost = 0
        for i, v in enumerate(seq):
            cost += abs(sum(mat[v][x] for x in seq[:i]))
            assert cost*z.denominator <= 2*i.bit_length()*z.numerator*(i+1)
            checks += 1
    print('ordered prefixes', checks)


def attack():
    # Tight diagnostic thresholds, intentionally below theoretical oversampling.
    n = 12
    pairs = dict(enumerate([(u, v) for _ in range(16) for u, v in combinations(range(n), 2)]))
    ctx = SimpleNamespace(stats=Counter(), edges={0: (0, 1, 1)}, rng=Random(11),
                          target=128, delta=Fraction(5, 64))
    f = FrozenBlock(pairs, 256, 22, ctx)
    seq = sorted(i for i in f.initial if 0 in pairs[i])
    static = Counter(pairs[i] for i in f.initial)
    samples = [(a, b, 2*w) for (a, b), w in static.items()]
    checks = 0
    for e in seq:
        if f.order:
            break
        f.delete(e)
        f.audit()
        if f.order:
            break
        assert e in f.selected
        for X in sides(n):
            # Each pair has multiplicity 16. Test without expanding parallel edges.
            true = 16*len(X)*(n-len(X))-sum((a in X) != (b in X)
                   for i in seq[:f.external] for a,b in [pairs[i]])
            assert true <= 2*width(samples, X) <= 3*true
            checks += 1
    assert f.order and ctx.stats['error'] and ctx.stats['budget']
    assert len(f.order) == n and not f.selected
    print('stress cuts', checks, f.external, 'deletions,', len(f.order), 'retired', sorted(ctx.stats.items()))


class Balanced:
    def __init__(self):
        self.bits = 0

    def getrandbits(self, k):
        if k == 0:
            return 0
        assert k == 1
        self.bits += 1
        return self.bits % 2


def matched():
    # Each static parallel pair has zero cut error. Use a valid deterministic
    # input to the wrapper, including its theoretical delta and expansion.
    n = 4
    E = {i: (2*(i//256), 2*(i//256)+1, 1) for i in range(512)}
    E[512] = (1, 2, 2)
    # The two-point blocks have phi=1/2, gamma=3/8, epsilon=1/2.
    rng = Balanced()
    f = Frozen(E, 64, 32, Fraction(1, 32), rng)
    checks = 0
    for step in range(49):
        H = f.output()
        for X in sides(n):
            u, v = width(E.values(), X), width(H.values(), X)
            assert u <= 2*v <= 3*u
            checks += 1
        if step == 48:
            break
        pools = sorted(set(batch.owner[e] for e, batch in f.loc.items())-{None},
                       key=lambda block: block.serial)
        e = next(block.ids[i] for block in pools if block.inv > 1
                 for i in sorted(block.selected) if block.ids[i] in block.local)
        bits = rng.bits
        serial = f.stats['blocks']
        E.pop(e)
        f.sync(E)
        if f.stats['blocks'] == serial:
            assert rng.bits == bits
    assert all(f.stats[k] for k in ('budget', 'reinsert', 'ghost_hits', 'carry'))
    print('exact static pairs, cuts', checks, sorted(f.stats.items()))


if __name__ == '__main__':
    ordered()
    attack()
    matched()
