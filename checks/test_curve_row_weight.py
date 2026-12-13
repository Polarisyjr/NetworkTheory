"""Check Hamming bits, nonadaptive rewirings, capped decoding and packing."""
from collections import Counter
from itertools import product
from random import Random

from curve_row_weight import depth, pack, decode, rows, duplicates, terminal_pairs


def counts(g, x):
    paths = [((), x)]
    for layer in g:
        paths = [(a+(i,), layer[i]) for a, u in paths for i in (2*u, 2*u+1)]
    return Counter(y for _, y in paths)


def direct(g, x):
    odds = sum(count % 2 for count in counts(g, x).values())
    return (odds//2) & 1


def exhaustive():
    n = 2
    count = 0
    for seq in product(range(n), repeat=12):
        g = [seq[i:i+4] for i in range(0, 12, 4)]
        assert rows(g) == [direct(g, x) for x in range(n)]
        assert rows(g) == terminal_pairs(g)
        assert duplicates(g) == [int(len(counts(g,x)) < 8) for x in range(n)]
        count += 1
    # Equality probability of two ANDs for one uniform mask column.
    for pair, matches in [((0, 2), 12), ((2, 3), 10)]:
        i, j = pair
        assert sum((a[0] & a[1]) == (a[i] & a[j])
                   for a in product(range(2), repeat=4)) == matches
    for b in range(18, 1025):
        N = 1 << b
        d = depth(N)
        assert (4**d)*d*4096 <= N < (4**(d+1))*(d+1)*4096
    rng = Random(381)
    for d in range(2, 7):
        for n in range(7, 36):
            g = [[rng.randrange(n) for _ in range(2*n)] for _ in range(d)]
            assert rows(g) == terminal_pairs(g)
            dup = duplicates(g)
            bits = rows(g)
            for x in range(n):
                c = counts(g,x)
                assert dup[x] == (len(c) < 1 << d)
                if len(c) >= (1 << d)-1:
                    assert dup[x] == bits[x]
    print('complete products, depths', count, 1007)


def planted():
    # One perfect tree apart from the prescribed final pair. Equal signatures
    # are supplied separately to test both pruning and the time guard.
    d = 8
    n = 1 << d
    g = [[j % n for j in range(2*n)] for _ in range(d)]
    g[-1][n-1] = 0
    assert direct(g, 0) == rows(g)[0] == 1
    rng = Random(131)
    starts = [1]+[0]*(n-1)
    worst = {}
    masks = [[0]*(2*n)]*(d-1)
    signs = [[0]*n]*(d-1)
    assert list(decode(g, (starts, masks, signs), worst)) == []
    assert worst['overflows'] == 1
    success = visits = 0
    for _ in range(300):
        masks = [[rng.getrandbits(6) for i in range(2*n)] for j in range(1,d)]
        signs = [[0]*n for j in range(1,d)]
        for j in range(1, d):
            signs[j-1][0] = masks[j-1][0] & masks[j-1][(2 << j)-1]
        stats = {}
        got = list(decode(g, (starts, masks, signs), stats))
        if got:
            assert got == [(0, ((0,)*d, tuple((2 << j)-1 for j in range(d))))]
            success += 1
        visits += stats['visits']
    assert success > 210
    print('clean fingerprints, decoded, frontier visits', 300, success, visits)


def verify(pairs, cycles):
    used = set()
    for cycle in cycles:
        seen = set()
        start = prev = None
        for e, orient in cycle:
            assert orient in (1, -1) and e not in used
            used.add(e)
            u, v = pairs[e][::orient]
            if start is None:
                start = u
            assert u not in seen and (prev is None or u == prev)
            seen.add(u)
            prev = v
        assert prev == start and seen
    return used


def trial(n, d, seed, corrupt=False, boolean=False):
    rng = Random(seed)
    count = n*((n+1).bit_length()**2)
    pairs = [(rng.randrange(n), rng.randrange(n)) for _ in range(count)]
    calls = []

    def oracle(g):
        calls.append(1)
        answer = duplicates(g) if boolean else rows(g)
        for x in range(0, n, max(1,n//20)):
            truth = int(len(counts(g,x)) < 1 << d) if boolean else direct(g, x)
            assert answer[x] == truth
        if corrupt:
            for x in range(0, n, 23):
                answer[x] ^= 1
        return answer

    used = set()

    def record(x, left, right, path):
        assert len(set(path)) == 2*d and left[0] == 2*x and right[0] == 2*x+1
        u = v = x
        for j in range(d):
            assert pairs[path[j]][0] == u and pairs[path[d+j]][0] == v
            assert left[j]//2 == u and right[j]//2 == v
            u, v = pairs[path[j]][1], pairs[path[d+j]][1]
            assert (u == v) == (j+1 == d)
        if used.isdisjoint(path):
            used.update(path)

    stats = {}
    cycles = pack(n, pairs, rng, oracle, d, stats=stats, observe=record)
    assert stats['queries'] == 1+6*(d-1) == len(calls)
    assert used == verify(pairs, cycles)
    assert len(used) == stats['accepted']*2*d and all(len(c) <= 2*d for c in cycles)
    assert stats['visits'] <= (16*d+64*d)*stats['active']
    print('n,d,corrupt,boolean', n, d, int(corrupt), int(boolean), 'active recovered accepted edges',
          stats['active'], stats['recovered'], stats['accepted'], len(used))
    return len(used)


if __name__ == '__main__':
    exhaustive()
    planted()
    assert not pack(8, [(1, 0)]*12, Random(19), d=2)
    assert pack(2, [(0, 0), (1, 0)], Random(19)) == [[(0, 1)]]
    assert sum(trial(n, d, seed, bad) for n, d, seed, bad in [
        (512, 3, 71, False), (2048, 4, 72, False),
        (4096, 4, 73, True), (8192, 5, 74, False)]) > 100
    assert trial(2048, 4, 72, boolean=True) > 0
