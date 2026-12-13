"""M120 reference only. Enumerate all induced cuts, use undersized sampling rates."""
from collections import Counter
from random import Random


def bits(s):
    while s:
        yield s & -s
        s &= s-1


def submasks(s):
    t = s
    while t:
        yield t
        t = (t-1) & s


def classes(edges, n):
    # Each vertex name is a one-bit mask, each non-loop endpoint pair has two bits.
    allv = (1 << n) - 1
    weak = {}
    tests = {}
    pairs = Counter(edges.values())
    pairs.pop(0, None)
    for s in submasks(allv):
        if s & (s-1) == 0:
            continue
        inside = {e: c for e, c in pairs.items() if s & e == e}
        cuts = [(x, sum(c for e, c in inside.items() if x & e not in (0, e)))
                for x in submasks(s ^ (s & -s))]
        lam = min(c for _, c in cuts)
        if not lam:
            continue
        q = 1 << (lam.bit_length()-1)
        for e in inside:
            weak[e] = max(weak.get(e, 0), q)
        while q:
            if not any(t & s == s for t, _ in tests.get(q, [])):
                assert all(t & s == 0 for t, _ in tests.get(q, []))
                tests.setdefault(q, []).append((s, cuts))
            q //= 2
    scales = {e: weak[z] for e, z in edges.items() if z}
    for q in tests:
        assert sum(v <= q for v in scales.values()) <= 2*q*(n-1)
    return scales, tests


def run(seed):
    rng = Random(seed)
    original = {e: tuple(sorted(rng.sample(range(16), 2))) for e in range(200)}
    starts = [0, 8]
    scale, sample, tag, spent = {}, {}, Counter(), set()
    stats = Counter()
    k = 16

    def draw(e):
        tag[e] += 1
        inv = max(1, scale[e] // k)
        sample[e] = inv if rng.randrange(inv) == 0 else 0

    for step in range(14):
        label = [1 << (sum(x <= i for x in starts)-1) for i in range(16)]
        edges = {e: label[i] ^ label[j] for e, (i, j) in original.items()}
        current, tests = classes(edges, len(starts))
        for e, q in current.items():
            assert e not in scale or q <= scale[e]
            if scale.get(e) != q:
                stats['promoted' if e in scale else 'appeared'] += 1
                scale[e] = q
                draw(e)
        rows = []
        for q, blocks in tests.items():
            if q <= k:
                continue
            for s, cuts in blocks:
                ids = [e for e in current if scale[e] == q and edges[e] & s == edges[e]]
                for x, c in cuts:
                    crossing = [e for e in ids if x & edges[e] not in (0, edges[e])]
                    rows.append((crossing, c, q))
        for _ in range(500):
            fail = next(((a, c, q) for a, c, q in rows
                         if 4 * abs(sum(sample[e]-1 for e in a)) > c), None)
            if fail is None:
                break
            a, c, q = fail
            stats['repair'] += 1
            stats['charge'] += c // q
            assert len(a)*k/q <= 2*k*(c//q)
            for e in a:
                assert (e, tag[e]) not in spent
                spent.add((e, tag[e]))
                draw(e)
        else:
            raise AssertionError("stress instance failed to stabilize")
        for x in submasks((1 << len(starts))-2):
            a = [e for e in current if edges[e] & x not in (0, edges[e])]
            assert 4 * abs(sum(sample[e]-1 for e in a)) <= 3 * len(a)
            stats['cuts'] += 1
        if step % 3 == 0 and len(starts) < 7:
            # Choose a new breakpoint after looking at the current sampled edges.
            def score(x):
                return sum(sample[e] for e in current if original[e][0] < x <= original[e][1])
            starts.append(max(set(range(16))-set(starts), key=score))
            starts.sort()
        else:
            e = max(current, key=sample.get)
            del original[e]
            del sample[e]
    stats['tokens'] = len(spent)
    return stats


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    results = sum((run(seed) for seed in range(32)), Counter())
    assert results['repair'] and results['promoted'] and results['tokens']
    print('adaptive split/delete traces', 32, sorted(results.items()))
