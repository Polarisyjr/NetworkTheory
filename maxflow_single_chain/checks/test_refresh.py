"""M119. Deliberately tiny parameters, explicit independent draws and full scans."""
from collections import defaultdict
from itertools import combinations
from random import Random


def trial(seed, bound, steps):
    rng = Random(seed)
    n, copies, inv = 6, 60, 4
    edges = [(i, j) for i, j in combinations(range(n), 2) for _ in range(copies)]
    live = set(range(len(edges)))
    rows = [{e for e in live if i in edges[e]} for i in range(n)]
    last = [0] * n
    history = defaultdict(dict)
    sample = set()
    used = set()
    time = repairs = checks = 0
    worst = 0

    def draw(items):
        for e in sorted(items):
            i, j = edges[e]
            assert time == max(last[i], last[j])
            take = rng.randrange(inv) == 0
            history[i, j][time] = history[i, j].get(time, 0) + inv * take - 1
            if take:
                sample.add(e)
            else:
                sample.discard(e)

    def refresh(v):
        nonlocal time
        time += 1
        last[v] = time
        draw(rows[v])

    def degree(v):
        return inv * len(rows[v] & sample) - len(rows[v])

    def check():
        nonlocal checks, worst
        errors = list(map(degree, range(n)))
        assert max(map(abs, errors)) <= bound
        for size in range(1, n // 2 + 1):
            for x in combinations(range(n), size):
                # Compute the cut directly, and reconstruct internal errors
                # using only the last times of vertices on this side.
                cross = set()
                for v in x:
                    cross ^= rows[v]
                err = inv * len(cross & sample) - len(cross)
                internal = sum(history[i, j].get(max(last[i], last[j]), 0)
                               for i, j in combinations(x, 2))
                assert err == sum(errors[v] for v in x) - 2 * internal
                worst = max(worst, abs(err) / max(1, len(cross)))
                checks += 1

    draw(live)
    for t in range(steps + 1):
        while True:
            v = max(range(n), key=lambda i: abs(degree(i)))
            if abs(degree(v)) <= bound:
                break
            for e in rows[v]:
                tag = e, max(last[i] for i in edges[e])
                assert tag not in used
                used.add(tag)
            refresh(v)
            repairs += 1
            assert repairs < 10000
        check()
        if t < steps:
            pool = sample & rows[n-1] or sample or live
            e = rng.choice(sorted(pool))
            i, j = edges[e]
            live.remove(e)
            rows[i].remove(e)
            rows[j].remove(e)
            sample.discard(e)
            refresh(i)  # deliberately never force the targeted last vertex
    return repairs, checks, len(used), worst


def stale():
    # Without endpoint refreshes, deleting the exposed sample destroys this cut.
    rng = Random(119)
    live = set(range(900))
    sample = {e for e in sorted(live) if rng.randrange(4) == 0}
    for e in sorted(sample):
        live.remove(e)
        sample.remove(e)
    assert not sample and live
    return len(live)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('unrefreshed parallel cut, true and sampled', stale(), 0)
    for bound in (48, 96):
        results = [trial(i, bound, 240) for i in range(8)]
        repairs, checks, tags, worst = zip(*results)
        assert sum(repairs) and sum(tags)
        print('degree bound, repairs, cuts, distinct witness tokens, max relative error',
              bound, sum(repairs), sum(checks), sum(tags), round(max(worst), 4))
