"""M129. One padded dense block: lazy samples, signed trim and a new subblock."""
from collections import Counter
from itertools import combinations
from random import Random
from two_way import TwoWay


class Table:
    def __init__(self, vertices, edges, rng, stats):
        self.rng, self.stats = rng, stats
        self.edges = edges.copy()
        self.live = set(edges)
        self.rows = {u: set() for u in vertices}
        for i, pair in edges.items():
            for u in pair:
                self.rows[u].add(i)
        self.sample = set()
        self.forced = self.repairs = 0
        self.draw(edges)
        self.stabilize()

    def draw(self, items):
        for i in sorted(items):
            if self.rng.randrange(2) == 0:
                self.stats['born'] += 1
                self.sample.add(i)

    def refresh(self, u, kind):
        self.stats[kind] += 1
        self.forced += kind != 'repair'
        self.repairs += kind == 'repair'
        self.sample -= self.rows[u]
        for i in self.rows[u]-self.live:
            for v in self.edges[i]:
                self.rows[v].remove(i)
        self.draw(self.rows[u])

    def stabilize(self):
        while True:
            u = next((v for v, r in self.rows.items() if len(r-self.live) >= 32), None)
            if u is not None:
                self.refresh(u, 'flush')
                continue
            u = next((v for v, r in self.rows.items() if abs(2*len(r & self.sample)-len(r)) > 64), None)
            if u is None:
                break
            assert self.repairs < self.forced
            self.refresh(u, 'repair')
        assert all(len(r-self.live) < 32 and len(r) <= 256 for r in self.rows.values())
        self.stats['ghost_time'] += len(self.sample-self.live)


def check(edges, real, tables, exact, stats):
    approx = Counter({i: 1 for i in exact})
    seen = set(exact)
    for tab in tables:
        assert seen.isdisjoint(tab.live)
        seen |= tab.live
        for i in tab.sample:
            approx[i] += 2
    assert seen == real
    by_pair = Counter()
    for i in real:
        by_pair[edges[i]] += 1
    by_sample = Counter()
    for i, w in approx.items():
        by_sample[edges[i]] += w
    pairs = [(1 << u, 1 << v, w, by_sample[u, v]) for (u, v), w in by_pair.items()]
    assert not (by_sample.keys()-by_pair.keys())
    for mask in range(1, 1 << 15):
        x = y = 0
        for u, v, a, b in pairs:
            if bool(u & mask) != bool(v & mask):
                x += a
                y += b
        assert x <= 2*y <= 3*x
        stats['cuts'] += 1


def run(heights=False):
    if not __debug__:
        raise RuntimeError('Assertions required')
    edges = list(combinations(range(16), 2))*16
    # Original padded expansion 128/512 = 1/4. Small diagnostic height.
    if heights:
        from height_prune import Heights
        edges = [e for i,e in enumerate(edges) if i<8*120 or not (e[0]<2<=e[1])]
        # For s<=8 and j marked vertices on the smaller side, the
        # width is 16*s*(16-s)-8*(j*(14-s+j)+(2-j)*(s-j)).
        assert min((16*s*(16-s)-8*(j*(14-s+j)+(2-j)*(s-j)))//s
                   for s in range(1,9) for j in range(min(2,s)+1))==112
        P = Heights([512]*16,edges,19,c=38)
    else:
        P = TwoWay([512]*16, edges, 16, 128, height=16)
    rng = Random(129)
    stats = Counter()
    pool = Table(P.live, dict(enumerate(edges)), rng, stats)
    real = set(range(len(edges)))
    check(edges, real, [pool], set(), stats)
    order = [i for i, (u, v) in enumerate(edges) if u < 2 <= v]
    Random(5).shuffle(order)
    for i in order:
        real.remove(i)
        pool.live.remove(i)
        parts = P.erase(i)
        P.audit()
        if parts:
            assert len(parts) == 1
            S, internal, cross = parts[0]
            assert S == {0, 1} and len(internal) == 16 and cross
            pool.live -= internal | cross
            for u in sorted(S):
                pool.refresh(u, 'retire')
            pool.stabilize()
            assert pool.live == P.arcs
            # The induced two-vertex part has expansion 16/512.
            # Retain its old vertex IDs and padding. The boundary is direct.
            child = Table(S, {e: edges[e] for e in internal}, rng, stats)
            check(edges, real, [pool, child], cross, stats)
            stats.update(internal=len(internal), cross=len(cross))
            break
        pool.stabilize()
        assert pool.live == P.arcs
    assert stats['cross'] and stats['ghost_time'] and stats['flush']
    print('one dense block', sorted(stats.items()), sorted(P.stats.items()))


if __name__ == '__main__':
    run()
