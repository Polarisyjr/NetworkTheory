"""M130. Whole-copy relabel, pending deleted samples and then a real split."""
from collections import Counter
from itertools import combinations
from random import Random
from anchors import Prefix, Group
from test_cohorts import Table
from two_way import TwoWay


def run():
    stats = Counter()
    # Physical points 0,16,17 start in the same component. Only the latter
    # two carry ports. The first split moves the intact copy to root 16.
    p = Prefix(18, stats)
    roots = set(range(16))
    p.sync({0:(0,16),1:(16,17)}, roots, install=True)
    base = list(combinations(range(16),2))*16
    rows = {e:(16+e%2 if a == 0 else a, b, 1) for e,(a,b) in enumerate(base)}
    g = Group(p, list(rows), rows, 256)
    assert len(g.blocks) == 16
    assert all(g.live[e] == base[e] for e in rows)
    A = Table(roots, g.live, Random(130), stats)
    P = TwoWay([512]*16, base, 16, 128, height=16)
    direct = set()
    real = set(rows)

    def erase(e):
        if e in direct:
            return
        A.live.remove(e)
        parts = P.erase(e)
        P.audit()
        for S, internal, cross in parts:
            assert S == {0} and not internal
            A.live -= cross
            direct.update(cross)
            for x in S:
                A.refresh(x, 'retire')
        A.stabilize()
        assert A.live == P.arcs

    def graph():
        def x(v):
            return p.root(g.anchor(v))
        E,H = Counter(),Counter()
        for e in real:
            a,b,_ = rows[e]
            E[tuple(sorted((p.root(a),p.root(b))))] += 1
        for e in direct:
            a,b,_ = rows[e]
            H[tuple(sorted((p.root(a),p.root(b))))] += 1
        for e in A.sample:
            a,b = base[e]
            H[tuple(sorted((x(a),x(b))))] += 2
        return E,H

    def audit():
        E,H = graph()
        pair = [(1<<a,1<<b,E[a,b],H[a,b]) for a,b in E.keys()|H.keys()]
        for mask in range(1,1<<17):
            u = v = 0
            for i,j,w,z in pair:
                if bool(i&mask) != bool(j&mask):
                    u += w
                    v += z
            assert u <= 2*v <= 3*u, (mask,u,v)
            stats['cuts'] += 1

    exposed = sorted(e for e in A.sample if 0 in base[e])[:7]
    for e in exposed:
        real.remove(e)
        erase(e)
    assert set(exposed) <= A.sample
    saved = A.sample.copy()
    roots.add(16)
    moved = p.sync({1:(16,17)}, roots, audit=g.cut_audit)
    assert (g,0) in moved and not g.marked
    assert p.root(g.anchor(0)) == 16
    assert A.sample == saved
    stats['moved_including_pending'] = sum(0 in base[e] for e in saved)
    audit()
    roots.add(17)
    assert (g,0) in p.sync({}, roots, audit=g.cut_audit)
    assert g.marked == {0}
    # Omitting copy eviction would give a zero price to a positive cut.
    E,H = graph()
    isolated = 33-g.anchor(0)
    bad = sum(w for uv,w in E.items() if isolated in uv)
    assert bad and not any(isolated in uv for uv in H)
    g.retire(0)
    for e in sorted(real):
        if 0 in base[e]:
            erase(e)
            direct.add(e)
    assert all(0 not in base[e] for e in A.sample)
    assert A.live | direct == real and A.live.isdisjoint(direct)
    audit()
    print('stale width, true width, direct after eviction', 0,bad,len(direct))
    print('physical split', sorted(stats.items()), sorted(P.stats.items()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
