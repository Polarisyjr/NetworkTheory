"""M197-200. Compare the incremental scan with all attained levels."""
from collections import Counter
from itertools import combinations, product
from scalar_partition import sweep


def check(values, edges, d, den, stats):
    # Holes in the active set model vertices removed in earlier rounds.
    z = {2*i+1:x for i, x in enumerate(values)}
    assert sum(values) == 0
    Z = sum(x*x for x in values)
    assert 128*den**2*sum((values[u]-values[v])**2 for u,v in edges) < d*Z
    assert max(Counter(i for e in edges for i in e).values(), default=0) <= d
    edges = [(2*u+1,2*v+1) for u,v in edges]
    choices = [{i:max(0,k*x)**2 for i,x in z.items()} for k in (1,-1)]
    w = max(choices,key=lambda a:sum(a.values()))
    U = sum(w.values())
    assert 2*U >= Z
    scale = 8*len(z)
    def clip(b):
        y = {i:max(0,scale*v-b) for i,v in w.items()}
        return sum(y.values()),sum(abs(y[i]-y[j]) for i,j in edges)
    lower = Z
    total,tv = clip(lower)
    assert 4*den*tv < d*U*scale
    good = []
    first_strict = None
    for a in sorted(set(w.values())):
        if a*scale < Z:
            continue
        S = {i for i,v in w.items() if v >= a}
        width = sum((u in S)!=(v in S) for u,v in edges)
        assert S and 9*len(S) <= 8*len(z)
        if width*den <= d*len(S):
            good.append(S)
            if a*scale == Z:
                stats['equal floor'] += 1
            elif first_strict is None:
                first_strict = S
        elif not good:
            stats['skipped bad'] += 1
        step = a*scale-lower
        new,cost = clip(a*scale)
        assert total == new+step*len(S) and tv == cost+step*width
        if first_strict is None:
            assert 2*den*cost < d*(2*new-U*scale)
        total,tv,lower = new,cost,a*scale
    result = sweep(z,Z,edges,d,den)
    assert first_strict and result == good[0] and first_strict <= result
    assert 2*sum(w[i] for i in result) >= U
    assert 4*sum(z[i]**2 for i in result) >= Z
    assert total == tv == 0
    stats['scans'] += 1
    stats['tie'] += int(len(set(w[i] for i in result)) < len(result))
    stats['negative'] += int(w is choices[1])


if __name__ == '__main__':
    stats = Counter()
    check((-3,-2,-1,1,5),[(1,2)],4096,4,stats)
    check((101,100,-51,-50,-50,-50),[(0,1)]*256,512,4,stats)
    # Low-energy pair across the first threshold. Two
    # positive coordinates straddle the floor and the larger cut fails.
    check((1000,240,220,-730,-730),[(1,2)]*256,512,8,stats)
    for x in product(range(-3,4),repeat=5):
        if sum(x) or not any(x):
            continue
        edges = list(combinations(range(len(x)),2))
        check(x,edges,1 << 18,8,stats)
    assert all(stats[key] for key in ('tie','equal floor','negative','skipped bad'))
    print(sorted(stats.items()))
