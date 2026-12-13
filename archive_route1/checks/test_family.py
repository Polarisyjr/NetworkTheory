from random import Random
from itertools import product
from cut_sweep import leaves,spanning
from family import exact_quality,from_partitions


def check(n,a,levels):
    w = [u for _,_,u in a]
    C = from_partitions(n,a,levels)
    assert C.width<=2*(1+len(levels))
    cap = [0]*len(C.parent)
    for k,(x,y,u) in enumerate(a):
        rows = C.targets([(v==x)-(v==y) for v in range(n)])
        assert {j:z for j,z in enumerate(rows) if z}==dict(C.inc[k])
        for j,z in enumerate(rows):
            cap[j] += abs(z)*u
    q = exact_quality(n,a,w,C)
    best = 1
    for mask in product((0,1),repeat=n-1):
        fixed = mask+(0,)
        width = sum(u for x,y,u in a if fixed[x]!=fixed[y])
        scores = []
        for internal in product((0,1),repeat=len(C.parent)-n):
            bits = fixed+internal
            scores.append(sum(cap[v] for v,p in enumerate(C.parent[:-1])
                              if bits[v]!=bits[p]))
        z = min(scores)
        if z and not width:
            assert q is None
            return
        if width:
            from fractions import Fraction
            best = max(best,Fraction(z,width))
    assert q==best


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(73)
    for _ in range(140):
        n = rng.randint(2,6)
        a = [(rng.randrange(n),rng.randrange(n),rng.randrange(1,11))
             for _ in range(rng.randrange(15))]
        x = [rng.randrange(4) for _ in range(n)]
        check(n,a,[x,[j//2 for j in x]])
        w = [u for _,_,u in a]
        C = spanning(n,a,w)
        assert exact_quality(n,a,w,C)<=C.quality
    a = [(0,1,1),(2,3,1)]
    assert exact_quality(4,a,[1,1],leaves(4,a,None)) is None
    try:
        from_partitions(3,[],[[1,1,2],[1,2,2]])
    except ValueError:
        pass
    else:
        raise AssertionError('crossing family')
    print('OK: 140 exact tree quality comparisons, disconnected and crossing tests')
