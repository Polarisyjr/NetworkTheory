from fractions import Fraction
from itertools import combinations
from random import Random
from unit_prune import Prune


def ratio(V,E,d):
    V = list(V)
    if len(V)<2:
        return Fraction(1)
    ans = Fraction(1)
    total = sum(d[u] for u in V)
    for mask in range(1,1<<(len(V)-1)):
        X = {v for i,v in enumerate(V) if mask>>i&1}
        c = sum((u in X)!=(v in X) for u,v in E)
        vol = sum(d[u] for u in X)
        ans = min(ans,Fraction(c,min(vol,total-vol)))
    return ans


def run(rng):
    count = trims = pushes = 0
    for _ in range(85):
        n = rng.randrange(3,10)
        E = [(i,i+1) for i in range(n-1)] + [rng.sample(range(n),2) for _ in range(n)]
        d = [rng.randint(0,2)+sum(i in e for e in E) for i in range(n)]
        phi = ratio(range(n),E,d)
        b = -(-4//phi)
        p = Prune(d,E,b)
        while p.arcs:
            trims += len(p.delete(rng.choice(sorted(p.arcs))))
            p.audit()
            assert 8*ratio(p.live,[E[i] for i in p.arcs],d)>=3*phi
            count += 1
        pushes += p.pushes
    print('small graph deletions, pruned vertices, unit pushes',count,trims,pushes)
    E = list(combinations(range(128),2))
    p = Prune([128]*128,E,8)
    for i in range(160):
        if not p.arcs:
            break
        p.delete(min(p.arcs))
        if i%20==0:
            p.audit()
    p.audit()
    assert p.long and p.removed and p.pushes
    print('dense test, deleted, removed degree, saturated long exits',p.deleted,p.removed,p.long)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run(Random(99))
