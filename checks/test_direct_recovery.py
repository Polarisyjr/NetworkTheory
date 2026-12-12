"""Controlled direct dual gaps, tiny exact primal and rank checks."""
from itertools import product
from collections import Counter
from random import Random
from coarse_recovery import direct
from deficit import div


def oracle(n,edges,cost,L):
    # Enumerate original flows. The value determines the return flow.
    best = None
    for x in product(*(range(w+1) for _,_,w in edges[:-1])):
        b = div(n,edges[:-1],x)
        if b[0]<0 or any(b[1:-1]):
            continue
        f = x+(b[0],)
        val = sum(z*w for z,w in zip(f,cost))
        if best is None or val<best:
            best,sol = val,f
    y = [0]*n
    for _ in range(n):
        for (u,v,w),z,b in zip(edges,sol,cost):
            if z<w:
                y[u] = min(y[u],y[v]+b)
            if z>0:
                y[v] = min(y[v],y[u]-b)
    # Normalize to a fixed terminal difference. Perturb only interior points.
    B = -cost[-1]
    y = [min(B,max(0,z-y[-1])) for z in y]
    y[0] = B
    T = sum(w for u,v,w in edges)+1
    y = [T*z for z in y]
    if n>2:
        y[1] = min(T*B,y[1]+L)
    lower = sum(w*min(0,T*b-y[u]+y[v]) for (u,v,w),b in zip(edges,cost))
    assert 0<=best*T-lower<=L*T
    return y,T


def run():
    rng = Random(289)
    stats = Counter()

    def child(n,a):
        stats['child'] += 1
        res = direct(n,a,rng,oracle,child)
        assert res
        return res

    for n in range(2,7):
        for _ in range(90):
            a = [(rng.randrange(n),rng.randrange(n),rng.randrange(3))
                 for j in range(rng.randrange(max(1,n//2),8))]
            ans = direct(n,a,rng,oracle,child)
            opt = min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                      for i in range(1,1<<(n-1),2))
            assert ans and ans[0]==opt
            stats['checked'] += 1
            stats['positive'] += opt>0

    class One:
        def randint(self,lo,hi):
            return lo

    def tied(n,edges,cost,L):
        # Three parallel edges, capacity-one bottleneck. All padding
        # has zero capacity and strict negative reduced cost.
        B = -cost[-1]
        y = [B,B-1,0,0]
        assert len(y)==n
        return y,1

    a = [(0,1,4)]*3+[(1,3,1)]+[(0,2,0)]*80
    ans = direct(4,a,One(),tied,child)
    assert ans and ans[0]==1 and stats['child']==1
    assert direct(4,a[:4],One(),tied,child) is None
    print('direct',sorted(stats.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
