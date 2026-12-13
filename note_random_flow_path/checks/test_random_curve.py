"""Small exact instances. Audit the circulation and KKT equations per piece."""
from random import Random
from random_curve import exact,Q,div
from test_cut_factors import cuts
from curve_grid import cube


def audit():
    def inspect(h,c,rows,lo,hi,x,d,hit):
        if not lo:
            inspect.weights = [Q(1,u*u) for _,_,u in h]
            inspect.load = [Q(1,2*u) for _,_,u in h]
        W,b = inspect.weights,inspect.load
        n = max(max(u,v) for u,v,w in h)+1
        assert not any(div(n,h,x)) and not any(div(n,h,d))
        assert lo<hi
        for t in (lo,hi):
            # The gradient on the whole affine piece must be a cut vector.
            adj = [[] for _ in range(n)]
            for i,(u,v,cap) in enumerate(h):
                z = x[i]+(t-lo)*d[i]
                assert 0<z<cap
                cost = W[i]*z-b[i]+t*c[i]
                adj[u].append((v,cost))
                adj[v].append((u,-cost))
            p = {}
            for root in range(n):
                if root in p:
                    continue
                p[root] = Q(0)
                q = [root]
                for u in q:
                    for v,w in adj[u]:
                        if v not in p:
                            p[v] = p[u]+w
                            q.append(v)
                        assert p[v]==p[u]+w
        if hit is not None:
            value = x[hit]+(hi-lo)*d[hit]
            jump, = [w for r,w in rows[hit] if r==value]
            if d[hit]<0:
                jump = -jump
            W[hit] += jump
            b[hit] += jump*value
    return inspect


if __name__=='__main__':
    rng = Random(47301)
    total = back = 0
    for i in range(28):
        n = rng.randint(2,5)
        g = [(*rng.sample(range(n),2),rng.randint(1,8)) for _ in range(rng.randint(1,7))]
        if i%2==0:
            g += [(0,n-1,1)]
        opt = cuts(n,g,0,n-1)
        d = {}
        ans = exact(n,g,0,n-1,rng,stats=d,visit=audit())
        assert ans[0]==opt
        total += d['events']
        back += d['recross']
    print('exact cut checks, events, recross',28,total,back)
    n,g = cube(2,125,False)
    d = {}
    ans = exact(n,g,0,1,rng,stats=d,visit=audit())
    assert ans[0]==cuts(n,g,0,1)
    print('unit cube vertices, arcs, value, events',n,len(g),ans[0],d['events'])
