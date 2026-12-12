"""Overlapping exchanges, approximate child flows and exact outer rounding."""
from collections import Counter
from random import Random
from cut_batches import batch,solve_batched
from cut_factors import Factor,merge,leaf,forget
from test_cut_factors import cuts
from test_price_repair import small


def half(n,edges,s,t):
    assert (s,t)==(0,1)
    def solve_to(cap):
        relabel = lambda a: n-1 if a==t else a-1 if a>1 else 0
        g = [(relabel(a),relabel(b),c) for a,b,c in edges]+[(n-1,n,cap)]
        value,x,S = small(n+1,g)
        return value,x[:-1],None
    F = solve_to(sum(c for u,v,c in edges))[0]
    return solve_to((F+1)//2)


def bottleneck(p,capacity,oracle,rho):
    # All p^2 exchanges can individually claim the entire common capacity.
    s,t,a,b = 0,1,2,3
    ports = tuple(range(4,4+2*p))
    edges = [(a,b,capacity)]
    for i in range(p):
        edges.extend(((ports[i],a,capacity),(b,ports[p+i],capacity)))
    f = Factor(ports,[0]*(1<<len(ports)),None)
    for i,e in enumerate(edges):
        f = merge(f,leaf(i,e))
    pieces = [forget(forget(f,a),b)]
    for i in range(p):
        for e in ((s,ports[i],capacity*p),(ports[p+i],t,capacity*p)):
            pieces.append(leaf(len(edges),e))
            edges.append(e)
    info = {}
    F,x,S = batch(4+2*p,edges,s,t,pieces,info,oracle,rho)
    assert x[0]==F==capacity
    if rho==1:
        assert info['scale']==1<<(p*p-1).bit_length()
    return info['scale'],info['calls'],info['rounded']


def run():
    from cut_batches import ordinary
    print('load scale, calls, fractional steps',
          [bottleneck(p,29,oracle,rho) for oracle,rho in ((ordinary,1),(half,2))
           for p in (2,3,4)])
    rng = Random(307)
    stats = Counter()
    for n in range(2,10):
        for i in range(60):
            edges = [(rng.randrange(n),rng.randrange(n),rng.getrandbits(5))
                     for _ in range(3*n)]
            s,t = rng.sample(range(n),2)
            extra = rng.sample(range(len(edges)),3)
            info = {}
            opts = {} if i%2 else dict(oracle=half,rho=2)
            ans = solve_batched(n,edges,s,t,extra=extra,width=i%5,stats=info,**opts)
            assert ans[0]==cuts(n,edges,s,t)
            stats['cuts'] += 1
            stats['scaled'] += int(info['scale']>1)
            stats['fractional'] += int(info['rounded']>0)
            stats['max_calls'] = max(stats['max_calls'],info['calls'])
    for n in (128,512,2048):
        edges = [(i,i+1,1<<100) for i in range(n-1)]
        k = 8
        extra = list(range(len(edges),len(edges)+k))
        edges += [(i,n-1-i,(1<<90)+i) for i in range(1,k+1)]
        info = {}
        F,x,S = solve_batched(n,edges,order=range(n),extra=extra,width=1,stats=info)
        assert F==1<<100 and info['vertices']<=4*k+4
        assert info['largest']<=12*(5*k+4)
        stats['largest_child'] = max(stats['largest_child'],info['largest'])
        stats['band'] += 1
    print('cut batches',sorted(stats.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
