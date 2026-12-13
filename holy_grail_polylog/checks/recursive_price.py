"""Finite, certified attempts. A budget failure is always inconclusive.
Source and sink must be 0,n-1. The caller supplies a fresh random stream.
"""
from collections import Counter
from price_repair import repair
from tight_tree import verify_transport


class Retry(Exception):
    pass


def run(n,arcs,rng,K,tries=1,stats=None,*,radius=False,multi=0,sp=False):
    assert n>=2 and K>0 and tries>0
    if stats is None:
        stats = Counter()
    if not arcs:
        return 0,[],{0}
    a = len(arcs)
    q = a+1
    U = sum(w for u,v,w in arcs)
    g = list(arcs)+[(n-1,0,U)]
    bits = 1280*K
    R = 1<<bits
    for _ in range(tries):
        stats['attempts']+=1
        cost = [1+rng.getrandbits(bits) for _ in g]
        cost[-1]-=2*q*R
        y = [-cost[-1]]+[0]*(n-1)
        calls = 0

        def child(nodes,edges):
            nonlocal calls
            calls+=1
            assert calls<=3*K+1
            if 128*K*len(edges)>5*q:
                stats['oversize']+=1
                raise Retry
            assert sum(w for u,v,w in edges)<=6*U
            stats['child']+=1
            result = run(nodes,edges,rng,K,tries,stats,radius=radius,multi=multi,sp=sp)
            if result is None:
                raise Retry
            return result

        try:
            sol,log = repair(n,g,cost,1,y,1,child,batch=True,hard='series',limit=K,radius=radius,multi=multi,sp=sp)
        except Retry:
            continue
        if sol is None:
            stats['timeout']+=1
            continue
        stats['jumps']+=len(log)-1
        stats['max'] = max(stats['max'],len(log)-1)
        pairs = [z for f in sol for z in (f,0)]
        ans = verify_transport(n,arcs,0,n-1,pairs)
        if ans is not None:
            return ans
        stats['rejected']+=1
    return None
