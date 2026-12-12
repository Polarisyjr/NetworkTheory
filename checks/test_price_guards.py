"""Controlled prices for the two families that bound successive hub shifts."""
from price_repair import repair
from test_price_repair import small
from random import Random


def build(k,seed,width=1,cross=False):
    # One guard pair in each of k windows. This is not the random theorem's
    # sample size. Only the deterministic implication is being tested.
    rng = Random(seed)
    N = k
    Z = 4*N*width
    lanes = Z+width+3+2*int(cross)
    source,hub,remote = 0,N+1,N+2
    sink = remote+1+N*(2+lanes)
    R = (16*k)<<16
    h = R//(16*k)
    price,edges = [],[]

    def edge(u,v,w,c):
        assert 1<=c<=R
        edges.append((u,v,w))
        price.append(c)

    edge(source,hub,Z,R)
    edge(hub,remote,1,R//2)
    guards = []
    for i in range(N):
        v = i+1
        edge(hub,v,1,i*h+rng.randint(1,h))
        edge(v,sink,Z+2,rng.randint(1,h))
        u = remote+1+i*(lanes+2)
        w = u+1
        cut = i*h+rng.randint(1,h)
        edge(hub,u,width+1,cut)
        edge(w,sink,width,rng.randint(1,h))
        for j in range(lanes):
            a = u+2+j
            edge(u,a,1,rng.randint(1,h))
            edge(remote,a,1,rng.randint(1,R))
            edge(a,w,1,rng.randint(1,h))
        if cross:
            edge(w+lanes-1,w+lanes,1,rng.randint(1,h))
        guards.append((cut,u,w+lanes))
    total = sum(c for _,_,c in edges)
    edge(sink,source,total,R)
    price[-1]-=2*len(edges)*R
    return sink+1,edges,price,guards,hub,remote,Z,h


def test(k,seed):
    n,g,c,guards,hub,remote,Z,h = build(k,seed)
    stop = (k-2)*h
    y = [-c[-1]]+[0]*(n-1)
    trace = []

    def audit(p,x,b):
        H = p[hub]
        if trace and trace[-1]<stop:
            assert H-trace[-1]<=5*h
        trace.append(H)
        if H>=stop:
            return
        assert p[0]==p[remote]==p[-1]==0
        assert b[hub]>0 and b[-1]<0 and x[-1]==Z
        for threshold,first,last in guards:
            if H<threshold:
                assert not any(p[first:last+1])

    x,log = repair(n,g,c,1,y,1,small,batch=True,hard='series',audit=audit,
                   limit=(k-2+4)//5)
    assert x is None or x[-1]==2*k
    assert len(log)>=(k-2+4)//5
    new = []
    def record(p,x,b):
        new.append((p[hub],b[hub]))
    sol,waves = repair(n,g,c,1,y,1,small,batch=True,hard='series',audit=record,radius=True)
    assert sol[-1]==2*k and new[1][0]>=k*h and new[1][1]<Z
    return (len(g),len(log),max((v-u+h-1)//h for u,v in zip(trace,trace[1:]) if u<stop),
            new[1][0]//h,len(waves)-1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('guards q, budget, largest advance, radius first, radius jumps',
          [test(k,seed) for k in (4,8,16) for seed in (301,302)])
