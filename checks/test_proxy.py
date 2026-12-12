from random import Random
from toprows import TopRows
from proxy import Proxy,run
from test_local import samples,spanning,leaves,Potential,adaptive,residual,mass


def validate(T,h):
    count = [0]*len(h)
    for r in T.rows:
        total = 0
        for w,e in sorted((h[e],e) for e in r.index):
            heavy = total+w>r.bound
            assert bool(r.heavy[r.index[e]])==heavy
            if heavy:
                count[e] += 1
            else:
                total += w
        assert total==r.rest
    assert count==T.count


def selection(rng):
    flips = 0
    for _ in range(100):
        n,a = samples(rng)
        h = [rng.randint(1,15) for e in a]
        C = spanning(n,a,h)
        T = TopRows(C,h)
        for _ in range(100):
            e = rng.randrange(len(a))
            h[e] = rng.randint(1,100)
            old = list(map(bool,T.count))
            delta = T.change(e,h[e])
            assert delta=={f for f,v in enumerate(old) if v!=bool(T.count[f])}
            assert len(delta)<=2*len(C.inc[e])
            validate(T,h)
            flips += len(delta)
    print('sorted-prefix checks, support flips',10000,flips)


def score(D,x):
    r = sum(a*b for a,b in zip(x,D.demand))
    w = s = true = sq = 0
    for e,(u,v,_) in enumerate(D.P.arcs):
        z,h = x[u]-x[v],D.h[e]
        r -= z*h
        true += abs(z)*h
        sq += abs(z)*h*h
        count = abs(z) if D.active[e] else sum(abs(x[j]-x[D.C.parent[j]]) for j,_ in D.C.inc[e])
        w += count*h
        s += count*h*h
    assert true<=w and sq<=s<=w*w
    return D.P.J*r-w,r,w,s


def dynamic(rng):
    flips = reads = 0
    for _ in range(24):
        n = rng.randint(3,6)
        a = [(i,i+1,128) for i in range(n-1)]
        a += [tuple(rng.sample(range(n),2))+(rng.randint(1,128),) for _ in range(6)]
        P = Potential(n,a,0,n-1,64,4)
        P.p = [rng.randint(-20,20)*P.T//128 for _ in range(n)]
        D = Proxy(P,leaves(n,a,None),key=lambda _:rng.random())
        N = len(D.vertices)
        ref = P.p.copy()
        for _ in range(32):
            validate(D.top,D.h)
            assert D.active==list(map(bool,D.top.count))
            labels = [None]*N
            D.root.expand(0,labels)
            best = D.root.table[0]
            assert score(D,labels)==best[:4]
            assert best[0]==max(score(D,[(k>>i)&1 for i in range(N)])[0] for k in range(1<<N))
            step = P.T//rng.choice([3,9,15,13000,1<<23,1<<29])
            ref = [x+step*y for x,y in zip(ref,labels)]
            D.apply(step)
            for e,(u,v,_) in enumerate(a):
                assert abs(P.value(e,ref[u]-ref[v])-D.h[e])*16*P.J<=D.h[e]
        D.finish()
        assert ref==P.p
        flips += D.flips
        reads += D.reads
    assert flips>0
    print('full-cut checks, support flips, rereads',24*32,flips,reads)


def stages(rng):
    flips = steps = 0
    for _ in range(30):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-10,10)*P.T//512 for _ in range(n)]
        D = Proxy(P,spanning(n,a,P.current()))
        assert run(D,True)
        flips += D.flips
        steps += P.moves
    print('prescribed starts, steps, flips',30,steps,flips)
    assert flips
    tr = []
    a = [(0,1,128),(1,2,128),(1,0,9),(2,0,29)]
    st,x = adaptive(3,a,0,2,64,builder=leaves,trace=tr,quotient='proxy',audit=True)
    assert st=='weak' and mass(residual(3,a,x,[64,0,-64]))<=32
    assert adaptive(3,a,0,2,64,builder=leaves,limit=1,quotient='proxy')[0]=='open'
    print('zero-start geometric phases',len(tr),sum(w.steps for w in tr))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    selection(Random(86))
    dynamic(Random(87))
    stages(Random(86))
