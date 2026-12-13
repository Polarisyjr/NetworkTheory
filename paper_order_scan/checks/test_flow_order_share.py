"""Explicit row-by-row checks, ray domination and exact prices on optimal levels."""
from fractions import Fraction as Q
from random import Random

from flow_order_cost import dual2
from flow_order_share import row_prices,share,family_prices
from deficit import div


def explicit(d,cols,g,free):
    score = 0
    lam = []
    for j,need in enumerate(d):
        active = []
        events = {Q(0)}
        for i,(l,r,u,w) in enumerate(cols):
            if l<=j<r:
                if i in free:
                    need -= u
                else:
                    k = sum(g[l:r])
                    active.append((u,w,k))
                    events.update((Q(w,k),Q(w+u,k)))
        load = t = 0
        if need>0:
            for nxt in sorted(events):
                mass = sum(min(c,max(0,k*nxt-w)) for c,w,k in active)
                if mass>=need:
                    t += (nxt-t)*(need-load)/(mass-load)
                    break
                load,t = mass,nxt
            else:
                return j,None,None
        lam.append(g[j]*t)
        for u,w,k in active:
            x = min(u,max(0,k*t-w))
            score += Q(g[j],k)*x*(x+2*w)
    return None,lam,score


def check_intervals():
    rng = Random(8812)
    bad = 0
    for _ in range(650):
        h = rng.randrange(1,17)
        cols = [(*sorted(rng.sample(range(h+1),2)),rng.randrange(20),rng.randrange(17))
                for i in range(rng.randrange(4*h+1))]
        g = [rng.randrange(1,9) for i in range(h)]
        free = {i for i in range(len(cols)) if rng.randrange(6)==0}
        d = [rng.randint(-2,sum(u for l,r,u,w in cols if l<=j<r)+rng.randrange(2))
             for j in range(h)]
        ans = row_prices(d,cols,g,free)
        assert ans==explicit(d,cols,g,free)
        bad += ans[0] is not None
    print('explicit interval comparisons total refuted',650,bad)


def check_graphs():
    rng = Random(85331)
    for _ in range(400):
        n = rng.randint(2,23)
        e = [(*rng.sample(range(n),2),rng.randint(1,50)) for i in range(4*n)]
        a = [rng.randint(-30,70) for i in e]
        p = [rng.randrange(-30,30) for i in range(n)]
        opt = [rng.randrange(-60,60) for i in range(n)]
        _,f = dual2(e,[0]*n,a,opt)
        b = div(n,e,f)
        best,_ = dual2(e,b,a,opt)
        base,_ = dual2(e,b,a,p)
        for k in range(3):
            guess = ([x-y for x,y in zip(opt,p)] if not k
                     else [rng.randrange(8) for i in range(n)])
            levels = sorted(set(guess),reverse=True)
            g = [x-y for x,y in zip(levels,levels[1:])]
            cut,q,lb = share(n,e,b,a,p,[-x for x in guess],g,k==2)
            assert cut is None
            val,_ = dual2(e,b,a,[x+y for x,y in zip(p,q)])
            assert 0<=lb<=val-base<=best-base
            if not k:
                assert lb==best-base
            if k==1:
                for step in (Q(1,4),1,4,16):
                    ray,_ = dual2(e,b,a,[x+step*y for x,y in zip(p,guess)])
                    assert ray-base<=lb
    print('mixed graphs exact-optimum random-ray skip',400,400,400)


def check_crossing():
    rng = Random(44532)
    strict = 0
    for _ in range(180):
        n = rng.randint(3,13)
        edges = [(*rng.sample(range(n),2),rng.randint(1,16)) for i in range(3*n)]
        a = [rng.randint(-8,24) for i in edges]
        p = [rng.randint(-9,9) for i in range(n)]
        b = div(n,edges,[rng.randint(0,u) for v,w,u in edges])
        base,y = dual2(edges,b,a,p)
        cuts = [{v for v in range(n) if rng.randrange(2)} for j in range(11)]
        cuts += [set(range(n))-c for c in cuts]
        dy = div(n,edges,y)
        d = [sum(b[v]-dy[v] for v in c) for c in cuts]
        cols = []
        for (v,w,u),f,x in zip(edges,y,a):
            offset = abs(x+p[v]-p[w]-f)
            for tail,head,cap in ((v,w,u-f),(w,v,f)):
                spans = []
                for j,c in enumerate(cuts):
                    if tail in c and head not in c:
                        if spans and spans[-1][1]==j:
                            spans[-1] = spans[-1][0],j+1
                        else:
                            spans.append((j,j+1))
                cols.append((spans,cap,offset))
        g = [rng.randint(1,7) for c in cuts]
        bad,lam,lb = family_prices(d,cols,g)
        assert bad is None
        def cover2(prices):
            value = 2*sum(y*r for y,r in zip(prices,d))
            for spans,u,w in cols:
                t = sum(sum(prices[l:r]) for l,r in spans)
                value -= max(0,t-w)**2-max(0,t-w-u)**2
            return value
        q = [sum(t for t,c in zip(lam,cuts) if v in c) for v in range(n)]
        val,_ = dual2(edges,b,a,[x+y for x,y in zip(p,q)])
        assert max(0,cover2(g))<=lb<=cover2(lam)<=val-base
        strict += cover2(lam)<val-base
    print('crossing cut families total strict cancellation',180,strict)


if __name__=='__main__':
    check_intervals()
    check_graphs()
    check_crossing()
