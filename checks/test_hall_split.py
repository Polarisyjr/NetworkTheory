"""Exhaustive Hall cuts, independent flow cuts, and controlled merge families."""
from random import Random
from hall_split import (assign,defects,hall,levels,partition,profile,protect,solve,
                        source_order,unrestricted)
from test_cut_factors import cuts


def subsets(n):
    for mask in range(1<<n):
        yield {i for i in range(n) if mask>>i&1}


def usage(a,b,g,x):
    rows,cols = [0]*len(a),[0]*len(b)
    assert len(x)==len(g)
    for (i,j,c),z in zip(g,x):
        assert 0<=z<=c and type(z) is int
        rows[i] += z
        cols[j] += z
    assert all(u<=v for u,v in zip(rows,a))
    assert all(u<=v for u,v in zip(cols,b))
    return rows,cols


def rectangular(rng):
    changes = layers = 0
    for it in range(1200):
        n,m = rng.randint(1,8),rng.randint(2,7)
        g = [(rng.randrange(n),rng.randrange(m),rng.randrange(7))
             for _ in range(rng.randrange(40))]
        a = [min(rng.randrange(13),sum(c for u,v,c in g if u==i)) for i in range(n)]
        b = [rng.randrange(11) for j in range(m)]
        order = rng.sample(range(m),m)
        k = rng.randrange(1,m)
        H = profile(a,b,g,order)
        assert H==[hall(a,b,g,set(order[:j])) for j in range(m+1)]
        D = -min(hall(a,b,g,S) for S in subsets(m))
        ds = []
        for j,(p,q,e,_) in enumerate(partition(a,b,g,order,k)):
            cols = order[k:] if j else order[:k]
            base = set(order[:k]) if j else set()
            ds.append(-min(hall(p,q,e,Y) for Y in subsets(len(q))))
            for Y in subsets(len(q)):
                S = base|{cols[i] for i in Y}
                assert hall(p,q,e,Y)==hall(a,b,g,S)-(H[k] if j else 0)
        dl,dr = ds
        assert max(dl,dr-H[k])<=D<=dl+dr
        F,x = assign(a,b,g,probe=it%3,order=order,adaptive=it%2,
                     refund=it%5!=1,anchor=it%3!=2,broad=it%7!=1)
        assert F==sum(x)==sum(a)-D
        _,before = usage(a,b,g,x)
        changes += protect(a,b,g,x)
        assert usage(a,b,g,x)[1]==before
        assert hall(a,b,g,{j for j,d in enumerate(levels(a,b,g,x)) if d<=n+m})==-D
        _,y = unrestricted(a,b,g,[0]*len(g))
        _,cols = usage(a,b,g,y)
        dist = levels(a,b,g,y)
        for w in sorted(set(dist)-{n+m+1}):
            S = {j for j,d in enumerate(dist) if d<=w}
            if any(cols[j]<b[j] for j in S):
                break
            assert 0<=sum(a)-sum(y)+hall(a,b,g,S)<=sum(b[j] for j in S if dist[j]==w)
            layers += 1
    print('rectangles, displaced units, full BFS prefixes',1200,changes,layers)


def directed(rng):
    gain = broad = phases = joins = 0
    for i in range(2000):
        n = rng.randint(2,9)
        s,t = rng.sample(range(n),2)
        g = [(rng.randrange(n),rng.randrange(n),rng.randrange(10))
             for _ in range(rng.randrange(6*n))]
        if i%50==0:
            g = [(u,v,c<<100) for u,v,c in g]
        d = {}
        F,_,_ = solve(n,g,s,t,stats=d,probe=i%3,adaptive=i%2,broad=i%5!=0,
                      order=rng.sample(range(n),n))
        assert F==cuts(n,g,s,t)
        assert d['repairs']+d['broad_gain']<=d['gain']<=d['unfilled']<=d['defect']
        gain += d['gain']
        broad += d['broad_gain']
        phases += d['repairs']
        joins += d['joins']
    print('directed cuts, joins, gain, broad gain, repair phases',2000,joins,gain,broad,phases)


def lanes(k,r=3,q=1):
    g=[]
    n=1
    for j in range(k):
        v=n
        n+=1
        g.append((v,0,q))
        for _ in range(r):
            p=[-1,*range(n,n+3*k+j),v]
            n+=len(p)-2
            g.extend((u,w,q) for u,w in zip(p,p[1:]))
    return n+1,[(n if u<0 else u,w,c) for u,w,c in g]


def hidden(k,swap=0):
    g=[]
    n=1
    for j in range(k):
        x,y,v,w=range(n,n+4)
        n+=4
        g.extend([(-1,x,1),(-1,y,1),(v,0,1),(w,0,1)])
        for i in range(3):
            a=x if i==2 or i==((swap>>j)&1) else y
            p=[a,*range(n,n+3*k+2*j),w if i==2 else v]
            n+=len(p)-2
            g.extend((u,w,1) for u,w in zip(p,p[1:]))
    p=[-1,*range(n,n+3*k-2),0]
    n+=len(p)-2
    g.extend((u,w,1) for u,w in zip(p,p[1:]))
    return n+1,[(n if u<0 else u,w,c) for u,w,c in g]


def twins(rng):
    for k in (3,8,32):
        s,t = 4*k,4*k+1
        g = [(s,i,1) for i in range(2*k)]+[(i+2*k,t,1) for i in range(2*k)]
        for i in range(2*k):
            for j in range(4):
                g.append((i,2*k+(i-i%2+j)%(2*k),1))
        for _ in range(200):
            order = rng.sample(range(t+1),t+1)
            assert sum(defects(t+1,g,s,t,order))>=k+1
        order = [s,*range(4*k),t]
        assert sum(defects(t+1,g,s,t,order))==k+1
        assert solve(t+1,g,s,t)[0]==2*k
    print('twin pairs, orders checked', [3,8,32],603)


def examples():
    for k in [4,8,12]:
        n,g = lanes(k)
        old,new = {},{}
        assert solve(n,g,n-1,0,stats=old,refund=False,broad=False)[0]==k
        order = source_order(n,g,n-1,0)
        assert solve(n,g,n-1,0,stats=new,order=order,adaptive=False,broad=False)[0]==k
        assert old['peak']>=k-1 and new['defect']==new['repairs']==0
        print('three lanes, peak before, after, scans before, after',
              k,old['peak'],new['peak'],old['scan'],new['scan'])
        for broad in (False,True):
            counts = []
            for swap in (0,(1<<k)-1):
                n,g = hidden(k,swap)
                log = []
                F,_,_ = solve(n,g,n-1,0,broad=broad,trace=lambda *r:log.append(r))
                assert F==2*k+1 and log[-1][2]*2==n
                counts.append(log[-1][-1])
            assert sum(counts)==(0 if broad else k)
            print('hidden choices, broad, root repairs',k,broad,counts)


if __name__=='__main__':
    rng = Random(65619)
    rectangular(rng)
    directed(rng)
    examples()
    twins(rng)
