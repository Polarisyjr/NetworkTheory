"""Reconstruct the exchange along every fundamental cycle without dual LP calls."""
from collections import Counter
from random import Random
from deficit import mass, div
from tight_tree import prepare, tree_flow, from_slack
from test_tight_tree import slow


def path(tree,n,c,u,v):
    adj = [[] for _ in range(n)]
    for i in tree:
        a,b,_ = c[i]
        adj[a].append((b,i,1))
        adj[b].append((a,i,-1))
    pred = {v:None}
    todo = [v]
    for a in todo:
        for b,i,s in adj[a]:
            if b not in pred:
                pred[b] = a,i,s
                todo.append(b)
    while u!=v:
        u,i,s = pred[u]
        yield i,s


def price_labels(tree,n,c,base):
    adj = [[] for _ in range(n)]
    for j in tree:
        u,v,_ = c[j]
        adj[u].append((v,-base[j]))
        adj[v].append((u,base[j]))
    z = {0:0}
    order = [0]
    for u in order:
        for v,inc in adj[u]:
            if v not in z:
                order.append(v)
                z[v] = z[u]+inc
            assert z[v]==z[u]+inc
    assert len(z)==n
    assert all(z[u]-z[v]<=base[j] for j,(u,v,_) in enumerate(c))
    return z


def original_cut(n,arcs,c,base,tight,g,b,stat):
    z = price_labels(tight,len(b),c,base)
    U = sum(w for _,_,w in arcs)
    F = g[2*len(arcs)]
    x = g[:2*len(arcs):2]
    price = sum(z[i]*v for i,v in enumerate(b))
    assert price==sum(u*v for u,v in zip(g,base))==4*U-F
    assert not any(g[2*(len(arcs)+1):])
    assert div(n,arcs,x)==[F]+[0]*(n-2)+[-F]
    if z[n-1]>=z[0]:
        assert F==U
        side = {0}
        stat['full'] += 1
    else:
        side = {i for i in range(n) if z[i]>=z[0]}
        stat['level'] += 1
    assert 0 in side and n-1 not in side
    for (u,v,w),a in zip(arcs,x):
        assert 0<=a<=w
        if u in side and v not in side:
            assert a==w
        if v in side and u not in side:
            assert a==0
    assert F==sum(w for u,v,w in arcs if u in side and v not in side)


def trial(n,arcs,rng,stat):
    b,d,c = prepare(n,arcs,0,n-1,rng)
    N,m = len(b),len(c)
    D = mass(d)
    old = 1+8*m*(N-1)*D
    R = 8*(1 << (m-1).bit_length())
    A = 1+R*(N-1)*D
    base = [w//old for _,_,w in c]
    c = [(u,v,A*base[i]+rng.randint(1,R)) for i,(u,v,_) in enumerate(c)]
    y = slow(d,c)
    tight = [i for i,(u,v,w) in enumerate(c) if w==y[u]-y[v]]
    if len(tight)!=N-1:
        stat['multiple'] += 1
        return
    f = tree_flow(d,c,tight)
    assert f is not None and all(1<=f[i]<=D for i in tight)
    g = tree_flow(b,c,tight)
    assert g is not None and div(N,c,g)==b
    assert D>=N-1 and N*R<A and (m+1)*R<A
    original_cut(n,arcs,c,base,tight,g,b,stat)
    assert all(abs(f[i]-N*g[i])<N for i in tight)
    S = 1 << max(m,max(w for _,_,w in c),D).bit_length()
    T = S**48
    z = [v*T+rng.randrange(-100,101) for v in y]
    sl = [w*T-z[u]+z[v] for u,v,w in c]
    debt = sum(abs(sl[e]) for e in tight)
    assert 8*debt<=T
    for i,(u,v,_) in enumerate(c):
        if i in tight:
            continue
        change = [(i,1)]+list(path(tight,N,c,u,v))
        nxt = f.copy()
        for j,s in change:
            nxt[j] += s
        assert min(nxt)>=0 and div(N,c,nxt)==d
        real = sum(c[j][2]*s for j,s in change)
        raw = sum(sl[j]*s for j,s in change)
        prior = sum(base[j]*s for j,s in change)
        assert real>=1 and raw==T*real and abs(real-A*prior)<=N*R and prior>=0
        assert abs(raw-sl[i])<=debt and 8*sl[i]>=7*T
        stat['exchanges'] += 1
    ans = from_slack(n,arcs,0,n-1,b,c,z,T)
    opt = min(sum(w for u,v,w in arcs if mask>>u&1 and not mask>>v&1)
              for mask in range(1,1<<(n-1),2))
    assert ans and ans[0]==opt
    stat['unique'] += 1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(247)
    s = Counter()
    for _ in range(320):
        n = rng.randrange(2,8)
        arcs = [(rng.randrange(n),rng.randrange(n),rng.randrange(6))
                for _ in range(rng.randrange(1,18))]
        trial(n,arcs,rng,s)
    assert s['unique']>280 and s['exchanges']>0
    assert s['full'] and s['level'] and s['full']+s['level']==s['unique']
    print('unit gap',sorted(s.items()))
