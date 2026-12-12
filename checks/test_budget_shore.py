"""Threshold sweep vs exhaustive closed sets, quotient cuts and integral recovery."""
from fractions import Fraction
from random import Random
from collections import Counter
from test_cut_factors import cuts
from deficit import div
from test_shore import outlet
from budget_shore import solve,thresholds,components,reduce_to_budget
from shore import solve as old


def brute(n,g,s,t,limit):
    # Build the test independently. Aggregate parallel arcs, then enumerate
    # every subset. The optimizer uses rational arithmetic, not the tree.
    c = [[0]*n for _ in range(n)]
    for u,v,z in g:
        c[u][v] += z
    d = [n]*n
    d[t] = 0
    for _ in range(n):
        for u,v,z in g:
            d[u] = min(d[u],d[v]+1)
    p = [{v:z for v,z in enumerate(row) if z and d[v]+1==d[u]}
         for u,row in enumerate(c)]
    H = [sum(row.values()) for row in p]
    widths = [min(H[u],sum(row[u] for row in c)) for u in range(n)]
    Q = 1<<(2*len(g)).bit_length()
    level,_,_ = thresholds(n,g,s,t,limit)
    checks = 0
    viable = set()
    for b in range(limit+1):
        expected = {t}
        for mask in range(1<<n):
            S = {v for v in range(n) if mask>>v&1}
            if s in S or t not in S or any(d[u]==n or not p[u].keys()<=S for u in S):
                continue
            checks += 1
            for v in S-{t}:
                ext = sum(c[u][v] for u in range(n) if u not in S)
                load = min(b,ext)
                amount = b-load
                items = [(Fraction((p[u][v]*Q*widths[u])//H[u],Q*widths[u]),widths[u])
                         for u in S if v in p[u] and widths[u]]
                for share,h in sorted(items,reverse=True):
                    take = min(h,amount)
                    load += share*take
                    amount -= take
                if load>H[v]:
                    break
            else:
                expected.update(S)
        assert {u for u in range(n) if level[u]>=b}==expected
        # Rebuild all weak components at this budget from scratch.
        left = expected-{t}
        while left:
            K = {left.pop()}
            for _ in range(n):
                for u,v,z in g:
                    if u in K and v in left:
                        left.remove(v)
                        K.add(v)
                    elif v in K and u in left:
                        left.remove(u)
                        K.add(u)
            a = sum(z for u,v,z in g if u not in K and v in K)
            z = sum(z for u,v,z in g if u in K and v not in K)
            if min(limit,a,z)<=b and (len(K)>1 or z>=min(limit,a)):
                viable.add(frozenset(K))
    owner,chosen = components(n,g,t,limit,level)
    result = {frozenset(v for v in range(n) if owner[v]==u) for u in chosen}
    assert result=={r for r in viable if not any(r<w for w in viable)}
    h,e,o,q,_ = reduce_to_budget(n,g,s,t,limit)
    assert min(limit,cuts(n,g,s,t))==min(limit,cuts(h,e,o,q))
    return checks


def random_cases():
    rng = Random(320)
    total = Counter()
    for i in range(2000):
        n = rng.randint(2,8 if i<400 else 10)
        s,t = rng.sample(range(n),2)
        g = [(rng.randrange(n),rng.randrange(n),rng.randrange(8))
             for _ in range(rng.randrange(7*n))]
        if i<400:
            e = [(u,v,z) for u,v,z in g if u!=t and v!=s and u!=v and z]
            total['closed'] += brute(n,e,s,t,9)
        B = rng.randrange(16) if i%2 else None
        info = {}
        val,x,S = solve(n,g,s,t,rounds=2,post=i%3==0,stats=info,target=B)
        F = cuts(n,g,s,t)
        assert val==(F if B is None else min(B,F))
        if val<F:
            assert S is None
        for key in ('ports','rounded','components'):
            total[key] += info[key]
    return sorted(total.items())


def mixers(widths):
    g = []
    sx = sum(widths)+1
    g.append((0,2,sx))
    g.append((2,1,1))
    n=3
    for k in widths:
        a=range(n,n+2*k)
        b=range(n+2*k,n+3*k)
        n+=3*k
        g += [(u,v,1) for u in a for v in b]+[(v,u,1) for v in b for u in a]
        g += [(2,u,1) for u in a]+[(v,1,1) for v in b]
    return n,g


def guarded(k):
    n,g = outlet(k)
    w = 8*k
    n -= w*w
    # In outlet, the last arcs are Y-W, subdivided W-Z, Z-t.
    Y = g[-3*w*w-w][0]
    W,X,Z = Y+w,n,Y+2*w
    main = g[:-2*w*w-w]
    n += w
    for i in range(w):
        for j in range(w):
            main.extend([(W+i,Z+j,1),(X+i,Z+j,1)])
            main.extend([(W+i,n,1),(n,X+j,1)])
            n += 1
    main.extend((Z+i,1,1) for i in range(w))
    pairs,edges = [],[]
    for u,v,c in main:
        if u==0 or v==1:
            pairs.extend([(n,n+1,1),(n+1,n,1)])
            edges.extend([(u,n,1),(n+1,v,1)])
            n += 2
        else:
            edges.append((u,v,c))
    return n,pairs+edges


def many(widths,factor=1):
    n,g = mixers(widths)
    g = [(u,v,c*factor) for u,v,c in g]
    B = (sum(widths)+1)*factor
    a,b = {},{}
    assert old(n,g,0,1,stats=a)[0]==solve(n,g,0,1,stats=b,both=False)[0]==B
    assert not a['stages'] and b['ports']==len(widths)
    levels,_,_ = thresholds(n,g,0,1,B)
    assert levels[2]==factor
    assert levels[3:]==[k*factor for k in widths for _ in range(3*k)]
    return n,len(g),b['ports'],b['vertices'],b['edges'],b['rounded']


def separation(k):
    n,g = guarded(k)
    a,b = {},{}
    assert old(n,g,0,1,stats=a)[0]==solve(n,g,0,1,stats=b,both=False)[0]==8*k
    assert not a['stages'] and a['changed']>=k*(8*k)**2
    assert b['edges']<=len(g)-5*(8*k)**2
    return k,len(g),a['changed'],b['edges'],b['changed']


def regular(k,r):
    n = 2+2*k
    g = [(0,2+i,1) for i in range(k)]
    g.extend((2+i,2+k+(i+j)%k,1) for i in range(k) for j in range(r))
    g.extend((2+k+i,1,1) for i in range(k))
    st = {}
    assert solve(n,g,0,1,stats=st,both=False)[0]==k
    assert st['vertices']==2 and st['rounded']==1
    return k,r,len(g),st['vertices']


def fractional():
    # Q=32, each full width 3 has rounded gain 16/32. At budget 6
    # the test permits 1 at v=5. Three inputs of 2 actually send 33/32.
    g = [(0,i,3) for i in range(2,5)]+[(i,5,11) for i in range(2,5)]
    g += [(i,6,53) for i in range(2,5)]+[(5,1,1),(6,1,6)]
    st = {}
    h,e,s,t,lift = reduce_to_budget(7,g,0,1,6,st)
    assert h==2 and len(e)==3 and lift is not None
    f = lift([2]*3)
    assert st['clippings']==1 and div(7,g,f)==[6,-6,0,0,0,0,0]
    assert all(0<=z<=c for z,(_,_,c) in zip(f,g))
    return f[-2:]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('2000 cut checks, 400 exhaustive threshold and component checks',random_cases())
    print('mixers n, m, ports, reduced n, m, rounded',
          [many([2,3]),many(range(3,11)),many([3,5,7],(1<<119)+1)])
    print("clipping 33/32, integer outputs",fractional())
    print('regular width, degree, arcs, reduced vertices',[regular(k,r) for k,r in [(7,3),(41,5),(127,17)]])
    print('blocks, arcs, old changes, residual arcs, new changes',
          [separation(k) for k in (2,4,8)])
