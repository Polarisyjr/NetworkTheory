"""Direct checks of adaptive routing, failures, congestion and lifts."""
from collections import Counter
from random import Random
from curve_grid import cube
from curve_bridge import draw
from curve_router import Router,embed,expand,close


def audit():
    rng = Random(1150)
    count = 0
    for a in range(1,6):
        R = Router(a)
        N = R.N
        for e in range(2*N):
            if rng.randrange(5)==0:
                R.ban(e)
            R.load[e] = rng.randrange(6)
            R.reprice(e)
        for v in (range(N),reversed(range(N))):
            for s in v:
                t = rng.randrange(N)
                for r in range(a+1):
                    for p in range(1<<r):
                        middle = range(p<<(a-r),(p+1)<<(a-r))
                        prices = [0,0]
                        hits = [0,0]
                        for w in middle:
                            for k,leg in enumerate((R.walk(s,w),R.walk(w,t))):
                                for e in leg:
                                    prices[k] += 1<<(16*a+R.load[e])
                                    hits[k] += int(e in R.blocked)
                        assert R.sums(R.price,s,t,r,p)==tuple(prices)
                        assert R.sums(R.hits,s,t,r,p)==tuple(hits)
                        count += 1
                if max(R.sums(R.hits,s,t))<=N//8:
                    w = R.select(s,t)
                    assert R.blocked.isdisjoint((*R.walk(s,w),*R.walk(w,t)))
                    assert 2*N*sum(R.sums(R.price,s,t,a,w))<=3*sum(R.sums(R.price,s,t))
    print('prefix sums versus all middle words',count)


def credit():
    a = 11
    R = Router(a)
    N = R.N
    rng = Random(92)
    exact = [0]*(2*N)
    for leg in (0,1):
        for v in rng.sample(range(N),80):
            R.advance(leg,v)
            for w in range(N):
                for e in (R.walk(w,v) if leg else R.walk(v,w)):
                    exact[e] += 1
            for e,x in enumerate(exact):
                assert 0<=64*a*(x-R.credit[e])<=2*a*N
                if x:
                    assert R.price[0][2*N+e]==1<<(16*a-16*R.credit[e]//N)
    assert exact!=R.credit
    print('rotating refresh, maximum missed credit in units of 1/N',
          max(x-y for x,y in zip(exact,R.credit)),N)


def online(n,edges,paths,grid=None,disjoint=False,failures=False):
    R = Router((n-1).bit_length())
    N = R.N
    owner = {}
    for e,part in enumerate(paths):
        v = (e//2)%n
        for f in part:
            assert f not in owner and edges[f][0]==v
            v = edges[f][1]
            owner[f] = e
        assert v==(e%N)%n
    sources = list(range(n))
    sinks = list(reversed(sources))
    rng = Random(195)
    rng.shuffle(sources)
    load = Counter()
    deleted = set()
    success = total = 0
    mix = 0
    for i,s in enumerate(sources):
        t = sinks.pop(mix%len(sinks))
        raw = R.request(s,t)
        if raw is None:
            continue
        success += 1
        path = expand(n,edges,paths,s,t,raw)
        mix = sum(path)
        assert len(raw)==2*R.a and len(path)<=10*R.a
        assert deleted.isdisjoint(path)
        net = Counter()
        seen = {s}
        v = s
        for f in path:
            assert edges[f][0]==v
            v = edges[f][1]
            assert v not in seen
            seen.add(v)
            if grid:
                ports,E,walks = grid
                for j,sign in walks[f]:
                    x,y,_ = E[j]
                    net[x] += sign
                    net[y] -= sign
        assert v==t
        if grid:
            ports = grid[0]
            net[ports[s]] -= 1
            net[ports[t]] += 1
            assert not any(net.values())
        load.update(path)
        total += len(path)
        if disjoint or (failures and i%32==0):
            for f in (path if disjoint else path[:1]):
                R.ban(owner[f])
                R.ban(owner[f])
                deleted.add(f)
    assert max(load.values())<=max(R.load)<=17*R.a+1
    assert n-success<=8*R.a*len(R.blocked)
    if disjoint:
        assert max(load.values())==1
        assert success*(1+16*R.a**2)>=n
    return success,len(R.blocked),max(load.values()),total


def test(L):
    if L:
        nv,E = cube(L,L+123)
        n = 2*len(E)
        rng = Random(11+n)
        edges,walks = draw(nv,E,2048*n,12,rng)
        grid = ([x for u,v,_ in E for x in (u,v)],E,walks)
        part,j,z = embed(n,edges,rng,(2,2 if L==3 else 3,48,96,2))
        if L!=4:
            assert part is None and z['steps']==4*n
            print('grid initial rollback cap',n,j,z['steps'])
            part,j,z = (embed(n,edges,Random(0),(2,2,36,96,3),2) if L==3
                        else embed(n,edges,Random(13),(2,4,48,96,2)))
    else:
        n = 256
        rng = Random(301)
        edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(1024*n)]
        grid = None
        part,j,z = embed(n,edges,rng,(2,4,32,96,2))
        assert part is None and z["minimum"]==1
        print("iid initial minimum",n,j,z["minimum"])
        part,j,z = embed(n,edges,rng,(2,4,48,96,2))
    assert part is not None,(j,z)
    print('grid' if L else 'iid',n,online(n,edges,part,grid),
          online(n,edges,part,grid,failures=True),online(n,edges,part,grid,disjoint=True))

    chords = [(rng.randrange(n),rng.randrange(n)) for _ in range(n)]
    cycles,eligible = close(n,edges,part,chords)
    used = set()
    edges.extend(chords)
    for C in cycles:
        assert used.isdisjoint(C)
        used.update(C)
        assert len({edges[f][0] for f in C})==len(C)
        assert all(edges[C[i-1]][1]==edges[f][0] for i,f in enumerate(C))
    assert 0<eligible<=len(cycles)*(1+16*(n-1).bit_length()**2)
    print('fresh chords, disjoint cycles, covered abstract edges',eligible,len(cycles),len(used))


if __name__=='__main__':
    for L in (3,4,5):
        test(L)
    audit()
    credit()
    test(0)
