"""Check the two-adapter construction on actual edges, including use after deletion."""
from collections import defaultdict
from random import Random
from curve_grid import cube
from curve_router import Router
from curve_overlay import build,trial,plan,simplify


def check(n,E,table,h):
    ports = [x for u,v,_ in E for x in (u,v)]
    a = (len(ports)-1).bit_length()
    N = 1<<a
    w,cuts = plan(a,h)
    assert len(table)==2*N
    def vertex(x):
        return ports[x%len(ports)]
    def traverse(v,path):
        for f,sign in path:
            x,y,_ = E[f]
            if sign==-1:
                x,y = y,x
            assert v==x
            v = y
        return v
    owners = defaultdict(set)
    for e,path in enumerate(table):
        assert len(path)<=12*((w<<h)+1)
        assert traverse(vertex(e//2),path)==vertex(e%N)
        for f,_ in path:
            owners[f].add(e)
    chi = max(map(len,owners.values()))
    R = Router(a)
    targets = list(range(N))
    mix = 1
    for s in range(N):
        t = targets.pop(mix%len(targets))
        raw = R.request(s,t)
        assert raw is not None
        route = [f for e in raw for f in table[e]]
        assert traverse(vertex(s),route)==vertex(t)
        mix = sum(f for f,_ in route)
    R = Router(a)
    deleted = min(owners,key=lambda f:len(owners[f]))
    for e in owners[deleted]:
        R.ban(e)
    accepted = 0
    for s in range(N):
        raw = R.request(s,N-1-s)
        if raw is not None:
            accepted += 1
            assert all(f!=deleted for e in raw for f,_ in table[e])
    assert N-accepted<=8*a*len(owners[deleted])
    return chi,max(map(len,table)),len(owners[deleted]),accepted


def grid(L,h):
    n,E = cube(L,L+123)
    table,hist = build(n,E,12,h,128,Random(L))
    if L==5 and h==4:
        assert hist[39][1]==11
    assert None not in table
    print('grid',2*len(E),h,len(hist),max(r[2] for r in hist),check(n,E,table,h),check(n,E,simplify(E,table),h))


def iid():
    n = 12
    rng = Random(31)
    arcs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*(n+1).bit_length()**2)]
    E = [(u,v,1) for u,v in arcs[n:] if u!=v]
    h = 2
    table,hist = build(n,E,12,h,128,rng)
    assert None not in table
    print('iid',n,len(arcs),len(E),len(hist),check(n,E,table,h),check(n,E,simplify(E,table),h))
    R = Router((2*len(E)-1).bit_length())
    table = simplify(E,table)
    labels = {x:i for i,x in enumerate(x for u,v,_ in E for x in (u,v))}
    used = set()
    cycles = 0
    for t,s in arcs[:n]:
        if s==t or labels[s] in R.used[0] or labels[t] in R.used[1]:
            continue
        raw = R.request(labels[s],labels[t])
        v = s
        stack = [v]
        path = []
        for e in raw:
            for f,sign in table[e]:
                x,y,_ = E[f]
                if sign==-1:
                    x,y = y,x
                assert v==x
                v = y
                if v in stack:
                    while stack[-1]!=v:
                        stack.pop()
                        path.pop()
                else:
                    stack.append(v)
                    path.append(f)
        assert v==t and len(stack)==len(set(stack))
        if used.isdisjoint(path):
            used.update(path)
            cycles += 1
    assert cycles
    print('disjoint cycles, original coverage',cycles,cycles+len(used))


def bounds():
    for a in (1024,4096,2**16,2**32,2**64):
        for C in (1,2,3):
            h = C*(a.bit_length()-1)
            w,cuts = plan(a,h)
            assert (h+1)*w-(cuts[-1]-(h-1)*w)==a+1
            assert cuts[-1]+2*(w-(cuts[-1]-(h-1)*w))==a+1
    rng = Random(705)
    a,h = 7,3
    N = 1<<a
    w,_ = plan(a,h)
    pairs = [(rng.randrange(N),rng.randrange(N)) for _ in range(2*N*(w<<h))]
    kept,z = trial(a,h,pairs,limit=1)
    assert kept and z['overlap']==1
    assert trial(a,h,pairs,cap=0)[1]['overflow']
    print('tight cap',len(kept),z['found'],'overflow checked')


if __name__=='__main__':
    grid(3,3)
    grid(4,2)
    grid(5,4)
    iid()
    bounds()
