"""Sparse factor verification in exact integer arithmetic, unit proxy scales."""
from random import Random


def circulation(n,edges):
    adj = [[] for _ in range(n)]
    for i,(u,v,_) in enumerate(edges):
        adj[u].append((i,v,1))
        adj[v].append((i,u,-1))
    parent = {}
    order = []
    for r in range(n):
        if r in parent:
            continue
        parent[r] = None
        todo = [r]
        for u in todo:
            for i,v,b in adj[u]:
                if v not in parent:
                    parent[v] = (i,u,-b)
                    order.append(v)
                    todo.append(v)
    tree = {parent[v][0] for v in order}

    def generate(rng,bits):
        y = [0]*len(edges)
        div = [0]*n
        for i,(u,v,_) in enumerate(edges):
            if i not in tree:
                y[i] = rng.getrandbits(bits)
                div[u] += y[i]
                div[v] -= y[i]
        for v in reversed(order):
            i,u,b = parent[v]
            y[i] = -b*div[v]
            div[u] += div[v]
        return y
    return generate


def legal(n,edges,records,rng,bits):
    y = circulation(n,edges)(rng,bits)
    for cut,col,weights in records:
        assert col and weights
        if cut:
            if sum(y[i]*v for i,v in col.items()):
                return False
        else:
            net = {}
            for i,v in col.items():
                x,z,_ = edges[i]
                net[x] = net.get(x,0)+v
                net[z] = net.get(z,0)-v
            if any(net.values()):
                return False
    return True


def apply(records,x,kind='sum',transpose=False,absolute=False):
    y = [0]*len(x)
    for cut,col,weights in records:
        if kind!='sum' and kind!=cut:
            continue
        a,b = (weights,col) if transpose else (col,weights)
        m = sum((abs(w) if absolute else w)*x[i] for i,w in b.items())
        if m:
            for j,v in a.items():
                y[j] += (abs(v) if absolute else v)*m
    return y


def probe(m,op,accept,fail,rng,reps):
    # Probe ||op|| <= accept versus >= fail. Works for symmetric or skew.
    assert 0<accept<fail
    steps = 1
    x,y = fail,accept
    while x*x<=4*m*y*y:
        steps += 1
        x *= fail
        y *= accept
    for _ in range(reps):
        v = [1 if rng.getrandbits(1) else -1 for i in range(m)]
        power = 1
        for j in range(steps):
            v = op(v)
            power *= accept
            if sum(t*t for t in v)>m*power*power:
                return False
    return True


def verify(n,edges,records,L,mu,D0=1,seed=4,reps=16):
    # L upper bounds ||G+G^T||. mu lower bounds H+H^T.
    # Integer data. L >= 2*mu, D0 >= 1.
    m = len(edges)
    rng = Random(seed)
    assert 2*mu<=L and mu>=1 and D0>=1
    if not legal(n,edges,records,rng,80):
        return 'linear'
    def pair(v,kind='sum',absolute=False,sgn=1):
        a = apply(records,v,kind,absolute=absolute)
        b = apply(records,v,kind,True,absolute)
        return [u+sgn*w for u,w in zip(a,b)]
    power = [1]*m
    for j in range(1,m.bit_length()+2):
        power = pair(power,absolute=True)
        if sum(v*v for v in power)>m*L**(2*j):
            return 'mass'
    for kind in (0,1):
        def skew(v):
            return [x*(32*D0**4) for x in pair(v,kind,sgn=-1)]
        if not probe(m,skew,mu,2*mu,rng,reps):
            return 'skew'
    def gap(v):
        return [4*L*x-t for x,t in zip(v,pair(v))]
    if not probe(m,gap,4*L-2*mu,4*L-mu,rng,reps):
        return 'coverage'
    return 'pass'
