"""Exact scale cancellations. The test uses physical edges in place of virtual paths."""
from collections import Counter
from fractions import Fraction as F
from random import Random
from curve_cycle_chain import adjacency, add, length, shortest
from curve_broken_cycles import cycles, div, flow


def combine(*terms):
    y = Counter()
    for a,x in terms:
        for i,b in x.items():
            y[i] += a*b
    return Counter({i:b for i,b in y.items() if b})


def size(x):
    return sum(map(abs,x.values()))


def tensor(a,b):
    return {(u,v):x*y for u,x in a.items() for v,y in b.items()}


def run(g):
    adj = adjacency(g,g)
    vertices = sorted(adj)
    pairs = [(u,v) for u in vertices for v in vertices]
    path = {(u,v):shortest(adj,g,u,v) for u,v in pairs}
    d = {k:length(g,w) for k,w in path.items()}
    scales = [F(1,2)]
    while scales[-1]<=sum(l for a,b,l in g.values()):
        scales.append(scales[-1]*2)
    def push(p):
        x = Counter()
        for k,a in p.items():
            add(x,path[k],a)
        return x
    def distribution(u,r):
        if r==scales[0]:
            return {u:F(1)}
        if r==scales[-1]:
            return {vertices[0]:F(1)}
        # On small graphs take all radius-r balls, hence overlap <= n.
        raw = {}
        for c in vertices:
            if d[u,c]<=r:
                raw[c] = min([r]+[d[u,z] for z in vertices if d[c,z]>r])
        return {c:w/sum(raw.values()) for c,w in raw.items()}
    mu = [{u:distribution(u,r) for u in vertices} for r in scales]
    def horiz(j,i):
        a,b,l = g[i]
        r = scales[j]
        x,y = mu[j][a],mu[j][b]
        if r<l:
            Q = lambda v,w:push({(v,c):p for c,p in w.items()})
            return combine((1,{i:F(1)}),(-1,Q(a,x)),(1,Q(b,y)))
        z = combine((1,x),(-1,y))
        terms = {}
        for u in vertices:
            for v in vertices:
                if z[u]>0>z[v]:
                    w = min(z[u],-z[v])
                    terms[u,v] = w
                    z[u] -= w
                    z[v] += w
        assert not any(z.values())
        assert sum(terms.values())<=len(vertices)*l/r
        return push(terms)
    proj = {}
    canceled = charged = 0
    largest = 0
    for i,(u,v,l) in g.items():
        parts = []
        cost = F(0)
        for j,r in enumerate(scales[:-1]):
            a,b,c,e = mu[j][u],mu[j+1][u],mu[j][v],mu[j+1][v]
            diff = combine((1,tensor(a,b)),(-1,tensor(c,e)))
            assert size(diff)<=size(combine((1,a),(-1,c)))+size(combine((1,b),(-1,e)))
            assert size(diff)<=4*len(vertices)*min(1,l/r)
            if r>=l:
                canceled += size(diff)<2
                charged += 1
            w = combine((1,horiz(j,i)),(-1,horiz(j+1,i)),(-1,push(diff)))
            assert not any(div(g,w).values())
            local = sum(abs(z)*g[k][2] for k,z in w.items())
            assert local<=64*len(vertices)*min(l,r)
            cost += local
            parts.append((1,w))
        largest = max(largest,cost/l)
        proj[i] = combine(*parts)
    def project(x):
        return combine(*[(v,proj[i]) for i,v in x.items()])
    for i,y in proj.items():
        assert project(y)==y and not any(div(g,y).values())
    count = 0
    for w in cycles(g):
        x = flow(w)
        assert not any(combine((1,project(x)),(-1,x)).values())
        count += 1
    print('vertices',len(vertices),'edges',len(g),'scales',len(scales),'cycles',count,
          'partial/full vertical cancellations',canceled,'of',charged,
          'max physical cost ratio',round(float(largest),3))


if __name__=='__main__':
    rng = Random(2257)
    cube = [(i,i+j) for i in range(8) for j in (1,2,4) if not i&j]
    for edges,p in [(cube,1),(cube,9),(cube+[(1,0),(1,4)],21),
                    ([(i,j) for i in range(6) for j in range(i)],12)]:
        run({k:(i,j,1<<rng.randrange(p)) for k,(i,j) in enumerate(edges,1)})
    print('rational balances, vertical product differences, projection and cycle identities passed')
