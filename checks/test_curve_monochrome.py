"""Integer schedules, conditional uniformity, actual virtual walks and original rings."""
from collections import Counter
from fractions import Fraction
from itertools import product,permutations
from random import Random
from curve_monochrome import (schedule,quotas,parameters,project,walk_rows,
                              extract,split,request_step,collide,solve)


def plans():
    checks = 0
    for b in range(1,101):
        for h in range(1,b+1):
            fans = schedule(b,h)
            w = 1<<((b+h)//(h+1))
            g = 1
            for z in fans:
                g *= z
            assert g==1<<b and 2<=fans[-1]<=w*w
            a = b+8
            data = parameters(1<<a,b,h)
            t = quotas(*data[:4])
            assert all(t[j]*h>=2*t[j+1]*(h+1) for j in range(h-1))
            assert t[0]<=4*(1<<(h-1))*t[-1]
            checks += 1
    print('schedules and step budgets',checks)


def exact():
    # Two children of size 2. Requests use x=0 and x=1 in that order.
    class Order:
        def __init__(self):
            self.x = 1

        def randrange(self,n):
            self.x ^= 1
            return self.x

        def sample(self,l,k):
            return l[:k]

    raw = [(x,c) for c in range(2) for x in range(2) for _ in range(2)]
    hist = Counter()
    for bits in product(range(2),repeat=len(raw)):
        rows = [(x,2*c+b,(j+1,)) for j,((x,c),b) in enumerate(zip(raw,bits))]
        ans = request_step(rows,4,2,1,Order())
        hist[tuple((u,v) for u,v,p in ans)] += 1
    assert len(hist)==256 and set(hist.values())=={1}
    assert request_step(rows[:-1],4,2,1,Order()) is None
    # With only four rows, one per color collision is necessary. On success
    # the two midpoint labels are independent uniforms including equality.
    joint = Counter()
    for keys in product(range(4),repeat=4):
        rows = [(z//2,z%2,(j+1,)) for j,z in enumerate(keys)]
        ans = collide(rows,2,1,1,2,1,Order())
        if ans is not None:
            joint[tuple(rows[-w[0][2][0]-1][0] for w in ans)] += 1
    assert len(joint)==4 and set(joint.values())=={6}
    # More than one midpoint can be eligible. All size-two subsets are equiprobable.
    subsets = Counter()
    for perm in permutations(range(4)):
        rows = [(x,c*2,(i+1,)) for c in range(2) for i,x in enumerate(perm*2)]
        ans = collide(rows,4,2,1,4,1,Order())
        subsets[tuple(sorted(rows[-p[0]-1][0] for _,_,p in ans[0]))] += 1
    assert len(subsets)==6 and set(subsets.values())=={4}
    print('conditional suffixes, midpoint pairs and subsets',len(hist),sum(joint.values()),len(subsets))


def accounting():
    # Unequal child sizes and a terminal coloring crossing their boundaries.
    trials = 0
    for p in range(2,10):
        for cut in range(1,p):
            for s in range(1,p+1):
                cost = Fraction(0)
                final = Fraction(0)
                for x,y,z,t in product(range(p),repeat=4):
                    if y!=z:
                        continue
                    if (x<cut)==(t<cut):
                        cost += Fraction(1,cut if x<cut else p-cut)
                    if x%s==t%s:
                        final += Fraction(1,(p+s-1)//s)
                assert cost==p*p and final<=p*p
                trials += 1
    print('four-endpoint position estimates',trials)


def synthetic():
    rng = Random(33)
    g,s = 16,16
    n = g*s
    settings = ([2,2,4],6,13,1,4)
    t = quotas(*settings[:4])
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*t[0])]
    rows = [(x,y,(j,)) for j,(x,y) in enumerate(pairs,1)]
    output = project(rows,s,rng,settings)
    assert output is not None and len(output)==g
    used = set()
    levels = [Counter() for _ in range(9)]
    for c,group in enumerate(output):
        assert len(group)==s*settings[-1]
        for x,y,p in group:
            assert len(p)==8 and x//s==y//s==c
            levels[0][x] += 1
            for j,e in enumerate(p,1):
                assert abs(e) not in used
                used.add(abs(e))
                u,v = pairs[abs(e)-1][::1 if e>0 else -1]
                assert u==x
                x = v
                width = n if j%2 else n//2 if j%4 else n//4 if j%8 else s
                assert x//width==y//width
                levels[j][v] += 1
            assert x==y
    assert sum(len(p) for group in output for _,_,p in group)==len(used)
    parts = split(output,4)
    assert len(set(x for root,marks,paths in parts for x in marks))==4*len(parts)
    print('raw, selected leaf IDs, pieces',len(rows),len(used),len(parts))
    print('loads by position',[max(row.values()) for row in levels])


def walks():
    n = 128
    rng = Random(241)
    old = [(rng.randrange(n),rng.randrange(n)) for _ in range(4096)]
    terminals = list(range(64))
    settings = ([2],6,10,1,4)
    rows = walk_rows(n,old,terminals,60,18,rng)
    groups = project(rows,32,rng,settings)
    assert groups
    steps = 0
    for group in groups:
        for x,y,p in group:
            for e in p:
                u,v = old[abs(e)-1][::1 if e>0 else -1]
                assert x==u
                x = v
                steps += 1
            assert x==y
    parent,records,parts = extract(old,terminals,groups,4,rng,32,1000)
    for record in records:
        roots = set()
        for x in record:
            while parent[x] is not None:
                y,e,s = parent[x]
                assert old[e][::s]==(x,y)
                x = y
            roots.add(x)
        assert len(roots)==1 and len(record)>=2
    print('physical projected steps, pieces, kept',steps,parts,len(records))


def run():
    n = 2048
    rng = Random(n)
    edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*128)]
    half = len(edges)//2
    for settings,length,rate in [(([2,2],6,12,1,4),0,20),
                                 (([2,2],6,12,1,4),18,20)]:
        cycles,stats = solve(n,edges,half,4,Random(0),settings,length,rate,1024)
        assert bool(cycles)==bool(length)
        used = set()
        for c in cycles:
            assert len({e for e,s in c})==len(c) and sum(e>=half for e,s in c)==2
            for i,(e,s) in enumerate(c):
                x,y = edges[e][::s]
                f,t = c[i-1]
                assert s in (1,-1) and edges[f][::t][1]==x and x not in used
                used.add(x)
        print('end to end',length,stats,len(cycles),len(used))


if __name__=='__main__':
    plans()
    exact()
    accounting()
    synthetic()
    walks()
    run()
