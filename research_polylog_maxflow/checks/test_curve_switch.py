"""Shared selectors, interleaved gaps, and exact sparse-certificate moments."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from random import Random
from curve_bridge import draw,lift
from curve_grid import cube
from curve_signal import truth
from curve_switch import public_graph,compile_tables,combine,packed,key,paths


def resolve(public,bits):
    return [(2,ids,[d[b] for d in dest]) for (ids,dest),b in zip(public,bits)]


def check_all():
    rng = Random(612)
    total = successes = 0
    for k in range(2,6):
        for sites in (set(),{0},set(range(1,k,2)),set(range(k))):
            n = 5
            pairs = [(v,rng.randrange(n)) for v in range(n) for _ in range(2*k)]
            P,actual = public_graph(n,pairs,k,sites,rng)
            left,right,cost = compile_tables(P)
            m = k//2
            b = len(sites)
            a = len([v for v in sites if v<m])
            assert cost[:2]==(n<<(m+a),n<<(k-m+b-a))
            assert all(len(L)<=2*n*(1<<(b-a)) for L in left.values())
            assert all(len(R)<=2*n*(1<<a) for R in right.values())
            offered = selected = 0
            for mask in product(range(2),repeat=b):
                bits = [0]*k
                for i,x in zip(sorted(sites),mask):
                    bits[i] = x
                L,R = key(P[:m],bits[:m]),key(P[m:],bits[m:])
                found = combine(left.get(L,()),right.get(R,()))
                # Compare only after the public search has finished.
                controls = set(truth(resolve(P,bits)))
                assert set(found)<=controls
                taken = {e for word in found for e in word}
                assert len(taken)==k*len(found)
                assert all(taken.intersection(path) for path in controls)
                offered += len(controls)
                selected += len(found)
                total += 1
                successes += bool(found)
            assert cost[2:]==(offered,selected)
    print('all selector settings',total,successes)


@lru_cache(None)
def shapes(k):
    if k==1:
        return ((1,None,None),)
    return tuple((k,u,v) for a in range(1,k) for u in shapes(a) for v in shapes(k-a))


def cut(root,x):
    offset = kept = 0
    node = root
    outside = []
    while kept+node[0]>2*x:
        n,u,v = node
        small,large = sorted(((offset,u),(offset+u[0],v)),key=lambda p:p[1][0])
        if small[1][0]>=x:
            outside.append((large[0],large[1][0]))
            offset,node = small
        else:
            kept += small[1][0]
            offset,node = large
            if kept>=x:
                outside.append((offset,node[0]))
                break
    blocks = [None]*root[0]
    for i,(j,length) in enumerate(outside):
        for s in range(j,j+length):
            assert blocks[s] is None
            blocks[s] = i
    s = blocks.count(None)
    assert x<=s<=2*x
    r = len(outside)
    assert 1<=r and x*(1<<(r-1))<=root[0]
    g = sum(x is None and blocks[j-1] is not None for j,x in enumerate(blocks))
    assert 1<=g<=r
    return s,r,g


def trees():
    total = many = 0
    for k in range(3,12):
        for tree in shapes(k):
            for x in range(1,(k-1)//2+1):
                s,r,g = cut(tree,x)
                total += 1
                many += g>1
                assert s<=k
    assert many
    print('tree cuts',total,'separated gaps',many)


def thinning():
    rng = Random(13)
    samples = 0
    for r in (1,2,3):
        universe = list(product(range(r),range(2)))
        for _ in range(6):
            mass = Counter()
            for setting in range(16):
                for row in range(2):
                    if rng.randrange(4):
                        mass[tuple((i,rng.randrange(2)) for i in range(r))] += F(1,16)
            m = sum(mass.values())
            at = {y:sum(v for path,v in mass.items() if y in path) for y in universe}
            assert sum(at.values())==r*m
            for rho in (F(1,2),F(1,3)):
                mean = square = prob = 0
                for indicators in product(range(2),repeat=len(universe)):
                    kept = set(y for y,z in zip(universe,indicators) if z)
                    weight = rho**len(kept)*(1-rho)**(len(universe)-len(kept))
                    z = sum(v for path,v in mass.items() if kept.issuperset(path))/rho**r
                    mean += weight*z
                    square += weight*z*z
                    prob += weight*(z>0)
                assert mean==m and m*m<=prob*square
                assert square<=m*m+sum(x*x for x in at.values())/rho**r
                samples += 1
    print('weighted sample moments',samples)


def correlated():
    # Conditional masses after a selector-dependent matching, including a
    # single public outside relation shared across all settings.
    rng = Random(5)
    n,k = 8,6
    pairs = [(x,rng.randrange(n)) for x in range(n) for _ in range(2*k)]
    P,_ = public_graph(n,pairs,k,set(range(1,k)),rng)
    left,right,cost = compile_tables(P)
    rows = []
    for bits in product(range(2),repeat=k-1):
        selected = combine(left.get(bits[:2],()),right.get(bits[2:],()))
        for seq in selected:
            # Layer zero is the exposed table. Deduplicate by endpoints.
            pos = tuple(pairs[e][0] for e in seq)
            rows.append((pos[:2],pos))
    tested = 0
    for i in range(1,k):
        for j in range(i+1,k):
            mult = Counter((x,y) for x,y,u,p in paths(P[i:j]))
            # Directly bound each pair of positions by the number of
            # compatible public words, without imposing asymptotic cutoffs.
            joint = Counter((t,pos[i],pos[j]) for t,pos in rows)
            assert all(v<=2*mult[x,y]*(1<<(k-1-j+i)) for (t,x,y),v in joint.items())
            for threshold in (2,5,12):
                for t in {t for t,p in rows}:
                    X = Counter(p[i] for z,p in rows if z==t)
                    Y = Counter(p[j] for z,p in rows if z==t)
                    hits = sum(z==t and X[p[i]]>threshold and Y[p[j]]>threshold for z,p in rows)
                    limit = 2*max(mult.values())*(1<<(k-1-j+i))
                    assert hits<=limit*((2**k)//threshold)**2
                    tested += 1
    assert tested
    print('joint heavy positions',tested,'selected rows',len(rows))


def closure():
    # For a fixed small exterior table, compare the exact distribution of
    # the number of enabled tails to exhaustive independent public endpoints.
    n = 3
    after = [{0},{0,1},{0}]
    inverse = [{u for u,S in enumerate(after) if v in S} for v in range(n)]
    assert sum(map(len,inverse))==sum(map(len,after))<=2*n
    total = Counter()
    for values in product(range(n),repeat=n*4):
        count = sum(any(y in inverse[v] for y in values[4*v:4*v+4]) for v in range(n))
        total[count] += 1
    dist = [1]
    for z in inverse:
        no = (n-len(z))**4
        yes = n**4-no
        dist = [a*no+b*yes for a,b in zip(dist+[0],[0]+dist)]
    assert dist==[total[i] for i in range(n+1)]
    print('single-layer incoming test',dist)


def run(l,k,sites):
    rng = Random(810+l+k)
    if l:
        nv,E = cube(l,100+l)
        n = 2*len(E)
        pairs,walks = draw(nv,E,96*n,12,rng)
    else:
        n = 1024
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*(n+1).bit_length()**2)]
    public,actual = public_graph(n,pairs,k,sites,rng)
    tables = compile_tables(public)
    cycles,cost = packed(public,actual,tables,pairs)
    seen = set()
    for C in cycles:
        assert len({pairs[e][0] for e,s in C})==len(C)<=k
        for i,(e,s) in enumerate(C):
            assert s==1 and pairs[C[i-1][0]][1]==pairs[e][0] and e not in seen
            seen.add(e)
    assert len(seen)==cost[-1]*k>0
    if l:
        lift(E,walks,cycles)
    print('grid' if l else 'iid',n,k,len(sites),cost,'used',len(seen))


if __name__=='__main__':
    check_all()
    trees()
    thinning()
    correlated()
    closure()
    for l in (3,4,5):
        run(l,5,{0,2,4})
    for sites in (set(),{0,6},{1,3,5,8}):
        run(0,10,sites)
