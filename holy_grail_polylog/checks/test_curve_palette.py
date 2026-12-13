"""Check layered feedback encoding against full enumeration, including grid lifts."""
from itertools import product
from math import comb,prod
from random import Random
from curve_palette import schedule,public,encode,read,decode,isolate,layers
from curve_palette import peel,select_masks
from curve_bridge import draw,lift
from curve_grid import cube


def passes(pairs,path,colors):
    k = len(path)
    return all(row[pairs[path[(k*i)>>j]][0]]==colors[j,0][pairs[path[0]][0]]
               for (j,i),row in colors.items())


def run(L):
    if L:
        nv,E = cube(L,L+123)
        n = 2*len(E)
        rng = Random(n+17)
        pairs,walks = draw(nv,E,64*n,12,rng)
        D = [2]*((n-1).bit_length()-1)
    else:
        n = 4096
        rng = Random(n+17)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*(n+1).bit_length()**2)]
        D = [2,4]*4
    k = len(D)
    ids = layers(n,pairs,D)
    full,base = decode(k,pairs,ids,{})
    chosen = isolate(pairs,full)
    assert chosen
    vertices = [[pairs[e][0] for e in path] for path in chosen]
    masks,found = select_masks(pairs,ids,chosen)
    assert found
    print('masks',n,len(chosen),len(found),sum((comb(n,len(row))-1).bit_length() for row in masks))
    if L:
        lift(E,walks,[[(e,1) for e in path] for path in chosen])
    sets = [set(path) for path in chosen]
    assert all(len(ids[i])==n*D[i] for i in range(k))
    assert all(all(a.isdisjoint(b) for b in sets[:i]) for i,a in enumerate(sets))
    for w in ([2] if L else [2,3,4,5]):
        deltas = schedule(n,k,w)
        buckets = max(1,len(chosen)//48)
        width = (len(chosen)+buckets-1)//buckets+32
        source = public(n,deltas,buckets,width,rng)
        packet = encode(k,deltas,vertices,source,buckets,width)
        colors = read(deltas,source,buckets,width,packet)
        paths,sizes = decode(k,pairs,ids,colors)
        assert set(chosen)<=set(paths)
        assert sorted(paths)==sorted(p for p in full if passes(pairs,p,colors))
        for p in paths:
            assert all(pairs[p[i-1]][1]==pairs[e][0] for i,e in enumerate(p))
        cost = sum(((1<<j)-1)*d for j,d in enumerate(deltas))
        print('grid' if L else 'iid',n,w,len(full),len(chosen),len(paths),
              max(base.values()),max(sizes.values()),cost,buckets*width*cost)
    try:
        decode(k,pairs,ids,colors,0)
        assert False
    except OverflowError:
        pass


def conditional():
    # The one planted path has no detours inside the interval.
    # Enumerate independent colors subject to its equalities at both scales.
    pairs = [(x,y) for x,y in [(0,0),(0,1),(1,1)]]
    paths = []
    for path in product(range(3),repeat=4):
        if all(pairs[i][1]==pairs[j][0] for i,j in zip(path,path[1:])):
            paths.append(tuple(pairs[e][0] for e in path)+(pairs[path[-1]][1],))
    for path in paths:
        tally = 0
        for h in product(range(2),repeat=7):
            c = [[h[0],v] for v in h[1:3]]
            d = [[h[3],v] for v in h[4:]]
            tally += (c[0][path[0]]==c[1][path[4]] and
                      d[0][path[0]]==d[1][path[2]]==d[2][path[4]])
        checks = sum(int(any(path[l:r+1])) for l,r in [(0,4),(0,2),(2,4)])
        assert tally*(1<<checks)==128
    print('joint color assignments',128*len(paths))


def tail():
    # Conditional last heads in a two-layer residual interval. Each starting
    # edge has one fixed tail, so equal intermediate heads force a clash.
    n = 4
    targets = [set([i]) for i in range(n)]
    wins = 0
    for mid in product(range(n),repeat=n):
        for last in product(range(n),repeat=n):
            winners = {mid[i] for i in range(n) if last[mid[i]] in targets[i]}
            wins += len(winners)>=2
    assert 0<wins<=comb(n,2)*n**(2*n-2)
    print('disjoint two-row events',wins,n**(2*n))


def alternation():
    # Identity plus a noise graph on four vertices. A forced left row is
    # exactly a vertex all of whose directed descendants eventually terminate.
    n = 4
    loops = [(x,x) for x in range(n)]
    options = [(x,y) for x in range(n) for y in range(n) if x!=y]
    cases = 0
    for code in range(1<<len(options)):
        extra = [e for i,e in enumerate(options) if (code>>i)&1]
        pairs = loops+extra
        live = set(range(n))
        for _ in range(n):
            live = {x for x,y in extra if y in live}
        links,found = peel(pairs,[range(len(pairs))],[set(range(n))])
        assert {p[0] for p in found}==set(range(n))-live
        assert all(x==e for x,e in links[0].items())
        cases += 1
    assert not peel([(0,0),(0,0)],[[0,1]],[{0}])[1]
    print('alternating cycles and ancestors',cases,'parallel checked')


def bits():
    for a in range(8,220):
        for w in range(2,a//2+1):
            r = (a//w).bit_length()-1
            delta = schedule(1<<a,1<<r,w)
            cost = sum(((1<<j)-1)*d for j,d in enumerate(delta))
            best = max(a*(1-2.0**(-j))-j*w for j in range(a.bit_length()+1))
            assert best<=cost<best+(1<<r)
    print('integer schedules and optimal cut depth OK')


if __name__=='__main__':
    for L in (3,4,5):
        run(L)
    conditional()
    tail()
    bits()
    alternation()
    run(0)
