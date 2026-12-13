"""Check witness descent, old-edge cuts and disjoint charges."""
from itertools import chain,product,permutations
from random import Random
from curve_chrono import run,certificate,depth,witness
from curve_grid import cube
from curve_bridge import draw,lift
from test_curve_prefix_pack import verify


def timestamps():
    checks = 0
    max_level = 0
    for k in range(1,7):
        for order in chain(permutations([4**j+35 for j in range(k)]),
                           permutations(range(256-k,256))):
            for signs in product((-1,1),repeat=k):
                cycle = list(zip(order,signs))
                for mode in (False,True):
                    j,b,x,y,old = witness(cycle,mode,1,4)
                    assert j<depth(k,mode) and all(e<b for e in old)
                    assert x!=y and (not mode or x[1]+y[1]>0)
                    assert abs(x[0]-y[0])<=4**j
                    assert x[0]>=b and y[0]>=b
                    max_level = max(max_level,j)
                    checks += 1
    assert max_level>=2
    print('timestamp/sign cases, deepest level',checks,max_level)
    # Build tight long descents. For mode True split an interval with
    # one hidden port by putting the new hidden port next to that one.
    for mode in (False,True):
        for steps in range(1,11):
            top = 4**(steps+1)-1
            serial = iter(range(top-1,top-2**(steps+1),-1))
            # Breadth-first timestamps keep both endpoints within the window.
            cycle = [(top,1)]
            for level in range(steps):
                new = []
                for x,y in zip(cycle,cycle[1:]+cycle[:1]):
                    new.append(x)
                    if not mode or x[1]>0 or y[1]<0:
                        new.append((next(serial),-1 if x[1]>0 else 1))
                cycle = new
            result = witness(cycle,mode,1,4)
            assert result[0]==steps
        print('forced descent',mode,len(cycle),result[0])


def probability():
    # Public first endpoints are arbitrary. Previous hidden outcomes choose
    # a partition for each of the two nonoverlapping windows.
    N = 4
    labels = [0,0,1,2]
    hits = 0
    for y in product(range(N),repeat=4):
        first = labels[0]==labels[y[0]]
        second = labels[(y[1]+1)%N]==labels[y[3]]
        hits += first and second
    assert 0<hits<=N**4*(2/N)**2
    print('hits with adaptive second partition',hits,N**4)


def check(n,edges,reserve,mode):
    cycles,history = run(n,edges,reserve)
    used = verify(edges,cycles,n)
    for c in cycles:
        last = max(e for e,s in c)
        assert all(e in history[last] for e,s in c if e<last)
    counts = certificate(n,edges,cycles,history,reserve,mode)
    assert sum(counts)==len(cycles)
    print('forest',n,reserve,mode,len(used),len(cycles),max(map(len,cycles)),*counts)
    return cycles


if __name__=='__main__':
    for L in (3,4,6):
        v,E = cube(L,123+L)
        n = 2*len(E)
        pairs,walks = draw(v,E,3*n,12,Random(123+L))
        cycles = check(n,pairs,0,False)
        assert any(lift(E,walks,cycles))
    timestamps()
    probability()
    for n in (32,128,256):
        rng = Random(700+n)
        edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(4*n)]
        for mode in (False,True):
            if mode:
                edges.sort(key=lambda e:e[0])
            for reserve in (0,2,11):
                check(n,edges,reserve,mode)
