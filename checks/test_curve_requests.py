"""Verify adapter slots, asymmetric layers, trimming and conflict erasure."""
from collections import Counter
from itertools import product
from random import Random
from curve_bridge import draw
from curve_grid import cube
from curve_requests import route,choose,trim,candidates,plan,parameters,close_chords


def verify(edges,demands,paths,k):
    assert len(demands)==len(paths)
    used = set()
    for (s,t),path in zip(demands,paths):
        assert len(path)<=k+1
        vertices = {s}
        for e in path:
            u,v = edges[e]
            assert u==s and v not in vertices and e not in used
            vertices.add(v)
            used.add(e)
            s = v
        assert s==t
    return len(used)


def run(L,n,density,R,T,q,div,shape=None):
    if L:
        nv,E = cube(L,L+123)
        n = 2*len(E)
    rng = Random(n+99)
    if L:
        edges,walks = draw(nv,E,n*density,12,rng)
    else:
        edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*density)]
    perm = list(range(n))
    rng.shuffle(perm)
    demands = list(enumerate(perm))[:n//div]
    h,b = shape or (2 if n<128 else 3,2)
    paths,z = route(n,edges,demands,rng,(h,b,R,T,q))
    if paths is None:
        print('failure',n,len(demands),z.get('minimum'),z.get('steps'))
        return z
    length = verify(edges,demands,paths,1<<h)
    if L:
        ports = [x for u,v,_ in E for x in (u,v)]
        for (s,t),path in zip(demands,paths):
            net = Counter()
            for e in path:
                for j,sign in walks[e]:
                    u,v,_ = E[j]
                    net[u] += sign
                    net[v] -= sign
            net[ports[s]] -= 1
            net[ports[t]] += 1
            assert not any(net.values())
    print('grid' if L else 'iid',n,len(demands),z['found'],z['accepted'],
          z['kept'],z['minimum'],z['erased'],length)
    return None


def brute():
    for seed in range(40):
        rng = Random(seed)
        slots = [(rng.randrange(4),rng.randrange(4)) for _ in range(9)]
        layers = [[(rng.randrange(4),rng.randrange(4),(10*i+j,))
                   for j in range(6)] for i in range(3)]
        cuts = [0,seed%3]
        found = list(candidates(2,cuts,slots,layers,[]))
        want = []
        for j,(x,y) in enumerate(slots):
            for (l,m,u),(b,c,v),(d,r,w) in product(*layers):
                if x==l and m==b and c==d and r==y and (y^m)%(1<<cuts[1])==0:
                    want.append((j,u+v+w))
        assert sorted(want)==sorted(found)
        for T in (0,1,4):
            z = {}
            good = trim(iter(found),T,z)
            assert z['collisions']<=2*T*z['accepted']
            assert len(good)*2>=z['accepted']
            assert all(sum(len(set(row)&set(s)) for i,s in good.items() if j!=i)
                       <=4*T for j,row in good.items())
    for a in (16,20,32,64,80,256,512,1024,4096,2**20,2**64):
        h,b,_ = parameters(a)
        widths,cuts = plan(a+b,h,b)
        assert cuts[-1]<=a and sum(widths)==a
    print('slot joins, trims and raised mass schedules OK')


def erasures():
    # Compare recorded histories with the random choice sequence exhaustively.
    groups = [[(0,),(1,)],[(0,),(2,)],[(2,),(1,)]]
    seen = set()
    for choices in product(range(2),repeat=8):
        free = set(range(len(groups)))
        chosen = {}
        log = []
        for x in choices:
            if not free:
                break
            i = min(free)
            j = next((j for j,y in chosen.items() if groups[j][y]==groups[i][x]),None)
            if j is None:
                chosen[i] = x
                free.remove(i)
                log.append(None)
            else:
                log.append((x,j,chosen.pop(j)))
                free.add(j)
        if free:
            key = (tuple(log),tuple(sorted(chosen.items())))
            assert key not in seen
            seen.add(key)
    # Each option clashes with exactly one option in the other group.
    groups = [[(j,) for j in range(128)] for _ in range(2)]
    total = 0
    for seed in range(2048):
        stats = {}
        paths = choose(groups,Random(seed),24,stats)
        assert paths and paths[0]!=paths[1]
        total += stats['erased']
    assert total>0
    print('distinct unfinished logs, sparse-clash erasures',len(seen),total)


if __name__=='__main__':
    for L in (3,4,6):
        assert run(L,0,512,48,96,2,16) is None
    brute()
    erasures()
    # Stress the two abort conditions deliberately outside the asymptotic regime.
    assert run(0,256,81,24,96,2,16)['minimum']==1
    assert run(0,256,512,64,96,3,2)['steps']==1024
    assert run(0,2048,144,32,128,2,1,(2,4)) is None
    assert run(0,4096,169,24,96,2,16) is None
    n = 2048
    rng = Random(n+99)
    edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*144)]
    cycles,z = close_chords(n,edges,rng,(2,4,32,128,2))
    assert len(cycles)==n//4
    used = set()
    for C in cycles:
        assert 2<=len(C)<=6 and C[0]<n<=min(C[1:])
        assert all(edges[C[j-1]][1]==edges[e][0] for j,e in enumerate(C))
        assert len({edges[e][0] for e in C})==len(C)
        assert used.isdisjoint(C)
        used.update(C)
    print('selected chords, disjoint directed cycles, used edges',n//4,len(cycles),len(used))
