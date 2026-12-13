"""Public information, weighted separators, two assembly modes and real IDs."""
from collections import Counter,defaultdict
from itertools import product
from random import Random
from curve_suffix import (weighted_cut,paired,public_rows,binary_groups,thin,
                          solve,tree_path,old_trees,advised)


def cuts():
    rng = Random(707)
    count = removed = 0
    for n in range(1,151):
        parent = [rng.randrange(x) if x and rng.randrange(7) else None for x in range(n)]
        weight = [rng.randrange(12)**2+1 for _ in range(n)]
        for cap in (1,12,50,190,600,5000):
            cut = weighted_cut(parent,weight,cap)
            assert len(cut)*cap<=sum(weight)
            groups = Counter()
            for i,w in enumerate(weight):
                if i in cut:
                    continue
                x = i
                while parent[x] is not None and parent[x] not in cut:
                    x = parent[x]
                groups[x] += w
            assert all(v<=cap for v in groups.values())
            removed += len(cut)
            count += 1
    print('weighted cuts, removed',count,removed)


def conditional():
    # The two-edge catalog can have very skewed reuse of the same endpoint.
    D,n = 3,9
    sets = [[(i+j)%n for j in range(D)] for i in range(7)]
    pairs = [(i,j) for i in range(7) for j in range(7) if i!=j]+[(2,4)]*30
    w = [D]*n
    for i,j in pairs:
        for v in sets[i]:
            w[v] += 1
    parent = [None]+[(i-1)//2 for i in range(1,n)]
    trials = 0
    for cap in range(10,90):
        cut = weighted_cut(parent,w,cap)
        cells = defaultdict(set)
        for x in range(n):
            if x in cut:
                continue
            y = x
            while parent[y] is not None and parent[y] not in cut:
                y = parent[y]
            cells[y].add(x)
        for a,b in product(cells.values(),repeat=2):
            hits = sum(x in a and y in b for i,j in pairs
                       for x,y in product(sets[i],sets[j]))
            assert hits*D<=cap*cap
            trials += 1
    print('two unknown endpoints, exact cases',trials)


def public():
    right = {i:i//4 for i in range(128)}
    left = {i:i//8 for i in range(32)}
    pairs = [(i,(i%2)*64+i) for i in range(32)]
    a = public_rows(pairs,0,left,right,4)
    b = public_rows([(x,y^63) for x,y in pairs],0,left,right,4)
    assert a==b and paired(a,left)==paired(b,left)
    assert binary_groups(a,4)==binary_groups(b,4)
    # Fully revealing the wrong fine IDs can change the final acceptance.
    assert [right[y] for x,y in pairs]!=[right[y^63] for x,y in pairs]
    print('public rows, pairs, groups',len(a),len(paired(a,left)),len(binary_groups(a,4)))


def thinning():
    # A conflict on one child must not delete the whole group. Paths may be
    # followed against their input direction in the resulting BFS tree.
    groups = [[(4*j+i,100+4*j+i) for i in range(4)] for j in range(2)]
    old = [(0,1),(0,8),(8,2),(1,3),(4,5),(4,8),(8,6),(5,7)]
    links = [{1:[0],2:[1,2],3:[3]},{1:[4],2:[5,6],3:[7]}]
    parent,records = thin(old,groups,links,Random(1),1)
    assert records==[[100,101,103],[104,105,107]]
    assert tree_path(parent,3,0)==[(3,-1),(0,-1)]
    assert 8 not in parent
    print('thin survivors',records)


def check(n,edges,half,out,chords):
    used = set()
    largest = 0
    for c in out:
        assert len({e for e,s in c})==len(c)
        assert sum(e>=half for e,s in c)==chords
        for j,(e,s) in enumerate(c):
            assert 0<=e<len(edges) and s in (1,-1)
            x,y = edges[e][::s]
            f,t = c[j-1]
            assert edges[f][::t][1]==x
            assert x not in used and 0<=x<n
            used.add(x)
        largest = max(largest,len(c))
    return len(out),len(used),largest


def hints():
    n = 1024
    rng = Random(242)
    edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(8192+64)]
    starts,heads = zip(*edges[8192:])
    prev = None
    for width in (1,4,18,128,700,1024):
        coarse = [min(v//width,n//width-1) for v in heads]
        offsets = [v-width*c for v,c in zip(heads,coarse)][:32]
        assert max(offsets)<2*width
        out = advised(n,edges[:8192],starts,coarse,offsets,width,12)
        assert prev is None or prev==out
        prev = out
    print('offset advice, cycles, coverage, max length',check(n,edges,8192,out,1))


def sample():
    assert old_trees([],0,2,2,1) is None
    assert solve(512,[],0,4,'pair',Random(13))==([],{})
    for n,u,d,mode in [(4096,8,144,'pair'),(1024,4,1400,'group')]:
        rng = Random(n)
        edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*d)]
        half = (d-48)*n
        for settings in [(2,4,32,96,1),(2,3,24,96,2)]:
            out,stats = solve(n,edges,half,u,mode,rng,3,settings)
            z = check(n,edges,half,out,4 if mode=='pair' else 2)
            print(mode,n,sorted(stats.items()),z)
            if out:
                break
        assert out
        del edges


if __name__=='__main__':
    cuts()
    conditional()
    public()
    thinning()
    hints()
    sample()
