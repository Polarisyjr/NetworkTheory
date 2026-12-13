"""Exact checks of layered candidates, overlap runs and closed-path retrieval."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from curve_grid import cube
from curve_bridge import draw,lift
from curve_layered import degrees,solve
from test_curve_prefix_pack import verify


def candidate_list(n,pairs,row):
    blocks = []
    j = 0
    for p in row:
        blocks.append(range(j,j+n*p))
        j += n*p
    result = []
    def extend(path):
        k = len(path)
        if k==len(row):
            if pairs[path[0]][0]==pairs[path[-1]][1]:
                result.append(path)
            return
        for e in blocks[k]:
            if not path or pairs[path[-1]][1]==pairs[e][0]:
                extend(path+(e,))
    extend(())
    return result


def overlap(n,row):
    k = len(row)
    exp = F(0)
    for mask in range(1,(1<<k)-1):
        shared = [bool(mask&(1<<j)) for j in range(k)]
        runs = sum(a and not b for a,b in zip(shared,shared[1:]+shared[:1]))
        free = k-sum(shared)
        exp += F(prod(n*p-1 for p,b in zip(row,shared) if not b),n**(free+runs))
    return exp


def exhaustive():
    n,row = 2,[1]*4
    # Sum over every realization, not just a sampled number of cycles.
    total = conflicts = 0
    for z in product(range(4),repeat=8):
        pairs = [divmod(v,2) for v in z]
        paths = candidate_list(n,pairs,row)
        appearances = Counter(e for p in paths for e in p)
        total += len(paths)
        for p in paths:
            conflicts += len(paths)-1-int(all(i^1 in appearances for i in p)
                and tuple(i^1 for i in p) in paths)
    assert total==4**8
    assert F(conflicts,total)==overlap(n,row)
    print('enumerated graphs, cycles, mean conflicts per cycle',4**8,total,F(conflicts,total))


def moments():
    # Exact second-moment transfer of both mass and squared norm.
    n = 3
    row = [2,1]
    for x in ([1,0,0],[1,2,3],[0,0,2]):
        for p in row:
            # Enumerate pairs of edges to get diagonal/cross contributions.
            sq = mass = 0
            for u,v,w,t in product(range(n),repeat=4):
                same = x[u]**2
                cross = x[u]*x[w]
                sq += same+(n*p-1)*(v==t)*cross
                mass += same+(n*p-1)*cross
            den = n**4
            assert F(n*p*sq,den)==p*sum(z*z for z in x)+F(p*(n*p-1),n*n)*sum(x)**2
            assert F(n*p*mass,den)==p*sum(z*z for z in x)+F(p*(n*p-1),n)*sum(x)**2
    print('mass and squared-norm transfers OK')


def messages():
    # Reveal a prefix of a destination string or a global checksum.
    # Enumerate the optimal one-index decision for a uniform right probe.
    n,N = 8,3
    for t in range(N+2):
        rows = defaultdict(list)
        for z in product(range(n),repeat=N):
            msg = z[:t] if t<=N else sum(z)%n
            rows[msg].append(z)
        hits = 0
        for data in rows.values():
            counts = [Counter(col) for col in zip(*data)]
            for v in range(n):
                choice = max(range(N),key=lambda i:counts[i][v])
                hits += sum(z[choice]==v for z in data)
        rate = F(hits,n**N*n)
        assert rate==(1-(1-F(1,n))**min(t+1,N) if t<=N else F(1,n))
        print('query',t,'hit',rate)


def check(n,pairs,row,brute):
    C,P,stats = solve(n,pairs,row)
    edges = verify(pairs,C,len(row))
    assert edges=={e for p in P for e in p}
    assert len(edges)==len(row)*len(P)==stats[-1]
    for path in P:
        assert all(pairs[path[i-1]][1]==pairs[e][0] for i,e in enumerate(path))
    if brute:
        all_paths = candidate_list(n,pairs,row)
        use = Counter(e for p in all_paths for e in p)
        alone = {p for p in all_paths if all(use[e]==1 for e in p)}
        assert alone<=set(P)<=set(all_paths)
    return C,stats


if __name__=='__main__':
    exhaustive()
    moments()
    messages()
    for i in list(range(2,50))+[64,128,256,1024,4096]:
        n = 1<<i
        row = degrees(n)
        assert prod(row)<=n and row==row[::-1]
    for t in range(60):
        n = 3+t%5
        row = [1,2,1,1,2,1] if t%2 else [1,1,1,1]
        rng = Random(t)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*sum(row))]
        check(n,pairs,row,True)
    print('small graph exhaustive witness comparison OK')
    print('type labels layer_degrees mean_count visits unique selected covered')
    for L in (3,4,6):
        n,edges = cube(L,L+123)
        N = 2*len(edges)
        row = degrees(N)
        pairs,walks = draw(n,edges,N*sum(row),12,Random(123+L))
        C,stats = check(N,pairs,row,False)
        print('grid',N,row,*stats)
        cols = lift(edges,walks,C)
        assert any(cols)
        print('nonempty',sum(map(bool,cols)))
    for n in (64,256,1024,4096,8192):
        rng = Random(n)
        row = degrees(n)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*sum(row))]
        C,stats = check(n,pairs,row,False)
        print('iid',n,row,*stats)
