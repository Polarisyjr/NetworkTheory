"""Exact prefix loads and reconstruction, including simultaneous flag changes."""
from collections import Counter
from itertools import permutations
from random import Random
from curve_cycle_chain import ends, rev, check, shortest, adjacency, grid
from curve_broken_cycles import flow

rng = Random(60626)


def span(rows):
    # Small-instance exhaustive span oracle, independent of Gaussian elimination.
    v = {0}
    for a in rows:
        v |= {a^b for b in v}
    return v


def flags(M):
    q = len(M)
    U = [span([1<<j for j in range(i)]) for i in range(q+1)]
    V = [span(M[:i]) for i in range(q+1)]
    basis = []
    for i in range(1,q+1):
        for j in range(1,q+1):
            W = U[i]&V[j]
            old = span([b for k,l,b in basis if k<=i and l<=j])
            if old!=W:
                assert len(W)==2*len(old)
                basis.append((i,j,min(W-old)))
    assert len(basis)==q and len(span([b for i,j,b in basis]))==2**q
    return [b for i,j,b in basis],[i-1 for i,j,b in sorted(basis,key=lambda t:t[1])]


def apply(rows,x):
    return sum((bin(x&r).count('1')%2)<<i for i,r in enumerate(rows))


def test(M):
    q = len(M)
    n = 1<<q
    rows,B = flags(M)
    offset = rng.randrange(n)
    names = {apply(rows,x):x for x in range(n)}
    labels = {t:(x,apply(M,x)^offset) for t,x in names.items()}
    assert len(names)==n
    columns,loads = {},Counter()
    for t in range(n):
        col = {t:1}
        if t:
            a = 1<<(t.bit_length()-1)
            b = next(1<<j for j in reversed(B) if t>>j&1)
            col[t^a] = -1
            if a!=b:
                col[t^b],col[t^a^b] = -1,1
        columns[t] = col
        row = Counter()
        for x,v in col.items():
            for side,y in enumerate(labels[x]):
                for i in range(q+1):
                    row[side,i,y%2**i] += v
        for key,v in row.items():
            assert abs(v)<=1
            loads[key] += abs(v)
    assert max(loads.values()) <= 1+q+q*(q-1)//2
    price = 0
    for t in range(n):
        out = Counter(columns[0])
        c = 1
        for j in B:
            if not t>>j&1:
                continue
            mask = sum(1<<b for b in B[:B.index(j)+1])
            for i in range(q):
                v = t&mask&((2<<i)-1)
                if v>>j&1 and v>>i&1:
                    out.update(columns[v])
                    c += len(columns[v])
        assert out[t]==1 and sum(map(abs,out.values()))==1 and c<=1+4*q*q
        price = max(price,c)
    return max(loads.values()),price


def project(g):
    adj = adjacency(g,g)
    root = min(adj)
    queue = [root]
    seen,tree = {root},set()
    for x in queue:
        for j in adj[x]:
            y = ends(g,j)[1]
            if y not in seen:
                seen.add(y)
                queue.append(y)
                tree.add(abs(j))
    g = {i:e for i,e in g.items() if e[0] in seen}
    T = adjacency(g,tree)
    order = {}
    def dfs(x):
        order[x] = len(order)
        for j in T[x]:
            y = ends(g,j)[1]
            if y not in order:
                dfs(y)
    dfs(root)
    chords = sorted(set(g)-tree)
    q = max(1,(len(chords)-1).bit_length())
    n = 1<<q
    loads = Counter()
    paths = {}
    for side in range(2):
        port = [g[j][side] for j in chords]+[root]*(n-len(chords))
        ids = sorted(range(n),key=lambda i:order[port[i]])
        def branch(a,b):
            if b-a==1:
                paths[side,ids[a]] = []
                return port[ids[a]]
            m = (a+b)//2
            u,v = branch(a,m),branch(m,b)
            w = shortest(T,g,u,v)
            loads.update(map(abs,w))
            for i in ids[m:b]:
                paths[side,i] = w+paths[side,i]
            return u
        paths[side] = branch(0,n)
    bridge = shortest(T,g,paths[1],paths[0])
    loads.update(map(abs,bridge))
    assert max(loads.values())<=8*q+1
    for i in range(n):
        w = paths[0,i]+(chords[i:i+1])+rev(paths[1,i])+bridge
        check(g,w,paths[0],paths[0])
        expected = []
        if i<len(chords):
            j = chords[i]
            expected = [j]+shortest(T,g,g[j][1],g[j][0])
        f,h = flow(w),flow(expected)
        assert all(f[j]==h[j] for j in g)
    print('grid chords',len(chords),'ports per side',n,'max tree projection load',max(loads.values()))


if __name__=='__main__':
    for q in range(1,7):
        results = [test(M) for M in permutations(1<<i for i in range(q))]
        print('q',q,'bit orders',len(results),'peak load',max(a for a,b in results),
              'peak unit cost',max(b for a,b in results))
    for q in (6,8,10):
        results = []
        for _ in range(12):
            M = [1<<i for i in range(q)]
            for step in range(8*q):
                i,j = rng.sample(range(q),2)
                M[i] ^= M[j]
            results.append(test(M))
        print('q',q,'affine maps',len(results),'peak load',max(a for a,b in results),
              'peak unit cost',max(b for a,b in results))
    for k in (3,4,5):
        project(grid(k))
