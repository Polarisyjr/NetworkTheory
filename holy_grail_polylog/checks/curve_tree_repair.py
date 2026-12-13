"""Exact integer charges on small grids. Explicit paths and quotient edge lists."""
from collections import defaultdict, Counter
from itertools import product
from random import Random
from cones import cones


def choose_tree(n, graph):
    if n == 1:
        return set()
    ids = sorted(graph)
    ed = [(u,v,1 << (c-1).bit_length()) for u,v,c,l in map(graph.get,ids)]
    wt = [c*l for u,v,c,l in map(graph.get,ids)]
    return {ids[i] for i in cones(n,ed,wt)[0]}


def forest(n, edges, tree):
    nbr = [[] for _ in range(n)]
    for i in tree:
        u,v = edges[i]
        nbr[u].append((v,i))
        nbr[v].append((u,i))
    comp,root = {},{}
    for u in range(n):
        if u in comp:
            continue
        comp[u],root[u] = u,set()
        stack = [u]
        while stack:
            v = stack.pop()
            for w,i in nbr[v]:
                if w not in comp:
                    root[w] = root[v] | {i}
                    comp[w] = u
                    stack.append(w)
    remap = {u:i for i,u in enumerate(sorted(set(comp.values())))}
    assert len(remap) == n-len(tree)
    return [remap[comp[i]] for i in range(n)], [root[u]^root[v] for u,v in edges]


def load(paths, capacities, ids):
    out = Counter()
    for e in ids:
        for f in paths[e]:
            out[f] += capacities[e]
    return out


def segments(edges,tree,paths,Y):
    if not Y:
        return []
    ends = {v for e in Y for v in edges[e]}
    nodes = list(ends)
    nbr = defaultdict(dict)
    for f in tree:
        u,v = edges[f]
        nbr[u][v],nbr[v][u] = f,f
    drop = [i for i in nbr if len(nbr[i])==1 and i not in ends]
    while drop:
        i = drop.pop()
        j = next(iter(nbr.pop(i)))
        del nbr[j][i]
        if j not in ends and len(nbr[j])==1:
            drop.append(j)
    nodes += [i for i in nbr if i not in ends and len(nbr[i])>2]
    kept = set(nodes)
    result = []
    for u in nodes:
        for v,f in nbr[u].items():
            prev,cur,chain = u,v,[f]
            while cur not in kept:
                (w,g), = [(x,h) for x,h in nbr[cur].items() if x!=prev]
                chain.append(g)
                prev,cur = cur,w
            if u < cur:
                result.append((u,cur,chain))
    assert len(result)==len(nodes)-1<=4*len(Y)-3
    return result


def pick(rng, ids, weights):
    mass = sum(weights[i] for i in ids)
    r = rng.randrange(mass)
    for i in ids:
        r -= weights[i]
        if r < 0:
            return i
    raise AssertionError


def check(n,edges,T,X,l,c,rng):
    all_ids = set(range(len(edges)))
    A,Y = T & X,X-T
    F = T-A
    _,p = forest(n,edges,T)
    comp,_ = forest(n,edges,F)
    h = defaultdict(list)
    d = {}
    for e in sorted(all_ids-Y):
        u,v = sorted(comp[i] for i in edges[e])
        if u!=v:
            h[u,v].append(e)
            d[e] = l[e]+sum(l[f] for f in p[e]&F)
    s0 = sum(c[e]*sum(l[f] for f in p[e]&F) for e in all_ids-X)
    bh = sum(c[e]*d[e] for e in d)
    budget = s0+sum(c[e]*l[e] for e in X|set(d))
    assert bh+sum(c[e]*l[e] for e in Y)<=budget

    def sample():
        sparse = {}
        for (u,v),ids in h.items():
            a = pick(rng,ids,c)
            sparse[a] = (u,v,sum(c[i] for i in ids),d[a])
        return sum(t*w for u,v,t,w in sparse.values()),sparse
    value,g = min((sample() for _ in range(12)),key=lambda z:z[0])
    assert value<=8*bh
    R = choose_tree(1+len(A),g)
    t1 = F|R
    _,p1 = forest(n,edges,t1)
    actual = load(p1,c,all_ids-Y)
    upper = load(p,c,all_ids-X)
    for a in R:
        # This sampler preserves every quotient cut exactly.
        ua = sum(g[i][2] for i in g if a in p1[i])
        assert ua==actual[a]
        upper[a] = ua
        for f in F&p[a]:
            upper[f] += ua
    assert all(actual[i]<=upper[i] for i in t1)
    s1 = sum(actual[i]*l[i] for i in t1)
    bound = sum(upper[i]*l[i] for i in t1)
    assert s1<=bound==s0+sum(upper[a]*d[a] for a in R)

    seg = segments(edges,t1,p1,Y)
    verts = sorted({v for u,w,chain in seg for v in (u,w)})
    remap = {v:i for i,v in enumerate(verts)}
    def cut():
        g2 = {i:(remap[edges[i][0]],remap[edges[i][1]],c[i],l[i]) for i in Y}
        for u,v,chain in seg:
            f = pick(rng,chain,l)
            g2[f] = (remap[u],remap[v],upper[f],sum(l[i] for i in chain))
        return sum(z*w for _,_,z,w in g2.values()),g2
    v2,g2 = min((cut() for _ in range(12)),key=lambda z:z[0])
    assert v2<=2*(bound+sum(c[i]*l[i] for i in Y))
    chosen = choose_tree(max(1,len(verts)),g2)
    broken = set(g2)-chosen-Y
    out = (t1-broken)|(chosen&Y)
    assert len(out)==n-1 and len(T-out)<=len(X)
    _,p2 = forest(n,edges,out)
    final = sum(c[i]*sum(l[f] for f in p2[i]) for i in all_ids)
    ids = sorted(g2)
    _,ps = forest(max(1,len(verts)),[g2[e][:2] for e in ids],
                  {i for i,e in enumerate(ids) if e in chosen})
    stretch = sum(g2[e][2]*sum(g2[ids[j]][3] for j in ps[i]) for i,e in enumerate(ids))
    assert final<=s1+v2+stretch
    return len(T-out),len(broken),len(h),len(seg),final/budget


def grid(side,rng):
    pts = list(product(range(side),repeat=3))
    ix = {p:i for i,p in enumerate(pts)}
    ed = []
    for u,p in enumerate(pts):
        for j in range(3):
            v = ix.get(tuple(x+int(i==j) for i,x in enumerate(p)))
            if v is not None:
                ed.append((u,v))
    # Random reference tree. Delete a quarter of other edges.
    rng.shuffle(ed)
    roots = list(range(len(pts)))
    tree,other = [],[]
    for u,v in ed:
        a,b = roots[u],roots[v]
        if a!=b:
            tree.append((u,v))
            roots = [a if i==b else i for i in roots]
        elif rng.randrange(4):
            other.append((u,v))
    return len(pts),tree+other,set(range(len(tree)))


if __name__=='__main__':
    rng = Random(823)
    for side in [3,4,5,6]:
        n,edges,T = grid(side,rng)
        M = len(edges)
        out = []
        for j in range(80):
            k = rng.randint(1,min(24,M))
            pool = [sorted(T),sorted(set(range(M))-T),list(range(M)),list(range(M))][j%4]
            X = set(rng.sample(pool,min(k,len(pool))))
            if j==0:
                X = set()
            l,c = [[rng.randrange(1,32) for _ in edges] for _ in range(2)]
            for e in X:
                l[e],c[e] = 2**rng.randrange(24),2**rng.randrange(24)
            out.append(check(n,edges,T,X,l,c,rng))
        print('side=%d m=%d cases=%d max_swaps=%d max_breaks=%d max_pairs=%d max_segments=%d max_ratio=%.4g'
              % (side,M,len(out),*map(max,zip(*out))))
