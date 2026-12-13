"""Rebuild every open interval and audit load accounting for single-id edits."""
from collections import Counter,defaultdict
from random import Random
from curve_edge_load import Dynamic


def rebuild(d):
    pairs = d.pairs
    adj = defaultdict(list)
    for f,(x,y) in enumerate(pairs):
        adj[f//(2*d.n),x].append(f)
    blocks = []
    for i in range(0,d.k,d.w):
        rows = [(f,) for f in range(2*d.n*i,2*d.n*(i+1))]
        for j in range(i+1,i+d.w):
            rows = [p+(f,) for p in rows for f in adj[j,pairs[p[-1]][1]]]
        blocks.append(rows)
    for level,tables in enumerate(d.tables):
        assert len(tables)==len(blocks)
        for t,paths in zip(tables,blocks):
            assert t.rows==set(paths) and len(paths)==len(t.rows)
            assert Counter(f for p in paths for f in p)=={f:len(v) for f,v in t.by_edge.items()}
            assert sum(map(len,t.start.values()))==sum(map(len,t.end.values()))==len(paths)
            for p in paths:
                x,y = t.keys(p,pairs)
                assert p in t.start[x] and p in t.end[y]
        if level==d.h:
            break
        parent = []
        mod = 1<<d.cuts[level+1]
        for l,r in zip(blocks[::2],blocks[1::2]):
            by_mid = defaultdict(list)
            for p in l:
                by_mid[pairs[p[-1]][1]].append(p)
            parent.append([p+q for q in r for p in by_mid[pairs[q[0]][0]]
                           if pairs[p[0]][0]%mod==pairs[q[-1]][1]%mod])
        blocks = parent
    assert d.chosen<=d.root.rows
    assert len(d.used)==len(d.chosen)*d.k
    assert d.used=={f for p in d.chosen for f in p}
    for p in d.root.rows:
        assert not d.used.isdisjoint(p)
        assert all(pairs[e][1]==pairs[f][0] for e,f in zip(p,p[1:]))
        assert (pairs[p[0]][0]^pairs[p[-1]][1])%(1<<d.cuts[-1])==0


def joint(d,level,block,f):
    # Enumerate every parent row with f first ignoring the new bits.
    # K is indexed by the sibling's outer id and the child's far endpoint.
    child = d.tables[level][block]
    sibling = d.tables[level][block^1]
    pairs = d.pairs
    old,new = 1<<d.cuts[level],1<<d.cuts[level+1]
    boundary = defaultdict(list)
    side = block%2
    for p in sibling.rows:
        boundary[pairs[p[-1 if side else 0]][1 if side else 0]].append(p)
    weights = Counter()
    for p in child.by_edge.get(f,()):
        z = pairs[p[0 if side else -1]][0 if side else 1]
        u = pairs[p[-1 if side else 0]][1 if side else 0]%new
        for q in boundary[z]:
            r = q[0 if side else -1]
            assert pairs[r][0 if side else 1]%old==u%old
            weights[r,u] += 1
    matched = sum(n for (r,u),n in weights.items() if pairs[r][0 if side else 1]%new==u)
    assert matched==len(d.tables[level+1][block//2].by_edge.get(f,()))
    return sum(weights.values()),matched


def run(bits,h,s):
    n = s<<bits
    rng = Random(20371+n)
    edge = lambda:(rng.randrange(n),rng.randrange(n))
    k = ((bits+h)//(h+1))<<h
    d = Dynamic(n,bits,h,[edge() for _ in range(2*n*k)])
    rebuild(d)
    start = len(d.root.rows)
    changes = [0]*(h+1)
    before = after = 0
    for i in range(k):
        if i%3!=2 and d.chosen:
            f = min(d.chosen)[i]
        else:
            f = 2*n*i+rng.randrange(2*n)
        new = edge() if i%4 else d.pairs[2*n*i+(f+1)%(2*n)]
        for level in range(h):
            a,b = joint(d,level,(i//d.w)>>level,f)
            before += a
            after += b
        original = [len(t[(i//d.w)>>l].by_edge.get(f,())) for l,t in enumerate(d.tables)]
        step = d.replace(f,new)
        rebuild(d)
        for level,tables in enumerate(d.tables):
            t = tables[(i//d.w)>>level]
            assert step[level]==original[level]+len(t.by_edge.get(f,()))
            changes[level] += step[level]
    print('n, edits, initial/final, before/after new bits, touched by level',
          n,k,start,len(d.root.rows),before,after,changes)


if __name__=='__main__':
    run(4,3,2)
    run(7,3,2)
    run(8,3,1)
    run(9,4,1)
