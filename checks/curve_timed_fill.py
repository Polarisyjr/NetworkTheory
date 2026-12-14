"""Time masks and physical fills on changing subgraphs of a cube.

The snapshot test uses whole components (radius >= graph diameter) and rebuilds
abstract connections. It does not measure total recourse of the online router.
"""
from collections import Counter
from random import Random
from curve_cycle_chain import adjacency, ends, shortest
from curve_broken_cycles import cycles
from curve_nested_cubes import Cube, verify_fill


def groups(order):
    pos = 0
    while pos<len(order):
        size = 1<<((len(order)-pos).bit_length()-1)
        yield order[pos:pos+size],order[pos+size:]
        pos += size


def components(g,edges,nodes):
    adj = adjacency(g,edges)
    left = set(nodes)
    while left:
        stack = [min(left)]
        seen = set(stack)
        for x in stack:
            for e in adj[x]:
                y = ends(g,e)[1]
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        left -= seen
        yield seen


def snapshot(g,alive,S,Z,T,old,stats):
    small,big,new = [],[],{}
    b = next(i for i,s in enumerate(S) if not s)
    for i in range(b):
        for large,side in ((False,small),(True,big)):
            used = alive-(Z[i] if large else S[i])
            adj = adjacency(g,used)
            valid = alive if large else alive-Z[i]-(Z[i-1] if i else set())
            cs = []
            for base,extra in groups(T[i]):
                for block in components(g,used,T[i]):
                    if not block.intersection(base):
                        continue
                    members = block.intersection(base+extra)
                    c = Cube(members)
                    lifts = {}
                    for a in range(c.n):
                        for k in range(c.d):
                            j = a^(1<<k)
                            if a>=j:
                                continue
                            u,v = c.verts[a],c.verts[j]
                            key = i,large,tuple(base),a,j,u,v
                            if key in old and all(abs(e) in valid for e in old[key]):
                                w = old[key]
                                if w:
                                    stats['reused'] += 1
                                    if any(abs(e) not in used for e in w):
                                        stats['outside new mask'] += 1
                            else:
                                if key in old:
                                    stats['invalidations'] += 1
                                w = shortest(adj,g,u,v)
                            assert w is not None
                            lifts[c,a,j] = new[key] = w
                    c.physical(lifts)
                    cs.append(c)
            # Only the component containing the earliest requested point matters.
            for block in components(g,used,T[i]):
                assert any(block.intersection(T[i])<=set(c.verts) for c in cs)
            side.append(cs)
    current = {j:g[j] for j in alive}
    targets = list(cycles(current))
    masks = [s&alive for s in S[:b+1]]
    out = verify_fill(current,masks,targets,8,small,big)
    stats.update(out)
    return new


def trial(seed):
    rng = Random(seed)
    edges = [(x,x+k) for x in range(8) for k in (1,2,4) if not x&k]
    g = {i:(x,y,1) for i,(x,y) in enumerate(edges,1)}
    live = {e:i for i,e in enumerate(edges,1)}
    stats = Counter()
    p = 5
    b = 3*p+4
    S = [set() for _ in range(b+1)]
    Z = [set() for _ in range(b)]
    T = [[] for _ in S]
    old = {}
    last = {}
    for t in range(1<<p):
        inserted = None
        if t:
            if len(live)==len(edges) or (len(live)>8 and rng.randrange(2)):
                del live[rng.choice(list(live))]
            else:
                e = rng.choice([e for e in edges if e not in live])
                inserted = len(g)+1
                live[e] = inserted
                g[inserted] = (*e,1)
        alive = set(live.values())
        reset = next(i for i in range(p+1) if not t%(1<<(p-i)))
        old = {k:v for k,v in old.items() if k[0]<reset}
        for i in range(reset,b+1):
            T[i] = []
            S[i].clear()
            if i<b:
                Z[i].clear()
        if inserted:
            for i in range(reset):
                Z[i].add(inserted)
        S[0].update(alive)
        # Extra marks exercise stale paths. These are injected, not derived from thresholds.
        for i in range(min(3,reset+1)):
            if rng.randrange(4)==0:
                Z[i].add(rng.choice(sorted(alive)))
            if rng.randrange(4)==0:
                S[i].add(rng.choice(sorted(alive)))
        for i in range(b,0,-1):
            S[i].update(Z[i-1])
            S[i-1].update(S[i])
        assert not S[b]
        last_now = {}
        for i in range(b):
            assert S[i]>=S[i+1]>=Z[i]
            for tag,mask in enumerate((S[i],Z[i])):
                last_now[i,tag] = alive-mask
                if i<reset:
                    assert last_now[i,tag]<=last[i,tag]
            all_t = {x for e in S[i] for x in g[e][:2]}
            fresh = sorted(all_t-set(T[i]))
            rng.shuffle(fresh)
            T[i].extend(fresh)
            assert set(T[i])==all_t
        last = last_now
        old = snapshot(g,alive,S,Z,T,old,stats)
        stats['snapshots'] += 1
    return stats


def arrivals():
    rng = Random(721)
    # Simulate insertion into groups with static centers. All pair distances are exact.
    n = 32
    edges = {(i,j) for i in range(n) for j in range(i+1,n) if j-i in (1,4)}
    order = list(range(n))
    rng.shuffle(order)
    saved = {}
    count = 0
    for t in range(1,n+1):
        if t%2==0:
            edges.remove(rng.choice(sorted(edges)))
        g = {i:(x,y,1) for i,(x,y) in enumerate(sorted(edges),1)}
        adj = adjacency(g,g)
        def dist(x,y):
            path = shortest(adj,g,x,y)
            return n+1 if path is None else len(path)
        pts = order[:t]
        d = {(x,y):dist(x,y) for x in pts for y in pts}
        for base,extra in groups(pts):
            parent = saved.setdefault(tuple(base),{x:x for x in base})
            for x in extra:
                if x not in parent:
                    parent[x] = next((u for u in base if d[x,u]<=3),None)
            for x in base:
                # Intervening deletions can make a previous parent unsuitable.
                # Check the insertion step only; later splits protect attached points.
                if extra:
                    y = extra[-1]
                    if d[x,y]<=3:
                        assert parent[y] is not None and d[x,parent[y]]<=6
                        count += 1
    print('arrival events with a nearby center',count)


if __name__=='__main__':
    total = Counter()
    for seed in range(12):
        total.update(trial(seed))
    assert total['outside new mask'] and total['invalidations']
    print('changing cube',dict(total))
    arrivals()
    print('temporal inclusions, retained paths and all snapshot cycle coordinates passed')
