"""Check delayed cut copies and building a prefix tree on each birth domain."""
from collections import Counter, defaultdict
from heapq import heappop, heappush
from random import Random

stats = Counter()


def spt(edges,x):
    adj = defaultdict(list)
    for a,b in edges:
        w = 1+(13*a+7*b+a*b)%5
        adj[a].append((b,w))
        adj[b].append((a,w))
    heap,dist,parent = [(0,x)],{x:0},{}
    while heap:
        d,v = heappop(heap)
        if d != dist[v]:
            continue
        for y,w in sorted(adj[v]):
            if dist.get(y,10**10) > d+w:
                dist[y],parent[y] = d+w,v
                heappush(heap,(d+w,y))
    return dist,parent


def balanced(ids):
    if not ids:
        return None,[]
    half = len(ids)//2
    x = ids[half]
    connects = []
    for part in (ids[:half],ids[half+1:]):
        y,pairs = balanced(part)
        if y is not None:
            connects.append((x,y))
            connects.extend(pairs)
    return x,connects


def compress(paths):
    def lcp(a,b):
        lo,hi = 0,min(len(a),len(b))
        while lo+1 < hi:
            j = (lo+hi)//2
            if a[j] == b[j]:
                lo = j
            else:
                hi = j
            stats['point_comparisons'] += 1
        return lo
    def less(a,b):
        k = lcp(a,b)+1
        if k == min(len(a),len(b)):
            return len(a) < len(b)
        return a[k] < b[k]
    from functools import cmp_to_key
    rows = sorted(paths,key=cmp_to_key(lambda a,b:-1 if less(a,b) else (1 if less(b,a) else 0)))
    assert rows == sorted(paths)
    keep = {w[-1] for w in rows} | {rows[0][0]}
    keep.update(a[lcp(a,b)] for a,b in zip(rows,rows[1:]))
    # Maintain a stack of branching prefixes on the previously inserted path.
    stack, parent = [rows[0][0]], {}
    for j,w in enumerate(rows):
        t = lcp(rows[j-1],w) if j else 0
        while len(stack)>1 and stack[-1][0] > t:
            last = stack.pop()
        if t and (len(stack) == 1 or stack[-1][0] < t):
            x = w[t]
            u,word,a,b = parent[last[1]]
            assert a < t < b and word[t] == x
            parent[x] = (u,word,a,t)
            parent[last[1]] = (x,word,t,b)
            stack.append((t,x))
        if len(w)-1 > t:
            parent[w[-1]] = (w[t],w,t,len(w)-1)
            stack.append((len(w)-1,w[-1]))
    assert set(parent) == keep-{rows[0][0]}
    emitted = set()
    for x,(u,w,a,b) in parent.items():
        assert w[a]==u and w[b]==x and keep.isdisjoint(w[a+1:b])
        for j in range(a,b):
            e = tuple(sorted(w[j:j+2]))
            assert e not in emitted
            emitted.add(e)
    assert emitted == {tuple(sorted(w[j:j+2])) for w in rows for j in range(len(w)-1)}
    assert len(parent) <= 2*len(rows)
    stats['terminals'] += len(rows)
    stats['compressed'] += len(parent)
    stats['union_steps'] += len(emitted)
    return emitted


def run(seed):
    rng = Random(seed)
    n = 5
    v = set(range(n**3))
    live = {(x,x+s) for x in v for s in (1,n,n*n) if x//s%n < n-1}
    levels = range(len(v).bit_length())
    blocks,serial = {0:v},0
    copies = [live.copy() for _ in levels]
    for tick in range(6):
        erased = set(rng.sample(sorted(live),5))
        live -= erased
        for g in copies:
            g.difference_update(erased)
        depth = {i:0 for i in blocks}
        birth = {i:s.copy() for i,s in blocks.items()}
        marked = set(rng.sample(sorted(v),65+tick*10))
        valid = set()
        threshold = 14-2*tick
        start = [g.copy() for g in copies]
        delayed = [set() for _ in levels]
        current = copies[0].copy()
        while True:
            todo = [(i,x,y) for i,s in blocks.items()
                    for x,y in balanced(sorted(s & marked))[1] if (i,x,y) not in valid]
            if not todo:
                break
            i,x,y = rng.choice(todo)
            dist,_ = spt(current,x)
            if dist.get(y,10**9) <= threshold:
                valid.add((i,x,y))
                continue
            left = blocks[i]
            src = rng.choice((x,y))
            ds,_ = spt(current,src)
            small = {a for a in left if ds.get(a,10**9) <= threshold*3//4}
            if len(small)*2 > len(left):
                small = left-small
            large = left-small
            assert (x in small) != (y in small) and len(small)*2 <= len(left)
            cut = {e for e in current if (e[0] in small) != (e[1] in small)}
            current -= cut
            for j,g in enumerate(copies):
                if j <= depth[i]:
                    delayed[j].update(cut)
                else:
                    g.difference_update(cut)
            serial += 1
            blocks[i],blocks[serial] = large,small
            depth[serial],birth[serial] = depth[i]+1,small.copy()
            stats['splits'] += 1
        seen = [set() for _ in levels]
        loads = Counter()
        for i,s in blocks.items():
            j = depth[i]
            assert seen[j].isdisjoint(birth[i])
            seen[j].update(birth[i])
            g = copies[j]
            assert {e for e in g if set(e)&birth[i]} == {e for e in live if set(e)<=birth[i]}
            rows = sorted(s & marked)
            if len(rows) < 2:
                continue
            root,pairs = balanced(rows)
            for x,y in pairs:
                assert (i,x,y) in valid and spt(g,x)[0][y] <= threshold
                stats['fresh_would_fail'] += spt(current,x)[0].get(y,10**9) > threshold
            dist,parent = spt(g,root)
            paths = []
            for z in rows:
                assert dist[z] <= threshold*len(rows).bit_length()
                path = [z]
                while path[-1] != root:
                    path.append(parent[path[-1]])
                paths.append(tuple(reversed(path)))
                stats['outside_final_block'] += not set(path) <= s
            loads.update(compress(paths))
        assert max(loads.values(),default=0) <= len(levels)
        stats['max_load'] = max(stats['max_load'],max(loads.values(),default=0))
        stats['max_depth'] = max(stats['max_depth'], max(depth.values()))
        for j,g in enumerate(copies):
            g.difference_update(delayed[j])
            assert g == current and g <= start[j]
        stats['rounds'] += 1


for seed in range(12):
    run(seed)
assert stats['fresh_would_fail'] and stats['outside_final_block'] and stats['max_load'] > 1
for k in sorted(stats):
    print(k,stats[k])
