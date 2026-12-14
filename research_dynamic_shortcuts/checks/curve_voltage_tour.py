"""Marked Euler intervals, ordered projected path reporting and signed path budgets."""
from collections import Counter
from random import Random

from curve_forest_rope import Node, cut, ends, intervals, link, nodes, tokens, weights

stats = Counter()


def run(seed):
    rng = Random(seed)
    n = 32
    image = {x: x%8 for x in range(n)}
    grad = {(x,x+s):rng.randint(-70,70) for x in range(8)
            for s in (1,2,4) if not x&s}
    budget = {k:rng.randint(7,21) for k in grad}
    weights.clear()
    weights[0] = 0
    roots = [Node(token=(0,x,x),outer=True) for x in range(n)]
    marks = set(range(0,n,2))
    counts, written, direct, left = Counter(), Counter(), Counter(), {}
    live = set()

    def edge(tok):
        _, a, b = tok
        x, y = image[a], image[b]
        return (min(x,y),max(x,y)), (1 if x < y else -1)

    def value(tok):
        k, d = edge(tok)
        return d*grad.get(k,0)

    def read(e):
        x,y = ends[e]
        k,d = edge((e,x,y))
        return k,d*(counts[e,x,y]-counts[e,y,x])

    def flush(e):
        x,y = ends[e]
        k, net = read(e)
        if weights[e]:
            written[k] += net
            left[e] = budget[k]
        counts.pop((e,x,y),None)
        counts.pop((e,y,x),None)

    def verify():
        result = written.copy()
        for e in live:
            if weights[e]:
                k, net = read(e)
                assert abs(net) <= budget[k]-left[e] < budget[k]
                result[k] += net
        assert all(result[k] == direct[k] for k in grad)

    for j in range(400):
        owner = {x:t for t in roots for e,x,_ in tokens(t) if not e}
        if len(roots) == 1 or (len(roots) < 6 and rng.random() < .44):
            e = rng.choice(sorted(live))
            flush(e)
            t = owner[ends[e][0]]
            roots.remove(t)
            roots.extend(cut(t,e))
            live.remove(e)
        else:
            while True:
                x,y = rng.sample(range(n),2)
                key,_ = edge((0,x,y))
                if owner[x] != owner[y] and (image[x] == image[y] or key in grad):
                    break
            e = j+1
            roots.remove(owner[x])
            roots.remove(owner[y])
            weights[e] = int(image[x] != image[y])
            if weights[e]:
                left[e] = budget[key]
            ends[e] = x,y
            roots.append(link(owner[x],owner[y],x,y,e))
            live.add(e)
        marks.symmetric_difference_update([rng.randrange(n)])
        verify()
        # Scan all intervals to independently reconstruct their two scalar labels.
        for t in roots:
            seq = tokens(t)
            pos = {x:i for i,(e,x,_) in enumerate(seq) if not e and x in marks}
            if len(pos) < 2:
                continue
            labels, first_last = {}, {}
            for node in nodes(t):
                row = tokens(node)
                marked = [x for e,x,_ in row if not e and x in marks]
                if not marked:
                    continue
                a,b = first_last[node] = marked[0],marked[-1]
                def label(u,v):
                    z = sum(map(value,seq[pos[u]:pos[v]]))
                    assert labels.get((u,v),z) == z
                    labels[u,v] = z
                if a != b:
                    label(a,b)
                if node.l:
                    leftmarks = [x for e,x,_ in tokens(node.l) if not e and x in marks]
                    rightmarks = [x for e,x,_ in tokens(node.r) if not e and x in marks]
                    if leftmarks and rightmarks:
                        label(leftmarks[-1],rightmarks[0])
            for _ in range(4):
                u,v = rng.sample(sorted(pos),2)
                x,y = sorted((u,v),key=pos.get)
                visits = [first_last[j] for j in intervals(t,pos[x],pos[y]+1) if j in first_last]
                walk = [a for pair in visits for a in pair]
                z = sum(labels[a,b] for a,b in zip(walk,walk[1:]) if a != b)
                a,b = pos[u],pos[v]
                segment = seq[a:b] if a<b else seq[a:]+seq[:b]
                # Direct stack cancellation gives the unique simple forest path.
                path = []
                for tok in segment:
                    e,_,_ = tok
                    if e:
                        if path and path[-1][0] == e:
                            path.pop()
                        else:
                            path.append(tok)
                assert sum(map(value,path)) == (z if u==x else -z)
                picked = {e for e,_,_ in path if weights[e]}
                assert [tok for tok in segment if tok[0] in picked] == [
                    tok for tok in path if weights[tok[0]]]
                amount = rng.choice([-9,-4,1,7,12])
                for tok in segment:
                    if tok[0]:
                        counts[tok] += amount
                for tok in path:
                    e = tok[0]
                    if weights[e]:
                        k,sign = edge(tok)
                        direct[k] += sign*amount
                        left[e] -= abs(amount)
                        if left[e] <= 0:
                            flush(e)
                            stats['due'] += 1
                stats['pushes'] += 1
                stats['tour_steps'] += sum(bool(e) for e,_,_ in segment)
                stats['tree_steps'] += len(path)
                stats['charged_steps'] += len(picked)
                verify()
    for e in live:
        flush(e)
    assert all(written[k] == direct[k] for k in grad)


for seed in range(3):
    run(seed)
assert stats['tour_steps'] > stats['tree_steps'] > stats['charged_steps'] and stats['due']
for k in sorted(stats):
    print(k,stats[k])
