"""M130. Ordered immutable anchors over multiple actual M126 forest levels."""
from random import Random
from collections import Counter
from anchors import Prefix, Exact
from chain_snapshot import Snapshot, project
from local_rooted import LocalRooted


def pairs(E):
    result = Counter()
    for x,y,w in E.values():
        if x != y:
            result[min(x,y),max(x,y)] += w
    return result


def exercise(seed, counts, depth=4, n=48):
    rng = Random(seed)
    V = set(range(n))
    E = dict(enumerate((i,i+1,1) for i in range(n-1)))
    for i in range(n, 18*n):
        a,b = rng.sample(range(n),2)
        E[i] = a,b,1
    y = list(range(n))
    serial = max(E)
    layers = []
    tables = [Exact(Prefix(n, counts), n, 4, counts) for _ in range(depth)]
    for time in range(16):
        req = set()
        if time:
            # Choose a physical endpoint using the current output, not its image.
            target = rng.choice(list(tables[0].out.values()))[0]
            req.add(target)
            for e in rng.sample(sorted(E), 2):
                x,y0,w = E.pop(e)
                req.update((x,y0))
                serial += 1
                E[serial] = x,y0,1 << rng.randrange(3)
        start = len(layers)
        if time in (5,9,13):
            start = {5:2,9:1,13:0}[time]
            counts['suffix'] += 1
        for tab in tables[start:]:
            tab.clear()
        layers = layers[:start]
        p = {x:x for x in V}
        rows = E
        forest = {}
        for i,tab in enumerate(tables):
            current = project(rows,p)
            assert pairs(current) == pairs(project(E,p))
            verts = set(p.values())
            if i >= start:
                tree = [(j, j-1 if time%2 else rng.randrange(j)) for j in range(1,len(verts))]
                layer = Snapshot(verts, current, y, rng, counts, tree, LocalRooted)
                for x in rng.sample(range(len(verts)), max(1, len(verts)//3)):
                    layer.f.mark(x)
                layer.sync(verts,current,set(),initial=True)
                layers.append(layer)
            else:
                layer = layers[i]
                req = layer.sync(verts,current,req)
            layer.verify(project(E,p))
            p = {v:layer.rep[x] for v,x in p.items()}
            for x in layer.sides:
                forest[i,x] = (layer.V[x], layer.V[layer.f.par[x]])
            # One local sparsifier restart, without reinstalling the forest.
            if time == 7 and i == 0:
                tab.clear()
                counts['epochs'] += 1
            rows = tab.sync(rows,forest,layer.roots,install=i>=start)
            assert all(tab.pref.root(v) == p[v] for v in V)
            assert pairs(tab.projected) == pairs(project(E,p))
            counts['checks'] += 1


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    stats = Counter()
    for seed in range(6):
        exercise(130+seed,stats)
    print('4 levels', sorted(stats.items()))
    assert all(stats[k] for k in ('double','retired','evicted','exposed','intact_moves','epochs','suffix'))
