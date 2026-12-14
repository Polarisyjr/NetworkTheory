"""Integer verification of cancellations through deleted edges and retained segments."""
from collections import Counter
from fractions import Fraction
from random import Random
from curve_cycle_chain import adjacency, add, shortest, rev, length, ends, gain


def cycles(g):
    adj = adjacency(g,g)

    def visit(r,x,seen,path):
        for i in adj[x]:
            y = ends(g,i)[1]
            if y == r:
                if (not path and i > 0) or (path and path[0] < -i):
                    yield path + [i]
            elif y > r and y not in seen:
                yield from visit(r,y,seen | {y},path+[i])
    for r in sorted(adj):
        yield from visit(r,r,{r},[])


def runs(c,removed):
    if not any(abs(j) in removed for j in c):
        return [c]
    i = next(k for k,j in enumerate(c) if abs(j) in removed)
    w = []
    segments = []
    for j in c[i+1:] + c[:i+1]:
        if abs(j) in removed:
            if w:
                segments.append(w)
                w = []
        else:
            w.append(j)
    return segments


def flow(w):
    x = Counter()
    add(x,w,1)
    return x


def div(g,x):
    b = Counter()
    for j,v in x.items():
        if v:
            u,w,_ = g[j]
            b[u] += v
            b[w] -= v
    return b


def trial(seed):
    rng = Random(seed)
    n = 8
    edges = [(x,(x+1)%n) for x in range(n)]
    edges += [tuple(rng.sample(range(n),2)) for _ in range(5)]
    g = {j:(a,b,rng.choice((1,2,4,8,16))) for j,(a,b) in enumerate(edges,1)}
    # One old spanning tree; its exact cost bound suffices for testing the split.
    tree = set(range(1,n))
    basis = {}
    for j in set(g)-tree:
        u,v,_ = g[j]
        basis[j] = [j]+shortest(adjacency(g,tree),g,v,u)
    k0 = max(Fraction(length(g,w),g[j][2]) for j,w in basis.items())
    old = adjacency(g,g)
    deleted = set(rng.sample(list(g),rng.randint(2,5)))
    inserted = {j:(*rng.sample(range(n),2),rng.choice((1,4,32)))
                for j in range(20,24)}
    now = {j:e for j,e in g.items() if j not in deleted}
    now.update(inserted)
    gradients = {j:rng.randint(-30,30) for j in now}
    hits = count = 0
    for c in cycles(now):
        z = Counter()
        compressed = []
        intact = []
        for j in c:
            if abs(j) in inserted:
                compressed.append(([j],1))
        if not any(abs(j) in inserted for j in c):
            add(z,c,1)
        else:
            for segment in runs(c,inserted):
                a,b = ends(g,segment[0])[0],ends(g,segment[-1])[1]
                path = shortest(old,g,a,b)
                assert length(g,path) <= length(g,segment)
                add(z,segment,1)
                add(z,path,-1)
                # Extra subdivisions of the virtual trees are unnecessary for the
                # divergence test. Split this tree path only at removed edges.
                cur = []
                for j in path+[0]:
                    if not j or abs(j) in deleted:
                        if cur:
                            compressed.append((cur,1))
                            cur = []
                        if j:
                            compressed.append(([j],1))
                            hits += 1
                    else:
                        cur.append(j)
        assert not any(div(g,z).values())
        for j,w in basis.items():
            if not z[j]:
                continue
            if not any(abs(i) in deleted for i in w):
                intact.append((w,z[j]))
                continue
            compressed.extend((p,z[j]) for p in runs(w,deleted))
            compressed.extend(([i],z[j]) for i in w if abs(i) in deleted)
        erased = Counter()
        restored = Counter()
        terminal = Counter()
        cost = score = 0
        for w,x in compressed:
            if len(w)==1 and abs(w[0]) in deleted:
                add(erased,w,x)
                continue
            assert not any(abs(i) in deleted for i in w)
            terminal[ends(now,w[0])[0]] += x
            terminal[ends(now,w[-1])[1]] -= x
            add(restored,w,x)
            score += gain(gradients,w)*x
            cost += length(now,w)*abs(x)
        assert not any(erased.values()) and not any(terminal.values())
        for w,x in intact:
            add(restored,w,x)
            score += gain(gradients,w)*x
            cost += length(now,w)*abs(x)
        assert all(restored[j] == flow(c)[j] for j in now)
        assert score == gain(gradients,c)
        assert cost <= (2*k0+2)*length(now,c)
        count += 1
    return count,hits


if __name__ == '__main__':
    results = [trial(s) for s in range(60)]
    print("graphs", len(results), "current cycles", sum(k for k,h in results),
          "deleted-edge traversals in reference paths", sum(h for k,h in results))
    print("exact cancellations, compressed balance, lengths and gains passed")
