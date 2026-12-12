"""M131. Materialize the triangle chain and two classes of pendant.
Use multiplicities for the other pendants. No cone oracle is run."""
from itertools import product
from collections import Counter
from local_rooted import LocalRooted


def ceilpow(x):
    return 1 << (x-1).bit_length()


def run(d, r=0):
    k, P0 = d**8, d**18
    n = [k**(d-i)*(k*P0)**2 for i in range(d+1)]
    j = [u//(k*P0) for u in n[:-1]]
    count = [n[0]//(2*d)] + [u//1024 for u in j]
    beta = 4*d
    q = [n[0]**2*d**i for i in range(d+1)]
    p, P, T, H = [], [], [], []
    last = d+1
    for i in range(d):
        size = count[i] + 2*last + 1 - i
        edges = (d+2)*count[i] + (3+2*d)*last-i+r
        assert edges+size <= n[i] and j[i] < edges
        if not i:
            assert 2*(size+edges) > n[i]
        D = 4*(2*size*(edges+1)*beta*q[-1]).bit_length()
        p.append(edges)
        P.append(8*(6+32*(4*edges).bit_length()*D)*D)
        T.append((P[i]*edges+j[i]-1)//j[i])
        H.append(ceilpow(2*T[i]))
        assert H[i] <= n[0] and H[i]*j[i] <= 8*P[i]*p[i]
    small = [beta*q[0]//h for h in H]
    assert 4*sum(small) <= q[0]
    top = 2*q[0]+sum(small)
    assert top >= p[0]
    # Labels of helpers and representative leaves follow the spine.
    heavy, light = 2*last+1, 2*last+2
    graph = {}
    for t, w in enumerate(q):
        a = last+1+t
        graph['sp', t] = (t, t+1, w)
        for side, v, cost in [('l', t, w), ('r', t+1, beta*w)]:
            graph[side, t] = (v, a, cost)
            for u, h in enumerate(H):
                graph[side, t, u] = (v, a, beta*w//h)
    special = range(light+1, light+r+1)
    control = range(light+r+1, light+2*r+1)
    for v in special:
        graph['flip', v] = (0, v, n[0]//H[0])
    for v in (heavy, light, *special, *control):
        for u, w in enumerate([n[0]//h for h in H]+[n[0], 1]):
            graph[v, u] = (last, v, w)
    assert all(w > 0 and not w & (w-1) for _, _, w in graph.values())
    for i in range(d):
        ids = [('sp', t) for t in range(i, last)]
        ids += [('l' if t <= i else 'r', t, i) for t in range(last)]
        ids += [(heavy, d), (light, i)]
        if not i:
            ids += [('flip', v) for v in special]+[(v, 0) for v in control]
        if i == 1:
            ids += [(v, d) for v in (*special, *control)]
        names = sorted({v for a, b, w in graph.values() for v in (a, b)})
        pos = {v: t for t, v in enumerate(names)}
        G = {s: (pos[a], pos[b], w) for s, (a, b, w) in graph.items()}
        tree = [G[s][:2] for s in ids]
        f = LocalRooted(len(names), tree, G.values())
        assert len(f.order) == len(names) == len(tree)+1
        assert p[i] == len(G)+(count[i]-2-(2*r if i < 2 else 0))*(d+2)
        exceptions = set()
        for s in ids:
            a, b, w = G[s]
            u = f.cap[a if f.par[a] == b else b]
            if u > T[i]*w:
                assert H[i]*w <= u <= 2*H[i]*w
                exceptions.add(s)
            else:
                assert 4*u <= P[i]*w
        regular = {(heavy, d)}
        if i == 1:
            regular |= {(v, d) for v in (*special, *control)}
        assert exceptions == set(ids[last-i:])-regular
        z = last+count[i+1]
        assert 512*z <= j[i] and 8*H[i]*z <= P[i]*p[i]
        first = ('r', i+1, i)
        assert f.cap[pos[i+2]] < f.cap[pos[i+1]]
        for s in [first]+[s for s in ids if s != first and s in exceptions]:
            for v in G[s][:2]:
                f.mark(v)
        rep = {v: names[f.rep[pos[v]]] for v in names}
        moved = {heavy: last, i+1: 0}
        if i == 0 and r:
            for t in range(1, last+1):
                X = {names[h] for h in f.post[pos[t]]}
                R = {names[h] for h in f.roots}
                assert len(R-X) >= r and len(R & X) >= r
                assert set(special).isdisjoint(X) and last in X
            assert 2*top >= p[0]+f.width({pos[0]}, f.G)
        if i == 1:
            moved.update({v: last for v in (*special, *control)})
            assert all(f.par[pos[v]] == pos[last] and pos[v] not in f.cut
                       for v in special)
        assert all(rep[v] == moved.get(v, v) for v in names)
        assert set(names)-{names[t] for t in f.roots} == moved.keys()
        assert f.width({pos[0]}, f.G) >= top*d**i
        # A fresh representative of each pendant class for the next step.
        projected = {s: (rep[a], rep[b], w) for s, (a, b, w) in graph.items()
                     if rep[a] != rep[b]}
        if i+1 < d:
            projected.update({(heavy, u): (last, heavy, w)
                              for (a, *tail), (_, _, w) in graph.items()
                              if a == light for u in tail})
        graph = projected
    # Only s-t cuts can carry demand. Pendant leaves can stay with t.
    merged = Counter()
    for a, b, w in graph.values():
        merged[a,b] += w
    costs = []
    for side in product([False, True], repeat=last):
        X = {0} | {last+1+t for t, inside in enumerate(side) if inside}
        costs.append(sum(w for (a, b), w in merged.items() if (a in X) != (b in X)))
    assert min(costs) == top*d**d+r*(n[0]//H[0])
    if d >= 8:
        assert n[0] <= (d**d)**16
    if r:
        print('padded depth', d, 'source-sink tree cuts', last,
              'guaranteed auxiliary crossings per cut', r)
        return
    print('depth', d, 'terminal/top', min(costs)//top, 'cuts', len(costs),
          'max exception fraction <= 1/512')


for depth in (4, 8, 16):
    run(depth)

for depth in (4, 8):
    run(depth, depth**2+1)
