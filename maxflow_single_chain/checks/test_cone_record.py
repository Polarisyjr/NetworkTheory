"""Verify emitted ranked records without a heap. Tiny graphs only."""
from collections import Counter
from copy import deepcopy
from random import Random
from cones import cones, loads, ranked_parameters


def verify(n, edges, w, tree, records):
    p = len(edges)
    D, b, bound = ranked_parameters(n, edges)
    M = max(c for _,_,c in edges)
    unit = M*sum(w)
    length = [(p*w[e]+sum(w))*(M//c) for e,(_,_,c) in enumerate(edges)]
    assert D%4 == 0 and n*(p+1)*M < (1 << (D//4))*min(c for _,_,c in edges)
    H = b.bit_length()
    it = iter(records)
    used = set()
    totals = Counter()

    def rank(v):
        assert unit <= v <= 4*p*unit
        return (v//unit).bit_length()-1

    def check_pred(V, root, ids, order, d, parent, offset):
        assert order[0] == root and len(order) == len(V)
        assert set(order) == set(d) == V and set(parent) == V-{root}
        assert d[root] == 0
        done = {root}
        for v in order[1:]:
            u,e = parent[v]
            assert u in done and e in ids and {u,v} == set(edges[e][:2])
            assert d[v] == d[u]+length[e]+offset[u]-offset[v] >= d[u]
            done.add(v)

    def visit(V, root, ids, k):
        if len(V) == 1:
            assert V == {root} and not ids
            return {root:0}
        assert k > 0
        rec = next(it, None)
        assert rec is not None and rec['root'] == root
        d, par, order = rec['dist'], rec['parent'], rec['order']
        check_pred(V,root,ids,order,d,par,dict.fromkeys(V,0))
        R, r = max(d.values()),rec['r']
        assert R > 0 and R <= r and 2*r < 3*R
        mass = Counter()
        for e in ids:
            u,v,c = edges[e]
            assert abs(d[u]-d[v]) <= length[e]
            mass[u] += c*length[e]
            mass[v] += c*length[e]
        B = sum(mass.values())
        top = rank(B)
        assert top+1 < 1 << H
        parts, links, searches = rec['parts'], rec['bridges'], rec['searches']
        assert len(parts) == len(links)+1 == len(searches)+1
        assert len(parts) > 1 and all(parts) and sum(map(len,parts)) == len(V)
        tag = {v:i for i,S in enumerate(parts) for v in S}
        assert set(tag) == V
        rows = [set() for _ in parts]
        bill = Counter()
        for e in ids:
            u,v,c = edges[e]
            if tag[u] == tag[v]:
                rows[tag[u]].add(e)
            else:
                bill[min(tag[u],tag[v])] += c
        assert parts[0] == {v for v in V if 3*d[v] <= r}
        assert R*bill[0] <= 3*B
        roots = [root]
        free = V-parts[0]
        for i,(link,search) in enumerate(zip(links,searches),1):
            seq,red,pred = search
            x = seq[0]
            roots.append(x)
            a,e = par[x]
            assert a in parts[0] and e == link and e in tree and e not in used
            used.add(e)
            S = parts[i]
            check_pred(S,x,ids,seq,red,pred,d)
            assert 4*D*max(red.values()) < R
            # Recompute all reduced distances on the remaining induced graph.
            arcs = [(a,b,length[e]+d[a]-d[b]) for e in ids for u,v,c in [edges[e]]
                    if u in free and v in free for a,b in ((u,v),(v,u))]
            best = {x:0}
            for _ in range(len(free)-1):
                for u,v,z in arcs:
                    if u in best and (v not in best or best[u]+z < best[v]):
                        best[v] = best[u]+z
            assert red == {v:t for v,t in best.items() if t <= max(red.values())}
            # Sweep only breakpoints. Unreachable vertices enter at sentinel R.
            ticks = {v:min(R,4*D*best.get(v,R)) for v in free}
            events = sorted(set(ticks.values()) | {R})
            area = Counter()
            accepted = None
            for start,end in zip(events,events[1:]):
                ball = {v for v in free if ticks[v] <= start}
                vol = sum(mass[v] for v in ball)
                cut = sum(edges[e][2] for e in ids for u,v in [edges[e][:2]]
                          if u in free and v in free and ((u in ball) != (v in ball)))
                level = rank(vol)
                g = 1 << ((top+1-level).bit_length()-1)
                area[level] += cut*(end-start)
                assert area[level] <= 8*D*vol
                if accepted is None and R*cut <= 16*D*H*g*vol:
                    accepted = ball,cut
            assert accepted == (S,bill[i])
            free -= S
            assert all(par[v][0] in free|parts[0] for v in free)
            totals['ties'] += sum(red[u] == red[v] for v,(u,_) in pred.items())
            totals['bridges'] += 1
        assert not free
        path = {}
        for i,S in enumerate(parts):
            child = visit(S,roots[i],rows[i],k-1)
            extra = 0 if i == 0 else length[links[i-1]]+path[par[roots[i]][0]]
            for v in S:
                path[v] = extra+child[v]
                assert 0 <= D*(path[v]-d[v]) <= k*R
        for e in ids:
            u,v,c = edges[e]
            if tag[u] != tag[v]:
                assert path[u]+path[v] <= 4*R
                totals['walk'] += c*(path[u]+path[v])
                totals['separated'] += 4*R*c
        return path

    visit(set(range(n)),0,set(range(p)),D)
    assert next(it, None) is None and used == set(tree) and len(tree) == n-1
    cap = loads(n,edges,tree)
    for e in tree:
        side = {edges[e][0]}
        for _ in range(n-1):
            for j in tree:
                a,b,_ = edges[j]
                if j != e and (a in side or b in side):
                    side.update((a,b))
        assert edges[e][1] not in side
        assert cap[e] == sum(c for a,b,c in edges if (a in side) != (b in side))
    assert sum(length[e]*cap[e] for e in tree) <= totals['walk']
    assert totals['walk'] <= totals['separated'] <= bound*p*unit
    return totals


def main():
    rng = Random(231)
    stats = Counter()
    cases = [(6,[(i,i+1,1) for i in range(5)]),
             (65,[(0,i,1) for i in range(1,65)] + [(0,3,1)]*1024 +
              [(i,i+1,1 << 40) for i in range(1,64)])]
    for n in range(2,24):
        for _ in range(4):
            g = [(rng.randrange(i),i,1 << rng.randrange(24)) for i in range(1,n)]
            g += [(*rng.sample(range(n),2),1 << rng.randrange(24)) for _ in range(n)]
            cases.append((n,g))
    for j,(n,g) in enumerate(cases):
        w = [1 if j < 2 else rng.randrange(1,10000) for _ in g]
        data = []
        tree,counts = cones(n,g,w,ranked=True,record=data.append)
        assert (tree,counts) == cones(n,g,w,ranked=True)
        s = verify(n,g,w,tree,data)
        assert s['separated'] == counts['separated']
        stats.update(s)
        stats['nodes'] += len(data)
        if j == 0:
            for what in ('bridge','distance','zero arc','missing','duplicate'):
                bad = deepcopy(data)
                if what == 'bridge':
                    bad[0]['bridges'] = (-1,)
                if what == 'distance':
                    bad[0]['dist'][1] += 1
                if what == 'zero arc':
                    seq,red,pred = bad[0]['searches'][0]
                    pred[seq[-1]] = seq[-1],0
                if what == 'missing':
                    bad.pop()
                if what == 'duplicate':
                    bad.append(bad[0])
                try:
                    verify(n,g,w,tree,bad)
                except AssertionError:
                    stats['rejected'] += 1
                else:
                    raise AssertionError(what)
    assert stats['ties'] > 0 and stats['rejected'] == 5
    print('graphs, splits, bridges, zero arcs, corruptions rejected',
          len(cases), *(stats[k] for k in ('nodes','bridges','ties','rejected')))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
