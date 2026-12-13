"""Seeded independent cut, conservation, rounding and entropy checks (Python 3.8+)."""
from random import Random
from itertools import product
from math import log, exp
from fractions import Fraction as Q
from collections import Counter
from m34 import (check, div, normalize, residual, reference, recover, objective,
                 solve, split_oracle, order, sweep, round_circulation)
from cuts import interval, both, cut_oracle
from ladder import unpaired, two_orders
from bridge import bridge, joint_oracle, plan, series_oracle, series_flow


def cut(n, edges):
    return min(sum(c for u,v,c in edges if mask>>u&1 and not mask>>v&1)
               for mask in range(1,1<<(n-1),2))


def brute_bounds(n, edges, seq):
    result = []
    for u,v,c in edges:
        value = c
        if v in seq:
            start = seq.index(v)
            for j in range(start+1,len(seq)+1):
                subset = set(seq[start:j])
                if u not in subset:
                    value = min(value,sum(b for a,z,b in edges if a in subset and z not in subset))
        result.append((u,v,value))
    return result


def rounding(rng):
    for _ in range(500):
        n = rng.randrange(2,10)
        paths = []
        for _ in range(rng.randint(1,7)):
            vertices = rng.sample(range(n), rng.randint(1,n))
            z = rng.randint(-50,50)
            paths.extend((u,v,z) for u,v in zip(vertices,vertices[1:]+vertices[:1]))
        den = 1 << rng.randint(1,7)
        graph = [(u,v,max(0,(a+den-1)//den)) for u,v,a in paths]
        nums = [a for u,v,a in paths]
        out = round_circulation(n,graph,nums,den,37)
        assert all(a//den <= f <= -(-a//den) for f,a in zip(out,nums))
    for k in range(1,10):
        K = 1 << (k+8)
        H = K//32
        # A negative edge carrying flow from s to the intermediate vertex.
        ed = [(0,1,K),(1,0,K),(1,2,K),(2,0,K)]
        eps = Q(1,16*K*K)
        x = [H-eps,-eps,H,H]
        assert objective(ed,x,H)[0] <= -Q(len(ed),6)
        for B in (1,5,7,2**50+19):
            z = recover(3, ed,H,B,x)
            assert z[1] == 0 and z[-1] >= Q(B,32)
        assert recover(3,ed,H,7,[H,0,H,0]) is None
        assert recover(3,ed,H,7,[H+1,0,H,H]) is None
        assert recover(3,ed,H,7,[H-2*eps,-2*eps,H,H]) is None
        assert recover(3,ed,H,7,[H-Q(1,3),0,H-Q(1,3),H-Q(1,3)]) is None
    # Force oversupply even though each individual capacity is bounded by K.
    graph = [(0,1,256),(0,1,256),(1,0,256)]
    for oracle in (split_oracle,cut_oracle,joint_oracle,series_oracle,two_orders,unpaired):
        x = oracle(2,graph,8)
        assert x[-1] == 256 and sum(x[:-1]) == 256
        assert recover(2,graph,8,1,x)[-1] == 1
    # The chord attains the half-threshold here.
    ed = [(0,1,128),(1,0,128)]
    assert objective(ed,[64,64],128)[1] == -Q(2,12)
    print('signed rounding: 500 circulations, 36 leakage recoveries, malformed inputs')


def inspect_random(rng):
    stats = Counter()
    def probe(n, graph,H):
        x = reference(n,graph,H)
        if x is not None:
            j,l = objective(graph,x,H)
            assert j <= l <= -Q(len(graph),6)
            stats['threshold'] += 1
        return x
    for trial in range(400):
        n = rng.randint(2,8)
        edges = [(rng.randrange(n),rng.randrange(n),rng.randrange(17))
                 for _ in range(rng.randrange(25))]
        if trial%3 == 0:
            edges.extend((i,i+1,rng.randrange(1,100)) for i in range(n-1))
        seq = list(range(1,n-1))
        rng.shuffle(seq)
        assert interval(n,edges,seq) == brute_bounds(n,edges,seq)
        opt = cut(n,edges)
        assert cut(n,both(n,edges)) == opt
        stats['positive'] += opt>0
        for oracle in (probe,split_oracle,joint_oracle,series_oracle,two_orders,unpaired):
            result, counts = solve(n,edges,oracle)
            if result is None:
                assert oracle != probe
                stats[oracle.__name__+'_open'] += 1
                continue
            v,x,side = result
            assert v == opt and 0 in side and n-1 not in side
            assert all(0 <= a <= c and type(a) is int for (_,_,c),a in zip(edges,x))
            assert div(n,edges,x) == [v]+[0]*(n-2)+[-v]
            stats[oracle.__name__+'_ok'] += 1
            stats[oracle.__name__+'_reverse'] += counts['reverse_used']
    assert solve(2,[(0,1,1)],lambda *args:None)[0] is None
    # An adversarial first path must later be canceled for full value.
    graph = [(0,1,1),(0,2,1),(1,3,1),(1,4,1),(2,3,1),(3,5,1),(4,5,1)]
    result,cnt = solve(6,graph,reference)
    assert result[0] == 2 and cnt['reverse_used']>0
    print('random graphs: 400',sorted(stats.items()),'forced cancellation: passed')


def entropy(rng):
    hits = Counter()
    for case in range(300):
        w = rng.randint(2,5)
        depth = rng.randint(2,7)
        n = 2+w*depth
        seq = list(range(n))
        layers = [[0]]+[list(range(1+i*w,1+(i+1)*w)) for i in range(depth)]+[[n-1]]
        left = set(seq[:1+(depth//2)*w])
        # Construct an integral witness, then add asymmetric slack.
        flow = {e:0 for l,r in zip(layers,layers[1:]) for e in product(l,r)}
        A = 0
        for _ in range(24):
            path = [rng.choice(row) for row in layers]
            units = rng.randrange(50,500)
            A += units
            for e in zip(path,path[1:]):
                flow[e] += units
        ed = [(u,v,f+(0 if case%3==0 else rng.randrange(1,2000)))
              for (u,v),f in flow.items()]
        g = list(flow.values())
        assert check(n,ed,g) == A
        cross,inc,out = plan(n,ed,seq,left)
        assert sum(g[e] for e in cross)==A
        D = 0.0
        for v in seq:
            total = sum(ed[i][2] for i in out[v])
            carried = sum(g[i] for i in out[v])
            for i in out[v]:
                if g[i]:
                    D += (g[i]/A)*log((g[i]*total)/(carried*ed[i][2]))
        got = check(n,ed,bridge(n,ed,seq,left))
        assert 2*got+len(ed)+1e-7 >= A*exp(-D-1)
        if D<=1.0:
            hits['small_D'] += 1
        hits['tested'] += 1
    print('layered entropy inequality:', sorted(hits.items()))


def exhaustive():
    # Every simple directed graph on four labeled vertices, both directions allowed.
    n=4
    all_edges = [(u,v,1) for u in range(n) for v in range(n) if u!=v]
    positive = solved = 0
    for mask in range(1<<len(all_edges)):
        edges = [e for i,e in enumerate(all_edges) if mask>>i&1]
        v = cut(n,edges)
        positive += bool(v)
        result,_ = solve(n,edges,reference)
        assert result[0]==v
        seq = order(n,edges)
        assert check(n,edges,series_flow(n,edges,seq)) <= v
        for left in ({0},{0,1},{0,2},{0,1,2}):
            x = bridge(n,edges,seq,left)
            assert check(n,edges,x) <= v
        if v:
            graph,_,K = normalize(n,residual(edges,[0]*len(edges)),v)
            got = joint_oracle(n,graph,K//32)
            if got is not None:
                assert objective(graph,got,K//32)[1] <= -Q(len(graph),6)
                solved += 1
    print('all 4096 unit digraphs, positive',positive,'joint threshold at B=opt',solved)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    rng = Random(340027)
    rounding(rng)
    inspect_random(rng)
    entropy(rng)
    exhaustive()
