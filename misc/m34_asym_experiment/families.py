"""Two DAGs with a known maximum flow. All reported values are integral."""
from m34 import check, order, sweep, normalize, residual
from cuts import both
from bridge import bridge, series_flow, series_blocks


def hidden(k):
    # k branch points on each half of a backbone. One shared cheap exit per side.
    t = 6*k+5
    pairs = [(0, 1), (2*k, t)] + [(i, i+1) for i in range(1, 2*k)]
    cheap = set()
    for rev in (False, True):
        root = 2*k+1 + rev*(2*k+2)
        end = root+2*k+1
        def add(u, v, thin=False):
            def flip(x):
                if x == t:
                    return 0
                return 2*k+1-x if 1 <= x <= 2*k else x
            if thin:
                cheap.add(len(pairs))
            pairs.append((flip(v), flip(u)) if rev else (u, v))
        for i in range(1, k+1):
            add(i, root)
        prev = [root]
        for j in range(k):
            layer = [root+2*j+1, root+2*j+2]
            for u in prev:
                for v in layer:
                    add(u, v)
            prev = layer
        for u in prev:
            add(u, end)
        add(end, t, True)
    K = 1 << (64*(len(pairs)+1)-1).bit_length()
    assert K <= 2**k
    return t+1, [(u,v,1 if i in cheap else K)
                 for i,(u,v) in enumerate(pairs)], K


def hubs(h):
    w = h*h
    t = 2*w+1
    edges = [(0,i+1,1) for i in range(w)]+[(w+i+1,t,1) for i in range(w)]
    for i in range(w):
        for j in range(w if i<h else h):
            edges.append((i+1,w+j+1,1))
        if i>=h:
            edges.append((i+1,w+i+1,1))
    # Keep the two equal halves of the upper bound symmetric and dyadic.
    return t+1, edges, w


def diagnostics():
    for family, sizes in [(hidden,(16,32,64,128)), (hubs,(4,8,16,32))]:
        for k in sizes:
            n, raw, B = family(k)
            graph, _, K = normalize(n, residual(raw,[0]*len(raw)), B)
            ed = graph[:-1]
            seq = order(n, ed)
            tightened = both(n, ed)
            vals = [check(n, ed, sweep(n, g, seq, rev)[0])
                    for g in (ed,tightened) for rev in (False,True)]
            meet = check(n, ed, bridge(n,ed,seq,set(seq[:n//2])))
            print(family.__name__, k, 'm', len(ed), 'K', K, 'forward/reverse', *vals, 'bridge', meet)
            if family is hidden:
                assert max(vals[:2]) <= 3 and min(vals[2:]) >= K-2*k
            else:
                assert ed == tightened and meet >= K//2
                assert max(vals)*k <= 3*K
                if k >= 32:
                    assert max(vals) < K//8


def serial(h):
    n, g, B = hubs(h)
    return 2*n-1, g+[(u+n-1,v+n-1,c) for u,v,c in g], B


def all_prefixes():
    for h in (2,4,8):
        n,raw,B = serial(h)
        graph,_,K = normalize(n,residual(raw,[0]*len(raw)),B)
        ed = graph[:-1]
        seq = order(n,ed)
        assert both(n,ed) == ed
        best = max(check(n,ed,bridge(n,ed,seq,set(seq[:i]))) for i in range(1,n))
        assert best*h <= 3*K
        repaired = check(n,ed,series_flow(n,ed,seq))
        assert repaired >= K//2
        print('serial hubs', h, 'K', K, 'best among', n-1, 'prefixes', best, 'by block',repaired)


def twins(h):
    n, ed, B = serial(h)
    t = 2*n-3
    pairs = []
    for side in (0,1):
        def label(i):
            return 0 if not i else t if i == n-1 else i+side*(n-2)
        pairs.extend((label(u),label(v),c) for u,v,c in ed)
    return t+1,pairs,2*B


def two_copies():
    for h in (4,8,16):
        n,raw,B = twins(h)
        graph,_,K = normalize(n,residual(raw,[0]*len(raw)),B)
        ed = graph[:-1]
        seq = order(n,ed)
        assert len(list(series_blocks(n,ed,seq))) == 1
        got = check(n,ed,series_flow(n,ed,seq))
        assert got*h <= 3*K
        print('two copies',h,'K',K,'by block',got)


if __name__ == '__main__':
    diagnostics()
    all_prefixes()
    two_copies()
