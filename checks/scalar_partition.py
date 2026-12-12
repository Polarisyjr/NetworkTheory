"""Scalar exact M151 recursion with independent early checks and height trimming.
Degree padding is implicit. Only averaging edge lists survive a decision.
"""
from collections import Counter
from itertools import groupby
from height_prune import Heights


def probe(n, d, steps, live, rng):
    # The denominator is (2*d)^len(steps). Preserve coordinates off R.

    x = [1 if rng.getrandbits(1) else -1 for _ in range(n)]
    for edges in steps:
        y = [2*d*z for z in x]
        for u,v in edges:
            t = x[u]-x[v]
            y[u] -= t
            y[v] += t
        x = y
    s = sum(x[v] for v in live)
    z = {v:len(live)*x[v]-s for v in live}
    return z,sum(a*a for a in z.values())


def sweep(z,Z,edges,d,den):
    # den is the inverse conductance threshold. Scan whole ties.
    side = 1 if 2*sum(x*x for x in z.values() if x>0)>=Z else -1
    order = sorted((u for u in z if side*z[u]>0),key=lambda u:-side*z[u])
    nbr = {v:[] for v in z}
    for u,v in edges:
        nbr[u].append(v)
        nbr[v].append(u)
    marked = set()
    best = cut = 0
    for a,group in groupby(order,key=lambda v:z[v]):
        if 8*len(z)*a*a < Z:
            break
        for u in group:
            cut += sum(-1 if v in marked else 1 for v in nbr[u])
            marked.add(u)
        if cut*den <= d*len(marked):
            best = len(marked)
    chosen = set(order[:best])
    assert 0 < 9*best <= 8*len(z) and 4*sum(z[i]**2 for i in chosen)>=Z
    return chosen


def check(n,d,steps,live,rng,reps,stats):
    den = len(live)*(2*d)**len(steps)
    for _ in range(reps):
        _,Z = probe(n,d,steps,live,rng)
        stats['checks'] += 1
        if 32*Z > den*den:
            stats['rejects'] += 1
            return False
    return True


def trim(n,d,edges,live,t,stats):
    if len(live)==n:
        return live
    V = sorted(live)
    index = {v:i for i,v in enumerate(V)}
    ext,E = [0]*len(V),[]
    for u,v in edges:
        if u in live and v in live:
            E.append((index[u],index[v]))
        elif u in live:
            ext[index[u]] += 1
        elif v in live:
            ext[index[v]] += 1
    b = 8*t
    assert 16*b*sum(ext)<=d*n
    p = Heights([d]*len(V),E,b,ext)
    p.audit()
    stats['trim_calls'] += 1
    stats['trimmed'] += len(live)-len(p.live)
    core = {V[i] for i in p.live}
    assert 2*len(core)>n
    assert sum((a in core)!=(v in core) for a,v in edges)<=sum(ext)
    return core


def node(n,d,edges,h,c,rng,stats):
    live = set(range(n))
    steps = []
    current = edges
    den = 512*h
    cap = (c+9)*h*49152*den*den
    for t in range(1,cap+1):
        z,Z = probe(n,d,steps,live,rng)
        energy = sum((z[u]-z[v])**2 for u,v in current)
        if 128*den*den*energy>=d*Z:
            steps.append(current)
            stats['averages'] += 1
        else:
            S = sweep(z,Z,current,d,den)
            live.difference_update(S)
            current = [(u,v) for u,v in current if u in live and v in live]
            stats['sweeps'] += 1
        stats['longest'] = max(stats['longest'],t)
        if 128*t*(n-len(live))>=n:
            stats['splits'] += 1
            return live,None
        if t==cap or (t&(t-1)==0 and check(n,d,steps,live,rng,
                                            12*((c+2)*h+t.bit_length()),stats)):
            stats['at_cap' if t==cap else 'accepted'] += 1
            return trim(n,d,edges,live,t,stats), (64*t+2)//3
    raise AssertionError('missing terminal branch')


def partition(vertices,pairs,d,N,rng,stats=None,c=8):
    """Same output format as rows.partition, with explicit scale and fresh bits.

    Each returned nontrivial block carries ceil(4/phi) for its actual t.
    In particular its parameter need not be at most 256.
    """
    assert c>=1 and N>=max(16,d,len(vertices),len(pairs)) and d>0 and d&(d-1)==0
    if stats is None:
        stats = Counter()
    names = sorted(vertices)
    index = {v:i for i,v in enumerate(names)}
    edges = [(index[u],index[v]) for u,v in pairs.values()]
    degrees = Counter(i for e in edges for i in e)
    assert all(u!=v for u,v in edges) and all(x<=d for x in degrees.values())
    h = (2*N-1).bit_length()
    todo = [(names,edges)]
    result = []
    total = 0
    while todo:
        V,E = todo.pop()
        n = len(V)
        if n<=1 or not E:
            result.extend(({v},1) for v in V)
            continue
        stats['nodes'] += 1
        S,b = node(n,d,E,h,c,rng,stats)
        if len(S)==n:
            assert b
            result.append((set(V),b))
            continue
        crossing = sum((u in S)!=(v in S) for u,v in E)
        assert S and 32*h*crossing<=d*min(len(S),n-len(S))
        total += crossing
        for part,ready in ((S,b),(set(range(n))-S,None)):
            if ready is not None:
                result.append(({V[i] for i in part},ready))
            else:
                slots = sorted(part)
                idx = {v:i for i,v in enumerate(slots)}
                sub = [(idx[u],idx[v]) for u,v in E if u in part and v in part]
                todo.append(([V[v] for v in slots],sub))
    assert 32*total<=len(names)*d
    stats['crossing'] += total
    return result
