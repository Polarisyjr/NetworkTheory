"""Route prescribed pairs on independent directed edges via a shared sieve."""
from collections import Counter,defaultdict
from heapq import heapify,heappop,heappush
from curve_sieve import join,parameters,plan


def candidates(a,cuts,slots,layers,sizes):
    """A slot (x,y) needs a path x->y. It stands for a virtual edge y->x."""
    rows = [[(y,x,(j,)) for j,(x,y) in enumerate(slots)]]+layers
    assert len(rows)==1<<len(cuts) and cuts[0]==0 and cuts[-1]<=a
    sizes.append(sum(map(len,rows)))
    for bits in cuts[1:]:
        rows = [list(join(l,r,bits)) for l,r in zip(rows[::2],rows[1::2])]
        sizes.append(sum(map(len,rows)))
    for x,y,path in join(*rows,a):
        assert x==y
        yield path[0],path[1:]


def trim(stream,T,stats):
    """Each accepted slot gets one path. Only paths of low final load survive."""
    active = {}
    loads = Counter()
    found = 0
    for j,path in stream:
        found += 1
        if j not in active and sum(loads[e] for e in path)<=T:
            active[j] = path
            loads.update(path)
    kept = {j:path for j,path in active.items()
            if sum(loads[e]-1 for e in path)<=4*T}
    stats.update(found=found,accepted=len(active),kept=len(kept),
                 collisions=sum(x*(x-1) for x in loads.values()))
    return kept


def choose(groups,rng,limit,stats):
    """Try the first vacant group. On the first clash erase both options."""
    free = list(range(len(groups)))
    heapify(free)
    occupied = {}
    picked = {}
    stats.update(steps=0,erased=0)
    while free and stats['steps']<limit:
        i = heappop(free)
        stats['steps'] += 1
        path = rng.choice(groups[i])
        clash = next((occupied[e] for e in path if e in occupied),None)
        if clash is None:
            picked[i] = path
            for e in path:
                occupied[e] = i
        else:
            stats['erased'] += 1
            for e in picked.pop(clash):
                del occupied[e]
            heappush(free,i)
            heappush(free,clash)
    if free:
        return None
    return [picked[i] for i in range(len(groups))]


def simplify(edges,s,path,t):
    vertices = [s]
    seen = {s:0}
    kept = []
    for e in path:
        u,v = edges[e]
        assert vertices[-1]==u
        if v in seen:
            while vertices[-1]!=v:
                del seen[vertices.pop()]
                kept.pop()
        else:
            seen[v] = len(vertices)
            vertices.append(v)
            kept.append(e)
    assert vertices[-1]==t
    return tuple(kept)


def route(n,edges,requests,rng,settings=None):
    """1st/2nd quarter for adapters, remaining half for the common layers.
    Return None on failure, never misreporting an incomplete assignment.
    Small examples can specify (h,b,R,T,q) independently of the proof.
    """
    a = n.bit_length()-1
    N = 1<<a
    if settings is None:
        h,b,_ = parameters(a)
        R = (1<<16)*a
        T,q = R//(1<<16),R//32
    else:
        h,b,R,T,q = settings
    assert len(requests)<=n and R%2==0 and 1<=q<=R//2
    p,k = 1<<b,1<<h
    widths,cuts = plan(a+b,h,b)
    stats = dict(widths=widths,cuts=cuts)
    start,finish = defaultdict(list),defaultdict(list)
    f = len(edges)//4
    for e,(u,v) in enumerate(edges):
        if e<f and v<N:
            start[u].append(e)
        elif f<=e<2*f and u<N:
            finish[v].append(e)
    adapters = []
    for i,(s,t) in enumerate(requests):
        if min(len(start[s]),len(finish[t]))<R//2:
            return None,stats
        for _ in range(R//2):
            adapters.append((i,start[s].pop(),finish[t].pop()))
    adapters.extend([None]*(R*N-len(adapters)))
    rng.shuffle(adapters)
    slots = [(edges[z[1]][1],edges[z[2]][0]) if z is not None
             else (rng.randrange(N),rng.randrange(N)) for z in adapters]
    layers = [[] for _ in range(k-1)]
    used = 0
    for e in range(2*f,len(edges)):
        x,y = edges[e]
        if x<N and y<N:
            layers[used//(N*p)].append((x,y,(e,)))
            used += 1
            if used==N*p*(k-1):
                break
    if used<N*p*(k-1):
        return None,stats
    stats['sizes'] = []
    stream = candidates(a,cuts,slots,layers,stats['sizes'])
    kept = trim(stream,T,stats)
    groups = [[] for _ in requests]
    for j,path in kept.items():
        if adapters[j] is not None:
            i,e,f = adapters[j]
            groups[i].append((e,)+path+(f,))
    stats['minimum'] = min(map(len,groups),default=q)
    if stats['minimum']<q:
        return None,stats
    paths = choose([options[:q] for options in groups],rng,4*n,stats)
    if paths is None:
        return None,stats
    return [simplify(edges,s,path,t)
            for (s,t),path in zip(requests,paths)],stats


def close_chords(n,edges,rng,settings=None):
    """Select demands on the first n edges, with distinct tails and distinct heads."""
    tails,heads = set(),set()
    chords = []
    for j,(u,v) in enumerate(edges[:n]):
        if u!=v and u not in tails and v not in heads:
            tails.add(u)
            heads.add(v)
            chords.append(j)
            if len(chords)>=n//4:
                break
    if len(chords)<n//4:
        return None,{}
    requests = [(edges[j][1],edges[j][0]) for j in chords]
    paths,stats = route(n,edges[n:],requests,rng,settings)
    if paths is None:
        return None,stats
    return [(j,)+tuple(e+n for e in path) for j,path in zip(chords,paths)],stats
