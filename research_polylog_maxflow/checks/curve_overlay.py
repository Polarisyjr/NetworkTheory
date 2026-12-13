"""Build a bounded-congestion de Bruijn embedding using independent lazy walks."""
from collections import Counter
from curve_block_stream import stream,TooWide


def plan(a,h):
    w = (a+1+h)//(h+1)
    extra = (h+1)*w-(a+1)
    cuts = [j*w for j in range(h)]
    cuts[-1] += extra
    assert h>=2 and 0<=extra<w and cuts[-1]<=a
    return w,cuts


def trial(a,h,pairs,cap=256,limit=None):
    """The first 2N pairs are reversed open requests. All other layers have 2N edges."""
    w,cuts = plan(a,h)
    k = w<<h
    N = 1<<a
    assert len(pairs)==2*N*k
    layers = [range(i*2*N,(i+1)*2*N) for i in range(k)]
    blocks = [layers[i:i+w] for i in range(0,k,w)]
    z = {}
    if limit is None:
        limit = 1024*k
    loads = Counter()
    kept = {}
    try:
        for path in stream(a,pairs,blocks,cuts,z,cap):
            slot = path[0]
            if slot not in kept and all(loads[e]<limit for e in path[1:]):
                kept[slot] = path[1:]
                loads.update(path[1:])
    except TooWide:
        return {},dict(z,overflow=True)
    return kept,dict(z,overlap=max(loads.values(),default=0))


def reverse(path):
    return [(e,-s) for e,s in reversed(path)]


def build(n,edges,length,h,rounds,rng):
    adj = [[] for _ in range(n)]
    ports = []
    for e,(u,v,_) in enumerate(edges):
        for x,y,s in ((u,v,1),(v,u,-1)):
            adj[x].append((y,e,s))
            ports.append(x)
    a = (len(ports)-1).bit_length()
    N = 1<<a
    w,_ = plan(a,h)
    k = w<<h
    labels = [[] for _ in range(n)]
    for i,v in enumerate(ports):
        labels[v].append(i)
    def walk(x):
        for _ in range(128*a):
            v = ports[x%len(ports)]
            path = []
            for _ in range(length):
                if rng.getrandbits(1):
                    v,e,s = rng.choice(adj[v])
                    path.append((e,s))
            y = rng.choice(labels[v])+rng.getrandbits(1)*len(ports)
            if y<N:
                return y,path
        raise RuntimeError('failed endpoint sampling')
    table = [None]*(2*N)
    history = []
    for _ in range(rounds):
        pairs = []
        start,end = [],[]
        for e in range(2*N):
            u,l = walk(e//2)
            v,r = walk(e%N)
            pairs.append((v,u))
            start.append(l)
            end.append(reverse(r))
        middle = {}
        for e in range(2*N,2*N*k):
            u = rng.randrange(N)
            v,path = walk(u)
            pairs.append((u,v))
            middle[e] = path
        kept,z = trial(a,h,pairs)
        for e,route in kept.items():
            if table[e] is None:
                table[e] = start[e]+[f for j in route for f in middle[j]]+end[e]
        history.append((len(kept),table.count(None),z.get('overlap',0)))
        if history[-1][1]==0:
            break
    return table,history


def simplify(edges,table):
    ports = [x for u,v,_ in edges for x in (u,v)]
    out = []
    for e,walk in enumerate(table):
        if walk is None:
            out.append(None)
            continue
        stack = [ports[(e//2)%len(ports)]]
        seen = set(stack)
        path = []
        for f,s in walk:
            x,y,_ = edges[f]
            if s<0:
                x,y = y,x
            assert stack[-1]==x
            if y in seen:
                while stack[-1]!=y:
                    seen.remove(stack.pop())
                    path.pop()
            else:
                seen.add(y)
                stack.append(y)
                path.append((f,s))
        assert stack[-1]==ports[(e%(len(table)//2))%len(ports)]
        out.append(path)
    return out
