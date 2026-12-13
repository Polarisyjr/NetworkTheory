"""Coordinate two joins. The outer suffixes are read only after path selection."""
from collections import defaultdict
from curve_forest_pack import build
from curve_prefix_pack import closed,expand,select


def shape(n,d,u,T):
    D = d*u
    assert 1<=T<=D
    f = max(1,D//T)
    r = D**3//(f*f)
    return u,f,r,n//(2*u*f*r)


def prepare(n,pairs,layout):
    u,f,r,S = layout
    half = len(pairs)//2
    K = f*r*S
    assert u*K<=n and S>=1
    tree = build(n,pairs,half,1,u-1,K)
    if tree is None:
        raise ValueError("depleted tree")
    parent,_,hubs = tree
    # The builder chooses roots outside its arm labels. Label them by order.
    for h,x in enumerate(x for x in parent if parent[x] is None):
        hubs[x] = h
    labels = {}
    layers = [[] for _ in range(4)]
    for i in range(half,len(pairs)):
        a,b = pairs[i]
        if a in hubs and b in hubs:
            v,w = labels[i] = hubs[a],hubs[b]
            t = (i-half)%4
            # Outer endpoint fields contain the fine prefix only.
            layers[t].append((v//S if t==0 else v,w//S if t==3 else w,i))
    return parent,labels,layers


def wedges(layers,r,S,left,blind):
    # Match x -> a -> b or b -> c -> y by the intermediate hub
    # and the common first digit. Store b and the fine outer prefix.
    by_key = defaultdict(list)
    outer,inner = (layers[0],layers[1]) if left else (layers[3],layers[2])
    for v,w,e in outer:
        tag,mid = (v,w) if left else (w,v)
        by_key[mid,tag//r].append((tag,e))
    for v,w,e in inner:
        mid,b = (v,w) if left else (w,v)
        options = by_key[mid,b//(r*S)]
        if blind:
            if not options:
                continue
            take = [options.pop()]
        else:
            take = options
        for tag,j in take:
            yield (b,tag),((j,e) if left else (e,j))


def choose(layers,r,S,rng,blind=False):
    """Random greedy on implicit Cartesian products, with indexed deletion."""
    rank = {}
    pool = []
    incident = defaultdict(list)
    queried = 0
    for side in (0,1):
        for key,(a,b) in wedges(layers,r,S,side==0,blind):
            queried += 1
            if key not in rank:
                if side:
                    continue
                rank[key] = len(pool)
                pool.extend([[],[]])
            pos = rank[key]+side
            row = pool[pos]
            w = [pos,len(row),a,b]
            row.append(w)
            incident[a].append(w)
            incident[b].append(w)
    size = 1
    while size<len(rank):
        size *= 2
    tree = [0]*(2*size)
    for i in range(len(rank)):
        tree[size+i] = len(pool[2*i])*len(pool[2*i+1])
    for i in reversed(range(1,size)):
        tree[i] = tree[2*i]+tree[2*i+1]
    initial = tree[1]
    paths = []
    while tree[1]:
        j = rng.randrange(tree[1])
        i = 1
        while i<size:
            i *= 2
            if j>=tree[i]:
                j -= tree[i]
                i += 1
        k = 2*(i-size)
        x,y = divmod(j,len(pool[k+1]))
        path = tuple(pool[k][x][2:]+pool[k+1][y][2:])
        paths.append(path)
        for e in path:
            for w in incident.pop(e):
                pos,index = w[:2]
                if index<0:
                    continue
                row = pool[pos]
                row[index] = row[-1]
                row[index][1] = index
                row.pop()
                w[1] = -1
                loss = len(pool[pos^1])
                i = size+pos//2
                while i and loss:
                    tree[i] -= loss
                    i //= 2
    return paths,(queried,initial,len(paths))


def finish(pairs,data,paths,rng):
    parent,labels,layers = data
    rows = [(labels[p[0]][0],labels[p[-1]][1],[(e,1) for e in p]) for p in paths]
    proposals = closed(rows)
    packed = select(proposals,labels,rng)
    cycles = [c for p in packed for c in expand(pairs,parent,p)]
    return cycles,(len(proposals),len(packed))


def repeat(n,pairs,schedule,rng,blind=False):
    """(layer density, radix) per block, followed by (density,1).
    The schedule uses an integer number of edges per label per layer.
    No forest. All chords remain distinct until the final split.
    """
    base = 1
    for _,r in schedule:
        base *= r
    K = n//base*base
    assert K and schedule[-1][1]==1
    groups = {0:[(x,y,[(i,1)]) for i,(x,y) in enumerate(pairs)
                 if x<K and y<K]}
    width = K
    counts = []
    for p,r in schedule[:-1]:
        assert width%r==0
        S = width//r
        out = defaultdict(list)
        num = query = cand = kept = 0
        for row in groups.values():
            if len(row)<4*p*width:
                continue
            num += 1
            layers = [[] for _ in range(4)]
            for i,(x,y,_) in enumerate(row[:4*p*width]):
                k = i%4
                layers[k].append((x//S if not k else x,y//S if k==3 else y,i))
            selected,stat = choose(layers,r,S,rng,blind)
            query += stat[0]
            cand += stat[1]
            kept += stat[2]
            for ids in selected:
                a,b,c,d = (row[i] for i in ids)
                assert a[1]==b[0] and b[1]==c[0] and c[1]==d[0]
                assert a[0]//S==d[1]//S
                out[a[0]//S].append((a[0],d[1],a[2]+b[2]+c[2]+d[2]))
        counts.append((num,query,cand,kept))
        groups,width = out,S
    p = schedule[-1][0]
    quota = p*width
    end = [z for row in groups.values() if len(row)>=quota for z in row[:quota]]
    proposals = closed(end)
    parent = dict.fromkeys(range(K))
    cycles = [c for path in proposals for c in expand(pairs,parent,path)]
    return cycles,counts,len(end)//quota,len(proposals)
