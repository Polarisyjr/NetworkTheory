"""Random double occurrences. Pair the four ports without listing candidate walks."""
from math import isqrt


def adjacent(p,n):
    return (p+(1 if p%2 else -1))%(2*n)


def pair(p,mate,choice):
    x,s = divmod(p,2)
    y = mate[x]
    t = choice[min(x,y)]
    return (p^1) if t==0 else 2*y+(s^(t==1))


def circuits(mate,choice):
    n = len(mate)
    seen = bytearray(n)
    out = []
    for j in range(n):
        if seen[j]:
            continue
        p = 2*j+1
        c = []
        while True:
            e = p//2 if p%2 else (p//2-1)%n
            if seen[e]:
                assert p==2*j+1
                break
            seen[e] = 1
            c.append((e,1 if p%2 else -1))
            p = pair(adjacent(p,n),mate,choice)
        out.append(c)
    return out


def path_cycle(k,edges,alive):
    # Peel balls whose next layer adds at most one quarter. Keep edge IDs.
    adj = [[] for _ in range(k)]
    for i,(u,v) in enumerate(edges):
        if alive[i]:
            adj[u].append((v,i))
            adj[v].append((u,i))
    removed = set()
    for root in range(k):
        if root in removed:
            continue
        seen = {root:None}
        layer = [root]
        while layer:
            extra = []
            for u in layer:
                for v,i in adj[u]:
                    if v in removed or seen[u]==(v,i):
                        continue
                    if v not in seen:
                        seen[v] = u,i
                        extra.append(v)
                        continue
                    def chain(x):
                        rev = []
                        while seen[x] is not None:
                            x,j = seen[x]
                            rev.append(j)
                        return rev
                    a,b = chain(u),chain(v)
                    while a and b and a[-1]==b[-1]:
                        a.pop()
                        b.pop()
                    return a+[i]+b
            if 4*len(extra)<=len(seen)-len(extra):
                removed.update(seen)
                removed.difference_update(extra)
                break
            layer = extra
    return []


def close_block(chords,choice):
    if not chords:
        return 0
    if len(chords)<8:
        choice[chords[0][0]] = 1
        return 1
    pairs = sorted((x,i) for i,c in enumerate(chords) for x in c)
    edges = [(a[1],b[1]) for a,b in zip(pairs,pairs[1:])]
    alive = bytearray([1])*len(edges)
    remain = len(edges)
    count = 0
    while 2*remain>3*len(chords):
        cyc = path_cycle(len(chords),edges,alive)
        assert cyc
        ports = {}
        for i in cyc:
            assert alive[i]
            alive[i] = 0
            remain -= 1
            for j,side in ((i,1),(i+1,0)):
                x,v = pairs[j]
                ports.setdefault(v,[]).append((x,side))
        for v,((x,s),(y,t)) in ports.items():
            key = chords[v][0]
            kind = 0 if x==y else 1 if s!=t else 2
            assert key not in choice or choice[key]==kind
            choice[key] = kind
        count += 1
    return count


def window(n,width,reveal,finish=close_block):
    """Read the mate of a fresh position once. Keep at most width unresolved."""
    assert width>=0
    if width==0:
        assert finish is close_block
    limit = width
    width = max(width,1)
    size = max(2,isqrt(n//2*width))
    known = bytearray(n)
    choice = {}
    guaranteed = peak = 0
    for start in range(0,n,size):
        stop = min(start+size,n)
        keep = []
        overflow = False
        for x in range(start,stop):
            if known[x]:
                continue
            y = reveal(x)
            assert x<y and not known[y]
            known[x] = known[y] = 1
            if y<stop and len(keep)<width:
                if not limit:
                    choice[x] = 1
                keep.append((x,y))
            else:
                overflow |= y<stop
                choice[x] = 0
        peak = max(peak,min(limit,len(keep)))
        if not overflow or finish is close_block:
            guaranteed += finish(keep,choice)
        for x,_ in keep:
            choice.setdefault(x,0)
    return choice,guaranteed,peak


def diagram(n,pairs,rng):
    """Use iid outgoing buckets to generate a uniform word and retain doubletons."""
    buckets = [[] for _ in range(n)]
    for i,(x,_) in enumerate(pairs):
        buckets[x].append(i)
    word = [rng.randrange(n)]
    ids = []
    for _ in range(n-1):
        if not buckets[word[-1]]:
            return None
        ids.append(buckets[word[-1]].pop())
        word.append(pairs[ids[-1]][1])
    hits = [[] for _ in range(n)]
    for i,x in enumerate(word):
        hits[x].append(i)
    labels = [x for x in range(n) if len(hits[x])==2]
    k = n//8
    if not k or len(labels)<k:
        return None
    pos = sorted(j for x in labels[:k] for j in hits[x])
    where = {j:i for i,j in enumerate(pos)}
    mate = [where[sum(hits[word[j]])-j] for j in pos]
    return mate,pos,ids


def restore(data,choice):
    mate,pos,ids = data
    out = []
    for c in circuits(mate,choice):
        if any(j+1==len(mate) for j,s in c):
            continue
        trail = []
        for j,s in c:
            group = ids[pos[j]:pos[j+1]]
            trail.extend((e,s) for e in (group if s==1 else reversed(group)))
        out.append(trail)
    return out


def boxes(mate,k,d,rng):
    """Contract random consecutive boxes. Return the exact iid edges and positions."""
    assert len(mate)==2*k*d
    order = [(x,y) for x,y in enumerate(mate) if x<y]
    rng.shuffle(order)
    size = [0]*k
    for _ in mate:
        size[rng.randrange(k)] += 1
    label = [i for i,r in enumerate(size) for _ in range(r)]
    oriented = [(x,y) if rng.randrange(2) else (y,x) for x,y in order]
    return [(label[x],label[y]) for x,y in oriented],oriented


def lift_boxes(mate,oriented,cycles):
    choice = {}
    for c in cycles:
        ends = [oriented[j] if s==1 else oriented[j][::-1] for j,s in c]
        for i,(x,y) in enumerate(ends):
            prev,nxt = ends[i-1][1],ends[(i+1)%len(c)][0]
            assert prev!=x and nxt!=y
            key = min(x,y)
            assert key not in choice
            choice[key] = 1 if (prev<x)!=(nxt<y) else 2
    for x,y in enumerate(mate):
        if x<y:
            choice.setdefault(x,0)
    return choice


def via_boxes(chords,choice,rng,solve):
    """Called with all internal chords, not a prefix truncated at the buffer limit."""
    lo,hi = 0,len(chords)+1
    while lo+1<hi:
        mid = (lo+hi)//2
        if mid*(mid+1).bit_length()**2<=len(chords):
            lo = mid
        else:
            hi = mid
    k,d = lo,(lo+1).bit_length()**2
    if k<256:
        return close_block(chords,choice)
    selected = rng.sample(chords,k*d)
    pos = sorted(x for c in selected for x in c)
    index = {x:i for i,x in enumerate(pos)}
    mate = [None]*len(pos)
    for x,y in selected:
        mate[index[x]] = index[y]
        mate[index[y]] = index[x]
    pairs,where = boxes(mate,k,d,rng)
    cycles = []
    used = set()
    for c in solve(k,pairs):
        labels = {v for i,_ in c for v in pairs[i]}
        if used.isdisjoint(labels):
            used.update(labels)
            cycles.append(c)
    for x,t in lift_boxes(mate,where,cycles).items():
        choice[pos[x]] = t
    return len(cycles)


def simple_cycles(pairs,trails,limit):
    """For each short trail remove stack segments at repeated actual labels."""
    for trail in trails:
        if len(trail)>limit:
            continue
        j,s = trail[0]
        root = pairs[j][s<0]
        verts = [root]
        at = {root:0}
        stack = []
        for e,t in trail:
            a,b = pairs[e][::t]
            assert a==verts[-1]
            stack.append((e,t))
            if b in at:
                i = at[b]
                yield stack[i:]
                del stack[i:]
                while verts[-1]!=b:
                    del at[verts.pop()]
            else:
                at[b] = len(verts)
                verts.append(b)
        assert not stack and verts==[root]
