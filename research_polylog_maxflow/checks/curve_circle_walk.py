"""Pack disjoint cycles of a fixed circle plus a perfect matching by batched walks."""
from collections import deque
from curve_block_stream import flatten,TooWide


def plan(B,h):
    # Asymptotic constants. Tiny tests use explicit parameters.
    a = B.bit_length()-1
    assert h>=2 and 4*h*h<=a
    length = ((a+h)//(h+1))<<28
    q = 1<<h
    H = q*length+2
    b = 12+2*(H-1).bit_length()
    w = (a-b+h)//(h+1)
    e = (h+1)*w+b-a
    assert w>=3*h and 0<=e<=h
    return w,e,length,1<<(a-b)


def boxes(mate,D):
    n = len(mate)
    B = n//D
    assert B>=D and n%2==0
    label = [i*B//n for i in range(n)]
    adj = [[] for _ in range(B)]
    for x,y in enumerate(mate):
        assert x!=y and mate[y]==x
        u,v = label[x],label[y]
        if u!=v:
            adj[u].append((v,x))
    return adj,label


def prune(adj,dead,D):
    loss = [sum(v in dead for v,x in row) for row in adj]
    todo = deque(u for u,c in enumerate(loss) if c>D//4 and u not in dead)
    while todo:
        u = todo.popleft()
        dead.add(u)
        for v,x in adj[u]:
            loss[v] += 1
            if loss[v]==D//4+1 and v not in dead:
                todo.append(v)


def live_edges(adj,mate,dead):
    start = {}
    for u,row in enumerate(adj):
        if u not in dead and u not in start:
            for v,x in row:
                if v not in dead and v not in start:
                    start[u] = v,x
                    start[v] = u,mate[x]
                    break
    host = [[(v,x) for v,x in row if v not in dead and start.get(u)!=(v,x)]
            if u not in dead else [] for u,row in enumerate(adj)]
    return host,start


def sample(host,start,mate,x,j,length,D,rng):
    # Even j goes forward. Odd j starts at its right end.
    u = x
    path = []
    if j==0 and u in start:
        u,e = start[u]
        path.append(e)
    for _ in range(length):
        k = rng.randrange(4*D)
        if k<len(host[u]):
            u,e = host[u][k]
            path.append(e)
    if j%2:
        return u,x,[mate[e] for e in reversed(path)]
    return x,u,path


def generate(mate,host,start,live,D,h,w,e,length,rng,budget,root_cap,stats):
    B = len(host)
    q,p = 1<<h,1<<w
    # Role-specific independent increments. The first increment labels groups.
    colors = {}
    zero = [0]*B
    groups = [[[] for _ in range(p if h>2 else p<<e)] for j in range(q//2)]
    for i in range(1,h):
        for j in range(0,q,1<<i):
            colors[i,j] = [rng.randrange(p<<e if i==h-1 else p) for _ in range(B)]
            if i==1:
                for x in live:
                    groups[j//2][colors[i,j][x]].append(x)
    for g in range(len(groups[0])):
        remaining = budget
        segments = []
        tables = []
        roots = []
        try:
            for j in range(q):
                anchors = groups[((j+1)//2)%(q//2)][g]
                if len(anchors)*p>remaining:
                    raise TooWide
                rows = []
                for a in anchors:
                    for _ in range(p):
                        x,y,path = sample(host,start,mate,a,j,length,D,rng)
                        rows.append((x,y,len(segments)))
                        segments.append(path)
                remaining -= len(rows)
                tables.append(rows)
            for i in range(1,h+1):
                new = []
                for j in range(0,len(tables),2):
                    a,b = j<<(i-1),((j+2)<<(i-1))%q
                    if i==h:
                        left = right = None
                    elif i==1:
                        # Every even endpoint was sampled from group g.
                        left = right = zero
                    else:
                        left,right = colors[i,a],colors[i,b]
                    rows = []
                    for row in merge(tables[j],tables[j+1],left,right):
                        if not remaining or (i==h and len(rows)>=root_cap):
                            raise TooWide
                        rows.append(row)
                        remaining -= 1
                    new.append(rows)
                tables = new
            roots = tables[0]
        except TooWide:
            stats['overflow'] += 1
            continue
        stats['rows'] += budget-remaining
        for x,y,tree in roots:
            assert x==y
            if x in start:
                yield [edge for idx in flatten(tree) for edge in segments[idx]]


def merge(left,right,lc,rc):
    by_key = {}
    for m,y,t in right:
        by_key.setdefault((m,rc[y] if rc is not None else y),[]).append((y,t))
    for x,m,s in left:
        for y,t in by_key.get((m,lc[x] if lc is not None else x),()):
            yield x,y,(s,t)


def erase(word,mate,label):
    # Implicit stays would pop length-one loops and leave this stack unchanged.
    root = label[word[0]]
    at = {root:0}
    stack = [root]
    route,best = [],[]
    for x in word:
        assert label[x]==stack[-1]
        y = label[mate[x]]
        route.append(x)
        if y in at:
            j = at[y]
            if len(route)-j>len(best) and (len(route)-j>2 or mate[route[j]]!=x):
                best = route[j:]
            del route[j:]
            while stack[-1]!=y:
                del at[stack.pop()]
        else:
            at[y] = len(stack)
            stack.append(y)
    assert stack==[root] and not route and best
    return best


def expand(c,mate,label):
    # Vertex order including each source of a matching edge and each arrival.
    result = []
    for i,x in enumerate(c):
        a = mate[c[i-1]]
        assert label[a]==label[x] and a!=x
        step = 1 if a<x else -1
        result.extend(range(a,x+step,step))
    return result


def pack(mate,rng,h=2,D=65536,params=None,rounds=None,target=None,budget=None):
    adj,label = boxes(mate,D)
    B = len(adj)
    w,e,length,mu = plan(B,h) if params is None else params
    H = (length<<h)+2
    if target is None:
        target = max(1,B//((1<<24)*H))
    if rounds is None:
        rounds = 256*(1+(target+mu//64-1)//(mu//64)+B.bit_length())
    if budget is None:
        budget = 256*B*(1<<h)
    dead = set()
    out = []
    stats = dict(overflow=0,rounds=0,rows=0,candidates=0,conflicts=0,pruned=0)
    for _ in range(rounds):
        before = len(dead)
        prune(adj,dead,D)
        stats['pruned'] += len(dead)-before
        live = [u for u in range(B) if u not in dead]
        host,start = live_edges(adj,mate,dead)
        if not start:
            break
        stats['rounds'] += 1
        for word in generate(mate,host,start,live,D,h,w,e,length,rng,budget,B,stats):
            stats['candidates'] += 1
            c = erase(word,mate,label)
            if (len(c)<<36)<H:
                continue
            touched = {label[x] for x in c}
            if touched.intersection(dead):
                stats['conflicts'] += 1
                continue
            dead.update(touched)
            out.append(expand(c,mate,label))
            if len(out)>=target:
                return out,stats
    return out,stats


def replacement(length,arcs,rng,**kw):
    """Adapter to curve_ring_batch.refine. Fresh endpoints are distinct."""
    if not arcs:
        return
    pos = sorted(x for pair in arcs for x in pair)
    index = {x:i for i,x in enumerate(pos)}
    assert len(index)==len(pos)
    mate = [None]*len(pos)
    chord = [None]*len(pos)
    for j,(x,y) in enumerate(arcs):
        a,b = index[x],index[y]
        mate[a],mate[b] = b,a
        chord[a],chord[b] = (-1-j,1),(-1-j,-1)
    tours,_ = pack(mate,rng,**kw)
    for c in tours:
        trail = []
        for i,v in enumerate(c):
            u = c[i-1]
            if mate[u]==v:
                # Matching edge and circle edge can be parallel. Matching
                # edges used by pack cross boxes, internal steps do not.
                B = len(pos)//kw.get('D',65536)
                if u*B//len(pos)!=v*B//len(pos):
                    trail.append(chord[u])
                    continue
            x,y = pos[u],pos[v]
            if abs(u-v)!=1 or x//length!=y//length:
                break
            if x<y:
                trail.extend((j,1) for j in range(x,y))
            else:
                trail.extend((j,-1) for j in range(x-1,y-1,-1))
        else:
            if len(trail)<=length//2:
                yield trail


def long_path(n,pairs,stop):
    adj = [[] for _ in range(n)]
    for e in range(stop):
        x,y = pairs[e]
        adj[x].append((y,e,1))
        adj[y].append((x,e,-1))
    seen = bytearray(n)
    for root in range(n):
        if seen[root]:
            continue
        stack = [root]
        seen[root] = 1
        path = []
        while stack:
            if len(stack)>=n//2:
                return stack,path
            x = stack[-1]
            while adj[x]:
                y,e,s = adj[x].pop()
                if not seen[y]:
                    stack.append(y)
                    seen[y] = 1
                    path.append((e,s))
                    break
            else:
                stack.pop()
                if path:
                    path.pop()
    return [],[]


def independent(n,pairs,rng,**kw):
    """Construct a path and a uniform perfect matching on a subset of its points."""
    if len(pairs)<48*n or n<16:
        return [],{}
    verts,path = long_path(n,pairs,32*n)
    pos = {x:i for i,x in enumerate(verts)}
    matched = {}
    for e in range(32*n,48*n):
        x,y = pairs[e]
        if x==y or x not in pos or y not in pos or x in matched or y in matched:
            continue
        matched[x] = y,e,1
        matched[y] = x,e,-1
        if len(matched)==2*(n//8):
            break
    else:
        return [],{}
    ports = [v for v in verts if v in matched]
    rank = {v:i for i,v in enumerate(ports)}
    mate = [rank[matched[v][0]] for v in ports]
    tours,stats = pack(mate,rng,**kw)
    out = []
    D = kw.get('D',65536)
    B = len(ports)//D
    for c in tours:
        trail = []
        for i,v in enumerate(c):
            u = c[i-1]
            if u*B//len(ports)!=v*B//len(ports):
                y,e,s = matched[ports[u]]
                assert y==ports[v]
                trail.append((e,s))
                continue
            assert abs(u-v)==1
            x,y = pos[ports[u]],pos[ports[v]]
            if x<y:
                trail.extend(path[x:y])
            else:
                trail.extend((j,-s) for j,s in reversed(path[y:x]))
        out.append(trail)
    if not out:
        return [],stats
    limit = 2*n//len(out)
    return [c for c in out if len(c)<=limit],stats
