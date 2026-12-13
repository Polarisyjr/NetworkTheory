"""Rewire disjoint old rings using a single batch of internal contacts."""
from curve_chord_switch import path_cycle


def short_pack(vertices,edges,want):
    alive = bytearray([1])*len(edges)
    for _ in range(want):
        cyc = path_cycle(vertices,edges,alive)
        if not cyc:
            return
        for e in cyc:
            assert alive[e]
            alive[e] = 0
        yield cyc


def order_cycle(edges,ids):
    # path_cycle returns an edge set. Retain multigraph loop/edge identities.
    adj = {}
    for e in ids:
        u,v = edges[e]
        adj.setdefault(u,[]).append((e,v,1))
        adj.setdefault(v,[]).append((e,u,-1))
    start = x = edges[ids[0]][0]
    prev = None
    out = []
    while True:
        assert len(adj[x])==2
        e,x,s = next(row for row in adj[x] if row[0]!=prev)
        prev = e
        out.append((e,s))
        if x==start:
            assert len(out)==len(ids)
            return out


def ports(length,pairs):
    # Two distinct positions per numbered edge, including duplicate endpoints.
    groups = {}
    for j,edge in enumerate(pairs):
        for side,x in enumerate(edge):
            groups.setdefault(x//length,[]).append((x,2*j+side))
    for g,bucket in groups.items():
        bucket.sort()
        for a,(x,i) in enumerate(bucket):
            y,k = bucket[(a+1)%len(bucket)]
            delta = y-x+length*(a==len(bucket)-1)
            yield i,k,g,x,delta


def physical(length,pairs,want,cut=None,stitch=False):
    """Old edge x goes from x to its successor. New edge e is encoded as -1-e."""
    gaps = list(ports(length,pairs))
    if stitch:
        assert cut is not None and cut<length
        gaps.sort(key=lambda z:(z[2],z[3],z[0]))
        # Length+1 marks a virtual gap. Such cycles fail the size test
        # before expansion, even when only a single path has ports.
        for a,(i,k,g,x,d) in enumerate(gaps):
            if x%length+d>=length:
                gaps[a] = i,gaps[(a+1)%len(gaps)][0],g,x,length+1
    m = len(pairs)
    edges = [(2*j,2*j+1) for j in range(m)]+[(i,k) for i,k,*_ in gaps]
    for cyc in short_pack(2*m,edges,want):
        if not any(e<m for e in cyc):
            continue
        size = sum(1 if e<m else gaps[e-m][-1] for e in cyc)
        if cut is not None and size>cut:
            continue
        trail = []
        for e,s in order_cycle(edges,cyc):
            if e<m:
                trail.append((-1-e,s))
                continue
            _,_,g,x,d = gaps[e-m]
            it = range(d) if s>0 else reversed(range(d))
            trail.extend((g*length+(x+h)%length,s) for h in it)
        assert len(trail)==size
        yield trail


def endpoints(length,pairs,e,s):
    if e<0:
        return pairs[-1-e][::s]
    return (e,e+1 if (e+1)%length else e+1-length)[::s]


def split(length,pairs,trail):
    j,s = trail[0]
    verts = [endpoints(length,pairs,j,s)[0]]
    at = {verts[0]:0}
    stack = []
    for j,s in trail:
        a,b = endpoints(length,pairs,j,s)
        assert a==verts[-1]
        stack.append((j,s))
        if b in at:
            i = at[b]
            yield stack[i:]
            del stack[i:]
            while verts[-1]!=b:
                del at[verts.pop()]
        else:
            at[b] = len(verts)
            verts.append(b)
    assert not stack


def batch(k,length,pairs,width,cap,mult=12):
    """All groups, no group-wise rescans. Returns simple rings using fresh edges."""
    assert 0<width<=k
    groups = k//width
    start = [i*k//groups for i in range(groups+1)]
    which = [i for i in range(groups) for _ in range(start[i],start[i+1])]
    ids = [[] for _ in range(groups)]
    for e,(x,y) in enumerate(pairs):
        i = which[x//length]
        if i==which[y//length] and len(ids[i])<cap*(start[i+1]-start[i]):
            ids[i].append(e)
    out = []
    counts = []
    for i,js in enumerate(ids):
        local = [pairs[e] for e in js]
        count = 0
        t = start[i+1]-start[i]
        for trail in physical(length,local,mult*t,length//2):
            for c in split(length,local,trail):
                if any(e<0 for e,s in c):
                    out.append([(e if e>=0 else -1-js[-1-e],s) for e,s in c])
                    count += 1
        counts.append((t,len(js),count))
    return out,counts


def rewire(length,chords,want):
    """Contacts are a matching on old vertices. Unlisted positions stay straight."""
    assert len({x for c in chords for x in c})==2*len(chords)
    gaps = list(ports(length,chords))
    edges = [(x//2,y//2) for x,y,*_ in gaps]
    choice = {}
    for cyc in short_pack(len(chords),edges,want):
        selected = {}
        for e in cyc:
            a,b = edges[e]
            selected.setdefault(a,[]).append((gaps[e][0],1))
            selected.setdefault(b,[]).append((gaps[e][1],0))
        for v,((i,x),(j,y)) in selected.items():
            t = 0 if i==j else 1 if x!=y else 2
            assert v not in choice or choice[v]==t
            choice[v] = t
    return [choice.get(j,0) for j in range(len(chords))]


def trace(k,length,chords,choice):
    opposite = {}
    for (x,y),t in zip(chords,choice):
        if t:
            opposite[x],opposite[y] = (y,t),(x,t)
    seen = set()
    out = []
    for root in range(k*length):
        if root in seen:
            continue
        v,s = root,1
        c = []
        while True:
            u = v-v%length+(v+s)%length
            e = v if s==1 else u
            if e in seen:
                assert (v,s)==(root,1)
                break
            seen.add(e)
            c.append((e,s))
            v,t = opposite.get(u,(u,0))
            if t==2:
                s = -s
        out.append(c)
    return out


def refine(pairs,old,fresh,width,cap,circle_solver=None):
    """Old disjoint directed cycles contain edge IDs <fresh. Ignore wrap gaps."""
    k = len(old)
    assert 1<=width<=k
    length = min(map(len,old))
    groups = k//width
    start = [i*k//groups for i in range(groups+1)]
    which = [i for i in range(groups) for _ in range(start[i],start[i+1])]
    where = {}
    for i,c in enumerate(old):
        for h,e in enumerate(c[:length]):
            assert e<fresh and pairs[c[h-1]][1]==pairs[e][0]
            x = pairs[e][0]
            assert x not in where
            where[x] = i*length+h
    used = set()
    saved = [[] for _ in range(groups)]
    for e in range(fresh,len(pairs)):
        x,y = pairs[e]
        if x==y or x not in where or y not in where or x in used or y in used:
            continue
        i = which[where[x]//length]
        if i==which[where[y]//length] and len(saved[i])<cap*(start[i+1]-start[i]):
            saved[i].append(e)
            used.update((x,y))
    result = []
    for i,ids in enumerate(saved):
        arcs = [(where[pairs[e][0]],where[pairs[e][1]]) for e in ids]
        if circle_solver is None:
            found = physical(length,arcs,12*(start[i+1]-start[i]),length//2,stitch=True)
        else:
            found = circle_solver(length,arcs)
        for c in found:
            if any(e>=0 and e%length==length-1 for e,s in c):
                continue
            result.append([(ids[-1-e] if e<0 else old[e//length][e%length],s)
                           for e,s in c])
    return result
