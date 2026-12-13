"""Pack directed simple cycles via disjoint paths and fresh independent chords."""
from math import isqrt
from curve_block_stream import join, flatten, TooWide


def plan(n):
    a = n.bit_length()-1
    h = isqrt(a)-isqrt(a).bit_length()-4
    if h < 2:
        return None
    t = a-h*h-h-6-h.bit_length()
    w = (t+h+1)//(h+2)
    e = (h+2)*w-t
    if w < 3 or a-3*h-w-6-h.bit_length() < 2:
        return None
    return h,w,e,a-2*h-w


def depth(j,h):
    return (j&-j).bit_length()-1 if j else h


def schedule(h,w,e,r):
    widths = [w+3*i for i in range(h)]
    widths[-1] -= e
    assert h>=2 and widths[0]==w
    cuts = [0]
    for i,(x,y) in enumerate(zip(widths,widths[1:])):
        cuts.append(cuts[-1]+2*x-y-i)
    cuts.append(r)
    assert cuts==sorted(cuts) and cuts[-2]<=r-h
    return cuts,1<<(w+sum(widths)-h*(h+1)//2)


def build(n,pairs,stop,count,B):
    out = [[] for _ in range(n)]
    for j in range(stop):
        out[pairs[j][0]].append(j)
    used = bytearray(n)
    start = 0
    paths = []
    for _ in range(count):
        while used[start]:
            start += 1
        used[start] = 1
        vertices,edges = [start],[]
        for _ in range(B-1):
            for j in out[vertices[-1]]:
                v = pairs[j][1]
                if not used[v]:
                    break
            else:
                return []
            used[v] = 1
            vertices.append(v)
            edges.append(j)
        paths.append((vertices,edges))
    return paths


def candidates(chords,q,width,cuts,budget,limit):
    assert len(chords)==q*width and q==1<<(len(cuts)-1)
    budget -= len(chords)
    if budget<0:
        raise TooWide
    h,r = len(cuts)-1,cuts[-1]
    level = []
    for t in range(q):
        left,right = 1<<(r-depth(t,h)),1<<(r-depth(t+1,h))
        level.append([row for row in chords[t*width:(t+1)*width]
                      if row[0]<left and row[1]<right])
    for bits in cuts[1:]:
        new = []
        for i in range(0,len(level),2):
            rows = []
            for row in join(level[i],level[i+1],bits):
                if not budget or (len(level)==2 and len(rows)>=limit):
                    raise TooWide
                rows.append(row)
                budget -= 1
            new.append(rows)
        level = new
    return level[0]


def choose(rows,pairs,exit_at,cap,stats):
    taken,chosen = set(),[]
    for _,_,tree in rows:
        ids = list(flatten(tree))
        labels = [exit_at[pairs[j][0]][0] for j in ids]
        if len(set(labels))<len(ids):
            raise AssertionError("role repeated")
        elif taken.intersection(labels):
            stats['conflict'] += 1
        else:
            chosen.append(ids)
            taken.update(labels)
            if len(chosen)==cap:
                break
    return chosen,taken


def pack(n,pairs,stats,params=None,cap=None,limit=None,budget=None,batches=None):
    stats.update(short=0,wide=0,conflict=0,success=0,built=0)
    if params is None:
        params = plan(n)
        if params is None:
            return []
    h,w,e,r = params
    q,M,p = 1<<h,1<<r,1<<w
    cuts,mu = schedule(*params)
    B = n//(4*q*M)
    assert B>=3
    cap = mu//4 if cap is None else cap
    limit = 2*mu if limit is None else limit
    budget = 16*(h+1)*q*M*p if budget is None else budget
    batches = 1<<h.bit_length() if batches is None else batches
    assert 1<=cap and batches*q*cap<=2*M
    m = len(pairs)
    paths = build(n,pairs,m//2,2*q*M,B)
    if not paths:
        return []
    stats['built'] = len(paths)
    active = paths[:q*M]
    spare = [paths[q*M+g*M:q*M+(g+1)*M] for g in range(q)]
    enter,leave = [None]*n,[None]*n
    side_in,side_out = [-1]*n,[-1]*n

    def assign(i,sign):
        vertices = active[i][0]
        for k in range(B//3):
            enter[vertices[k]] = (i,k) if sign else None
            leave[vertices[B-1-k]] = (i,B-1-k) if sign else None

    for i,(vertices,_) in enumerate(paths):
        for k in range(B//3):
            side_in[vertices[k]] = i//M%q
            side_out[vertices[B-1-k]] = i//M%q
    for i in range(q*M):
        assign(i,True)
    result = []
    size = (m-m//2)//batches
    for batch in range(batches):
        buckets = [[] for _ in range(q*q)]
        for j in range(m//2+batch*size,m//2+(batch+1)*size):
            u,v = pairs[j]
            g,b = side_out[u],side_in[v]
            if g>=0 and b>=0 and (b-g)%2:
                buckets[g*q+b].append(j)
        for step in range(1,q,2):
            chords = []
            for t in range(q):
                g,b = t*step%q,(t+1)*step%q
                for j in buckets[g*q+b]:
                    u,v = pairs[j]
                    if leave[u] is not None and enter[v] is not None:
                        chords.append((leave[u][0]%M,enter[v][0]%M,j))
                        if len(chords)==(t+1)*M*p:
                            break
                else:
                    break
            if len(chords)<q*M*p:
                stats['short'] += 1
                continue
            try:
                rows = candidates(chords,q,M*p,cuts,budget,limit)
            except TooWide:
                stats['wide'] += 1
                continue
            chosen,taken = choose(rows,pairs,leave,cap,stats)
            if len(chosen)<cap:
                continue
            for ids in chosen:
                cycle = []
                for i,j in enumerate(ids):
                    a,k = enter[pairs[ids[i-1]][1]]
                    b,l = leave[pairs[j][0]]
                    assert a==b and k<l
                    cycle.extend(active[a][1][k:l])
                    cycle.append(j)
                result.append(cycle)
            for i in sorted(taken):
                assign(i,False)
                active[i] = spare[i//M].pop()
                assign(i,True)
            stats['success'] += 1
    return result
