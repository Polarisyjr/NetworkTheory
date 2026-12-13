"""Encode prescribed layered witnesses by coloring aligned positions."""
from collections import Counter,defaultdict
from itertools import accumulate


def layers(n,pairs,degrees):
    """Use tails only. Output lists of original IDs."""
    width = sum(degrees)
    by_tail = [[] for _ in range(n)]
    for i,(x,_) in enumerate(pairs):
        if len(by_tail[x])<width:
            by_tail[x].append(i)
    if min(map(len,by_tail))<width:
        return None
    end = list(accumulate(degrees,initial=0))
    return [[e for row in by_tail for e in row[l:r]] for l,r in zip(end,end[1:])]


def schedule(n,k,w):
    """Ceil(log n) replaces log n in the rounding formulas."""
    a = (n-1).bit_length()
    r = (a//w).bit_length()-1
    assert 1<=r and 1<<r<=k
    return [0]+[w]*(r-1)+[((a+(1<<r)-1)>>r)-w]


def getword(row,words):
    ans = 0
    while row:
        j = (row&-row).bit_length()-1
        ans ^= words[j]
        row &= row-1
    return ans


def fit(equations,width):
    """One binary matrix with a packed word of right-hand sides."""
    pivots = {}
    for x,b in equations:
        while x:
            j = x.bit_length()-1
            if j not in pivots:
                pivots[j] = x,b
                break
            y,c = pivots[j]
            x,b = x^y,b^c
        else:
            raise ValueError('dependent rows')
    solution = [0]*width
    for j in sorted(pivots):
        row,b = pivots[j]
        solution[j] = b^getword(row,solution)
    return solution


def public(n,deltas,buckets,width,rng):
    sources = {}
    for j,d in enumerate(deltas):
        if d:
            sources[j,0] = [rng.getrandbits(d) for _ in range(n)]
            for i in range(1,1<<j):
                sources[j,i] = [(rng.getrandbits(d),rng.randrange(buckets),rng.getrandbits(width))
                                for _ in range(n)]
    return sources


def encode(k,deltas,vertices,sources,buckets,width):
    """Only this routine uses the list of desired witnesses."""
    packet = []
    for j,d in enumerate(deltas):
        if not d:
            continue
        for i in range(1,1<<j):
            eq = [[] for _ in range(buckets)]
            for v in vertices:
                base,h,mask = sources[j,i][v[(k*i)>>j]]
                eq[h].append((mask,base^sources[j,0][v[0]]))
            for row in eq:
                packet.extend(fit(row,width))
    return packet


def read(deltas,sources,buckets,width,packet):
    colors = {}
    offset = 0
    for j,d in enumerate(deltas):
        if not d:
            continue
        colors[j,0] = sources[j,0]
        for i in range(1,1<<j):
            words = [packet[offset+h*width:offset+(h+1)*width] for h in range(buckets)]
            assert all(len(row)==width and all(0<=x<1<<d for x in row) for row in words)
            colors[j,i] = [base^getword(mask,words[h]) for base,h,mask in sources[j,i]]
            offset += buckets*width
    assert offset==len(packet)
    return colors


def decode(k,pairs,ids,colors,limit=None):
    """A nonroot table only reads its two children and the public colors."""
    sizes = {}
    def rows(j,i):
        l,r = (k*i)>>j,(k*(i+1))>>j
        if l+1==r:
            for e in ids[l]:
                x,y = pairs[e]
                if (j,i) not in colors or colors[j,i][x]==colors[j,(i+1)%(1<<j)][y]:
                    yield x,y,(e,)
            return
        left,right = table(j+1,2*i),table(j+1,2*i+1)
        if j==0:
            A = B = None
        elif (j,i) in colors:
            A,B = colors[j,i],colors[j,(i+1)%(1<<j)]
        else:
            A = B = ()
        index = defaultdict(list)
        for z,y,path in right:
            index[z,y if B is None else (B[y] if B else 0)].append((y,path))
        for x,z,path in left:
            for y,other in index.get((z,x if A is None else (A[x] if A else 0)),()):
                yield x,y,path+other

    def table(j,i):
        out = []
        for row in rows(j,i):
            if limit is not None and len(out)>=limit:
                raise OverflowError
            out.append(row)
        sizes[j,i] = len(out)
        return out
    return [p for x,y,p in table(0,0)],sizes


def isolate(pairs,paths):
    """Test-only encoder input, explicitly uses all unfiltered candidates."""
    counts = Counter(e for path in paths for e in path)
    busy = set()
    selected = []
    for path in paths:
        if any(counts[e]>1 for e in path):
            continue
        keys = {(j,pairs[e][0]) for j,e in enumerate(path)}
        if keys.isdisjoint(busy):
            busy.update(keys)
            selected.append(path)
    return selected


def peel(pairs,ids,masks):
    """Each layer sees the two masks only. Return links even on incomplete inputs."""
    links = []
    for i,layer in enumerate(ids):
        incoming = defaultdict(list)
        out = {x:set() for x in masks[i]}
        for e in layer:
            x,y = pairs[e]
            if x in out and y in masks[(i+1)%len(ids)]:
                out[x].add(e)
                incoming[y].append(e)
        ready = [x for x in out if len(out[x])==1]
        chosen = {}
        while ready:
            x = ready.pop()
            if len(out[x])!=1:
                continue
            e = next(iter(out[x]))
            chosen[x] = e
            for f in incoming[pairs[e][1]]:
                u = pairs[f][0]
                out[u].remove(f)
                if len(out[u])==1:
                    ready.append(u)
        links.append(chosen)
    paths = []
    for v in sorted(masks[0]):
        x = v
        path = []
        for row in links:
            if x not in row:
                break
            e = row[x]
            path.append(e)
            x = pairs[e][1]
        if len(path)==len(links) and v==x:
            paths.append(tuple(path))
    return links,paths


def masks_for(pairs,k,chosen):
    return [{pairs[path[i]][0] for path in chosen} for i in range(k)]


def select_masks(pairs,ids,chosen):
    """Optionally discard every path touching an unpeeled row. No path IDs in masks."""
    k = len(ids)
    masks = masks_for(pairs,k,chosen)
    _,kept = peel(pairs,ids,masks)
    assert set(kept)<=set(chosen)
    clean = masks_for(pairs,k,kept)
    links,found = peel(pairs,ids,clean)
    assert all(len(row)==len(kept) for row in links) and set(found)==set(kept)
    return clean,found
