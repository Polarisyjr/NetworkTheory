"""Publish a sparse subset of feasible midpoints before opening the final colors."""
from collections import defaultdict
from curve_block_stream import extend, join, flatten
from curve_reuse import plan, choose


def halves(n,pairs,bits,h,hidden):
    """Build the two tables using only the visible coordinates."""
    w,cuts = plan(bits,h)
    k = w<<h
    assert len(pairs) in (2*n*k,2*n*k-n) and 0<=hidden<=bits-cuts[-2]
    g = 1<<bits
    visible = g>>hidden
    tables = []
    for start in range(0,k,w):
        rows = [(v,v,None) for v in range(g if not start else n)]
        for i in range(start,start+w):
            adj = defaultdict(list)
            for e in range(2*n*i,min(len(pairs),2*n*(i+1))):
                x,y = pairs[e]
                if i==0:
                    x %= g
                if i==k-1:
                    y %= visible
                adj[x].append((y,e))
            rows = list(extend(rows,adj,False))
        tables.append(rows)
    for c in cuts[1:-1]:
        tables = [list(join(x,y,c)) for x,y in zip(tables[::2],tables[1::2])]
    a,b = tables
    return [(c,z,tuple(flatten(p))) for c,z,p in a],[(z,d,tuple(flatten(p))) for z,d,p in b]


def feasible(left,right,visible):
    keys = {(z,d) for z,d,_ in right}
    return sorted({(p[0],z) for c,z,p in left if (z,c%visible) in keys})


def compile_index(left,right,visible):
    # For V<=U the expected number of stored entries is N V.
    bins = defaultdict(list)
    for z,d,q in right:
        bins[z,d].append(q)
    lookup = defaultdict(list)
    for c,z,p in left:
        for q in bins.get((z,c%visible),()):
            lookup[q[-1],c//visible].append((p[0],z,p+q))
    return dict(lookup)


def replay(left,right,pairs,bits):
    # Fixed order on the full candidates for both sender and verifier.
    bins = defaultdict(list)
    for z,d,q in right:
        bins[z,pairs[q[-1]][1]%(1<<bits)].append(q)
    for c,z,p in left:
        for q in bins.get((z,c),()):
            yield (p[0],z),p+q


def witness(left,right,pairs,bits,k,limit):
    it = choose(replay(left,right,pairs,bits),k*k)
    taken = []
    for record in it:
        taken.append(record)
        if len(taken)==limit:
            break
    return taken


def encode(order,good,budget,t,low):
    # Public permutation with 4t rows, each an arithmetic progression.
    # First hit in a row costs one block with a unary quotient and low bits.
    rows = 4*t
    width = budget//rows
    assert width>=1 and low>=0
    out = []
    picked = 0
    for i in range(rows):
        j = next((j for j in range(i,len(order),rows) if order[j] in good),None)
        if picked==t or j is None:
            out.append(0)
            continue
        out.append(1)
        block = (j//rows)//width
        out.extend([1]*(block>>low))
        out.append(0)
        out.extend((block>>b)&1 for b in range(low))
        picked += 1
    if picked<t or len(out)>t*(low+6):
        return None
    return tuple(out)


def decode(order,budget,t,low,msg):
    rows = 4*t
    width = budget//rows
    assert width>=1 and low>=0
    it = iter(msg)
    keep = set()
    for i in range(rows):
        if next(it):
            q = 0
            while next(it):
                q += 1
            block = (q<<low)+sum(next(it)<<b for b in range(low))
            start = i+block*width*rows
            keep.update(order[start:start+width*rows:rows])
    assert next(it,None) is None and len(keep)<=budget
    return keep
