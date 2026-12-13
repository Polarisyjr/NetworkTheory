"""Fixed-order cyclic paths on independent edge layers, with linear space."""
from collections import defaultdict
from math import prod
from curve_prefix_pack import expand


def degrees(n):
    """Even number of layers. The two halves have the same expected width."""
    assert n>=2
    L = (n+1).bit_length()
    h = 2
    while L**(2*h)<n:
        h += 1
    p = 1
    while (p+1)**(2*h)<=n:
        p += 1
    row = [p]*h
    for j in range(h):
        if (p+1)**(2*j+2)*p**(2*h-2*j-2)>n:
            break
        row[j] += 1
    assert 2*sum(row)<=L*L
    return row+row[::-1]


def search(root,layers):
    # One stored predecessor edge for a unique path, -1 for two or more.
    reached = {root:0}
    history = []
    visits = 0
    for adj in layers:
        new = {}
        for u,last in reached.items():
            for v,i in adj.get(u,()):
                visits += 1
                new[v] = i if last>=0 and v not in new else -1
        history.append(new)
        reached = new
    return history,visits


def backtrack(pairs,history,v,side):
    for row in reversed(history):
        e = row[v]
        assert e>=0
        yield e
        v = pairs[e][side]


def solve(n,pairs,row=None):
    """One block, grouped by layer. No deletions from the searches."""
    row = degrees(n) if row is None else row
    k = len(row)
    assert k>=2 and not k%2 and n*sum(row)<=len(pairs)
    left,right = [],[]
    start = 0
    for j,p in enumerate(row):
        adj = defaultdict(list)
        rev = j>=k//2
        for i in range(start,start+n*p):
            a,b = pairs[i]
            if rev:
                a,b = b,a
            adj[a].append((b,i))
        start += n*p
        (right if rev else left).append(adj)
    right.reverse()
    parent = dict.fromkeys(range(n))
    busy = set()
    paths,cycles = [],[]
    visits = unique = 0
    for root in range(n):
        a,cost1 = search(root,left)
        b,cost2 = search(root,right)
        visits += cost1+cost2
        for mid,i in a[-1].items():
            if i<0 or b[-1].get(mid,-1)<0:
                continue
            unique += 1
            x = list(backtrack(pairs,a,mid,0))[::-1]
            x.extend(backtrack(pairs,b,mid,1))
            if busy.isdisjoint(x):
                busy.update(x)
                paths.append(tuple(x))
                cycles.extend(expand(pairs,parent,[(e,1) for e in x]))
    return cycles,paths,(prod(row),visits,unique,len(paths),len(busy))
