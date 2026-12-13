"""Dyadic joins on all labels. No join lists for unmatched keys."""
from collections import defaultdict
from math import isqrt
from curve_prefix_pack import expand


def plan(a, h, b):
    """N=2^a labels, k=2^h layers, p=2^b expected successors."""
    assert h >= 2 and b >= 1 and (h+1)*b <= a <= (1 << h)*b

    def row(w):
        return [min(b << i, w) for i in range(h)]

    def mass(width):
        return sum(width)+width[0]

    lo, hi = b, a+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mass(row(mid)) <= a:
            lo = mid
        else:
            hi = mid
    width = row(lo)
    for j in range(a-mass(width)):
        width[-1-j] += 1
    assert width[-1] <= 2*width[-2] and mass(width) == a
    cuts = [0]
    for x,y in zip(width,width[1:]):
        assert y <= 2*x
        cuts.append(cuts[-1]+2*x-y)
    assert cuts[-1]+2*width[-1] == mass(width)
    return width,cuts


def parameters(a):
    b = a.bit_length()-1
    h = (a//isqrt(b)).bit_length()-1
    return h,b,plan(a,h,b)


def join(left,right,bits):
    mask = (1 << bits)-1
    table = defaultdict(list)
    for m,y,path in right:
        table[m,y & mask].append((y,path))
    for x,m,path in left:
        for y,tail in table.get((m,x & mask),()):
            yield x,y,path+tail


def solve(n,pairs,settings=None,observe=None):
    """Keep the input IDs even after restricting labels to a power of two."""
    a = n.bit_length()-1
    N = 1 << a
    if settings is None and a < 12:
        loops = [e for e,(x,y) in enumerate(pairs) if x==y]
        return [[(e,1)] for e in loops],[(e,) for e in loops],([],len(loops),len(loops))
    if settings is None:
        h,b,(_,cuts) = parameters(a)
        p = 1 << b
    else:
        p,cuts = settings
        h = len(cuts)
    k = 1 << h
    assert cuts[0] == 0 and sorted(cuts) == cuts and cuts[-1] <= a
    layers = [[] for _ in range(k)]
    used = 0
    for e,(x,y) in enumerate(pairs):
        if x < N and y < N:
            layers[used//(N*p)].append((x,y,(e,)))
            used += 1
            if used == N*p*k:
                break
    if used < N*p*k:
        return [],[],([],0,0)
    sizes = [used]
    for bits in cuts[1:]:
        layers = [list(join(left,right,bits))
                  for left,right in zip(layers[::2],layers[1::2])]
        sizes.append(sum(map(len,layers)))
    paths,cycles,busy = [],[],set()
    parent = dict.fromkeys(range(N))
    found = 0
    for x,y,path in join(*layers,a):
        assert x == y
        found += 1
        if observe is not None:
            observe(path)
        if busy.isdisjoint(path):
            busy.update(path)
            paths.append(path)
            cycles.extend(expand(pairs,parent,[(e,1) for e in path]))
    return cycles,paths,(sizes,found,len(busy))
