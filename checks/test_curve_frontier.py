"""Compare untruncated color-route queries with weighted, unshared searches."""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import product
from random import Random
from curve_color_routes import draw,eager,Lazy
from curve_reuse import plan


def levels(bits,h):
    w,cuts = plan(bits,h)
    K = w<<(h-1)
    total = 0
    masks = []
    for j in range(1,K+1):
        c = max([0]+[cuts[i] for i in range(1,h) if j%(w<<i)==0])
        masks.append((1<<c)-1)
        total += 1-c
        if j<K:
            assert total==w*bin(j//w).count('1')+(j%w)
        else:
            assert 2*total==bits-cuts[-2]
        assert 0<=total<=h*w
    return masks


def moment():
    # Enumerate one independent layer. For fixed weights count all parents,
    # including parallel edges and multiple paths to the same parent.
    count = 0
    for n,d in [(2,4),(3,3)]:
        edges = list(product(range(n),repeat=2))
        for weights,allowed in [([1]+[0]*(n-1),{0}), (list(range(n)),set(range(n))),
                                ([2]*n,{1})]:
            support = sum(w>0 for w in weights)
            mu = Fraction(d*len(allowed),n*n)
            for p in (1,2,4,6):
                summed = envelope = 0
                for layer in product(edges,repeat=d):
                    m,deg = Counter(),Counter()
                    for x,y in layer:
                        if y in allowed and weights[x]:
                            m[y] += weights[x]
                            deg[y] += 1
                    lhs = sum(v**p for v in m.values())
                    rhs = sum(weights[x]**p*2**(p*(deg[y]-1)) for x,y in layer
                              if y in allowed and weights[x])
                    assert lhs<=rhs
                    summed += lhs
                    envelope += rhs
                predicted = mu*sum(w**p for w in weights)*(1+Fraction((2**p-1)*support,n*n))**(d-1)
                assert Fraction(envelope,len(edges)**d)==predicted
                assert p>1 or Fraction(summed,len(edges)**d)==mu*sum(weights)
                count += 1
    print('exact one-step first and high moments',count)


def propagate(init,adj,masks,c):
    peak = 1
    state = init
    for layer,mask in zip(adj,masks):
        nxt = Counter()
        for x,weight in state.items():
            for y in layer.get(x,()):
                if not (y^c)&mask:
                    nxt[y] += weight
        state = nxt
        peak = max(peak,max(state.values(),default=0))
    return state,peak


def full(bits,h,s):
    n = s<<bits
    w,cuts = plan(bits,h)
    k = w<<h
    K = k//2
    rng = Random(480+bits+s)
    shifts = [rng.randrange(1<<bits)]
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*(2*k+42))]
    trials = draw(n,pairs,bits,h,shifts)
    ids,shift = trials[0]
    lazy = Lazy(n,pairs,bits,h,trials[0])
    adj = []
    for i in range(k-1):
        layer = defaultdict(list)
        for e in ids[i*2*n:(i+1)*2*n]:
            x,y = pairs[e]
            if i==0:
                x ^= shift
            if i>=K:
                x,y = y,x
            layer[x].append(y)
        adj.append(layer)
    # The first reversed step is prescribed by x. Its real endpoint
    # is replaced by the requested color for all bit tests.
    adj.append({})
    masks = levels(bits,h)
    visible = 1<<cuts[-2]
    low = [x%visible for x in range(n)]
    direct = eager(n,pairs,bits,h,trials,bits-cuts[-2],low)
    peak = largest = returned = tested = 0
    for c in range(1<<bits):
        init = {v:1 for v in range(c^shift,n,1<<bits)}
        left,m = propagate(init,adj[:K],masks,c^shift)
        peak = max(peak,m)
        for x in range(n):
            if n>64 and x%visible!=c%visible:
                continue
            start = pairs[ids[-n+x]][0]
            right,m = propagate({start:1},adj[K:k-1][::-1],masks[1:],c^shift)
            peak = max(peak,m)
            actual = lazy.query(x,c)
            if x%visible==c%visible:
                assert actual==direct.get((x,c),[])
            count = sum(left[z]*v for z,v in right.items())
            assert len(actual)==count
            for path in actual:
                assert pairs[path[0]][0]%(1<<bits)==c and pairs[path[-1]][1]==x
                assert all(pairs[e][1]==pairs[f][0] for e,f in zip(path,path[1:]))
            largest = max(largest,count)
            returned += count
            tested += 1
    print('points, queries, full paths, peak endpoint multiplicity, max output',
          n,tested,returned,peak,largest)


if __name__=='__main__':
    moment()
    for h in range(3,10):
        for w in range(h+2,h+12):
            for excess in (0,1,h):
                levels((h+1)*w-excess,h)
    full(4,3,2)
    full(7,3,1)
    full(8,3,3)
