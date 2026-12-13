"""Recover the greedy prefix from accepted destinations. Count hidden hits."""
from collections import Counter
from itertools import product
from math import comb
from random import Random
from curve_requests import candidates,plan


def take(a,cuts,slots,layers,T,target):
    load = Counter()
    chosen = {}
    for j,row in candidates(a,cuts,slots,layers,[]):
        if j not in chosen and sum(load[e] for e in row)<=T:
            chosen[j] = row
            load.update(row)
            if len(chosen)==target:
                break
    return chosen


def replay(a,h,b,R,T,seed):
    rng = Random(seed)
    N,p = 1<<a,1<<b
    _,cuts = plan(a+b,h,b)
    slots = [(rng.randrange(N),rng.randrange(N)) for _ in range(N*R)]
    layers = [[(rng.randrange(N),rng.randrange(N),(i*N*p+e,))
               for e in range(N*p)] for i in range((1<<h)-1)]
    target = len(slots)//4
    original = take(a,cuts,slots,layers,T,target)
    # Send the bit mask and only the corresponding destinations.
    mask = sum(1<<j for j in original)
    destinations = [slots[j][1] for j in sorted(original)]
    sources = [x for x,y in slots]
    ids = [j for j in range(len(sources)) if mask>>j & 1]
    subset = [(sources[j],y) for j,y in zip(ids,destinations)]
    result = take(a,cuts,subset,layers,T,target)
    assert {ids[j]:row for j,row in result.items()}==original
    counts = Counter(e for path in original.values() for e in path)
    assert sum(x*x for x in counts.values())<=len(original)*((1<<h)-1+2*T)
    return len(result)


if __name__=='__main__':
    for T in (0,1,4,16):
        sizes = [replay(6,3,2,6,T,seed) for seed in range(30)]
        print('load limit, min/max recovered paths',T,min(sizes),max(sizes))
    assert replay(9,2,3,8,16,23)==1024
    N,M,r = 5,6,4
    # The sender may choose any one of three preset reachability sets.
    tables = [[{(x+j)%N,(x+2*j+1)%N} for x in range(M)] for j in range(3)]
    hits = sum(any(sum(y in S for y,S in zip(answers,table))>=r
                   for table in tables) for answers in product(range(N),repeat=M))
    assert 0<hits<=len(tables)*comb(M,r)*2**r*N**(M-r)
    print('hidden tuples, successful adaptive choices',N**M,hits)
