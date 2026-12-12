"""Exact primal comparison, including nonunique transport optima and raw labels."""
from itertools import product
from random import Random
from collections import Counter
from tight_tree import prepare, extract
from test_tight_tree import slow
from read_cut import side


def bounds():
    count = 0
    for p in product(range(-8,4),repeat=4):
        for w in (1,2,3):
            i = next(j for j in range(4) if
                     not any(p[0]-(j+1)*w <= v < p[0]-j*w for v in p))
            z = p[0]-i*w
            assert side(p,0,3,w)==({0} if p[3]>=z else {j for j in range(4) if p[j]>=z})
            count += 1
    print('half-open bin boundaries',count)


def solve():
    rng = Random(173)
    counts = Counter()
    for trial in range(240):
        n = rng.randrange(2,8)
        s,t = rng.sample(range(n),2)
        arcs = [(rng.randrange(n),rng.randrange(n),rng.randrange(7))
                for _ in range(rng.randrange(15))]
        if trial%12==0:
            arcs = [(s,t,7),(s,t,4)]
        def cap(S):
            return sum(w for u,v,w in arcs if u in S and v not in S)
        opt = min(cap({v for v in range(n) if mask>>v&1}) for mask in range(1<<n)
                  if mask>>s&1 and not mask>>t&1)
        for jitter in (False,True):
            b,d,c = prepare(n,arcs,s,t,rng,jitter)
            R = 8*len(c)
            y = slow(d,c)
            counts['instances'] += 1
            result = extract(n,arcs,s,t,b,d,c,y)
            if not result:
                counts['tree_rejected'] += 1
            else:
                assert result[0]==opt
            if opt==sum(w for _,_,w in arcs):
                counts['full'] += 1
            S = side(y[:n],s,t,R)
            assert s in S and t not in S and cap(S)==opt
            # A near-optimal feasible potential, and a raw one with negative slack.
            val = sum(u*v for u,v in zip(y,d))
            B = 1<<max(len(c),sum(map(abs,d)),max(w for _,_,w in c)).bit_length()
            Q = B**48
            loss = Q*R//(4*(1+val))
            assert 0<loss<Q
            for p in ([(Q-loss)*v for v in y],[Q*v+rng.randrange(-1,2) for v in y]):
                low = min(w*Q-p[u]+p[v] for u,v,w in c)
                assert low>=-Q//B**16
                assert 4*sum((Q*u-v)*w for u,v,w in zip(y,p,d)) <= R*Q
                X = side(p[:n],s,t,2*R*Q)
                assert s in X and t not in X and cap(X)==opt
                counts['raw'] += 1
                counts['negative'] += low<0
                if result is None:
                    counts['without_tree'] += 1
    assert counts['negative'] and counts['without_tree'] and counts['full']
    print('left-label cuts',sorted(counts.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    bounds()
    solve()
