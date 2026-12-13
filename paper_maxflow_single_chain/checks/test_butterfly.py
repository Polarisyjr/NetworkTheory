from random import Random
from itertools import combinations
from butterfly import Pack


def all_cuts(P):
    live = sorted(P.live)
    n = len(live)
    out = 0
    for mask in range(1,1<<(n-1)):
        s = {x for i,x in enumerate(live) if mask>>i&1}
        w = sum((a in s)!=(b in s) for a,b in P.edges.values())
        h = P.delta*sum((a in s)!=(b in s) for a,b in P.pairs.values())
        assert w<=h<=4*P.k*P.delta*min(len(s),n-len(s))
        out += 1
    return out


def test(rng):
    cuts = checks = saved = 0
    for n in range(2,11):
        edges = list(combinations(range(n),2))
        d = 1<<(n-2).bit_length()
        p = Pack(n,edges,d,256)
        cuts += all_cuts(p)
        loss = [0]*len(edges)
        for step in range(72):
            if step and step%17==0 and 4*(len(p.live)-1)>=len(p.slots):
                p.prune(rng.choice(sorted(p.live)))
                cuts += all_cuts(p)
            if step%13==4 and p.edges:
                p.remove(rng.choice(list(p.edges)))
            x = [rng.randrange(-9,10) for _ in range(n)]
            volume = p.apply(x)
            assert sum(abs(x[a]-x[b]) for a,b in p.edges.values())<=volume
            for e,(a,b) in p.edges.items():
                loss[e] += abs(x[a]-x[b])
                if (len(p.r.loss)-1,e) in p.r.alerts:
                    loss[e] = 0
                else:
                    assert loss[e]<=p.r.loss[-1]*p.r.theta
                    saved += 1
                checks += 1
            p.r.alerts.clear()
    print('all cuts, live endpoint checks, without alert',cuts,checks,saved)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    test(Random(99))
