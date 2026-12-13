from random import Random
from batches import phase,BatchTrace
from test_local import samples,spanning,leaves,Potential,adaptive,mass,residual
from reserve import min_tree
from itertools import product


def brute(rng):
    for _ in range(240):
        n,a = samples(rng)
        C = spanning(n,a,[w for _,_,w in a])
        lap = [rng.randint(-14,14) for _ in C.parent]
        weights = [rng.randint(0,16) for _ in C.parent[:-1]]
        root = rng.randrange(len(C.parent))
        excluded = {i for i in range(len(C.parent)) if rng.randrange(5)==0}
        domain = [i for i in range(len(C.parent)) if i!=root and i not in excluded]
        best = 0
        for bits in product((0,1),repeat=len(domain)):
            S = {i for i,b in zip(domain,bits) if b}
            val = sum(lap[i] for i in S)
            val += sum(w for i,w in enumerate(weights) if i not in excluded and
                       C.parent[i] not in excluded and ((i in S)!=(C.parent[i] in S)))
            best = min(best,val)
        assert min_tree(C,weights,lap,excluded,root)==best
    print('induced forest vs all subsets',240)


def trajectories(rng):
    counts = [0]*5
    for _ in range(110):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-24,24)*P.T//512 for _ in range(n)]
        w = BatchTrace()
        h = phase(P,spanning(n,a,P.current()),w,audit=True,height=rng.randrange(1,15),scale=2,reserve=True)
        assert (h is None)==bool(w.shrink_fail or w.growth_fail or w.boundary_fail)
        for i,z in enumerate((w.stale,w.invalid,w.shrink_fail,w.growth_fail,w.boundary_fail)):
            counts[i] += z
    print('110 trajectories, old stale groups/boundaries, remaining shrink/growth/boundary',counts)
    a = [(0,1,128),(1,2,128),(1,0,9),(2,0,29)]
    st,x = adaptive(3,a,0,2,64,builder=leaves,quotient='reserve',height=1,audit=True)
    assert st=='weak' and mass(residual(3,a,x,[64,0,-64]))<=32


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    brute(Random(92))
    trajectories(Random(911))
