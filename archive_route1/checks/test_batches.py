from itertools import chain
from random import Random
from harmonic import Potential
from cut_sweep import leaves,spanning
from batches import BatchTrace,Engine,Frozen,phase
from test_local import samples,adaptive,mass,residual
from promote import Promotion


def waves(rng):
    # Directly inject waves to exercise merging independently of label thresholds.
    n = 65
    a = [(i,i+1,128) for i in range(n-1)]
    a += [tuple(rng.sample(range(n),2))+(rng.randint(1,128),) for _ in range(100)]
    P = Potential(n,a,0,n-1,64,4)
    w = BatchTrace()
    A = Engine(P,leaves(n,a,None),w,16,4)
    A.labels.settle(A.base.r)
    A.labels.arrivals.clear()
    order = list(range(1,n))
    rng.shuffle(order)
    for i,u in enumerate(order):
        A.labels.arrivals.append(u)
        old = [A.value(e) for e in range(P.m)]
        A.labels.queue.clear()
        A.labels.pending.clear()
        assert A.insert()
        assert old==[A.value(e) for e in range(P.m)]
        assert set(chain.from_iterable(g.vertices for g in A.stack))==set(order[:i+1])
        assert len(A.stack)==bin(i+1).count('1')
        A.audit()
        for _ in range(3):
            dirty = [g for g in A.stack if g.dirty]
            if dirty:
                A.move(rng.choice(dirty))
                A.audit()
    assert len(A.stack)==1 and w.merges==63 and w.joint>0
    expected = [A.value(e) for e in range(P.m)]
    for g in A.stack+[A.base]:
        g.retire(A)
    assert expected==P.current()
    print('forced waves, merges, joint steps, incidence',w.waves,w.merges,w.joint,w.incidence)


def snapshots(rng):
    valid = invalid = 0
    for _ in range(64):
        n,a = samples(rng)
        h = [rng.randint(1,80) for _ in a]
        C = spanning(n,a,h)
        W = [0]*(len(C.parent)-1)
        for e,path in enumerate(C.inc):
            for j,_ in path:
                W[j] += h[e]
        P = Promotion(C,a,h,W,3,12,3,anchor=0)
        old = []
        for i in range(36):
            e = rng.randrange(len(a))
            y = rng.randint(1,150)
            P.change(e,y-h[e])
            h[e] = y
            err = C.targets(residual(n,a,h,[0]*n))
            P.settle(err)
            if i%6==0:
                P.frozen.append(Frozen(P))
                old.append(P.t.copy())
            for f,t in zip(P.frozen,old):
                assert t==[f.labels.get(v,z) for v,z in enumerate(P.t)]
                f.audit()
                invalid += bool(f.bad)
                valid += not f.bad
    assert valid and invalid
    print('current and failed boundary checks',valid,invalid)


def two_waves():
    a = [(i,i+1,256) for i in range(12)]+[(9,11,74),(9,8,110),(2,8,188),
        (8,6,208),(8,11,128),(9,7,69),(8,11,178),(12,5,165),(11,7,145),
        (9,3,58),(4,6,38),(5,0,232),(4,7,63)]
    P = Potential(13,a,0,12,128,3)
    P.p = [x*P.T//256 for x in [-5,-6,-8,7,-7,-4,2,10,6,8,4,10,-6]]
    w = BatchTrace()
    assert phase(P,leaves(13,a,None),w,height=7,scale=2,audit=True)
    assert w.waves==2 and w.merges==1
    print('prescribed start, real waves, merges, joint steps',w.waves,w.merges,w.joint)


def trajectories(rng):
    counts = [0]*5
    for _ in range(110):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-24,24)*P.T//512 for _ in range(n)]
        w = BatchTrace()
        P0 = P.current()
        h = phase(P,spanning(n,a,P0),w,audit=True,height=rng.randrange(1,15),scale=2)
        assert (h is None)==bool(w.stale or w.invalid)
        for i,z in enumerate((w.waves,w.merges,w.joint,w.stale,w.invalid)):
            counts[i] += z
    print('110 trajectories, waves, merges, joint steps, stale groups, stale boundaries',counts)
    a = [(0,1,128),(1,2,128),(1,0,9),(2,0,29)]
    st,x = adaptive(3,a,0,2,64,builder=leaves,quotient='batches',height=1,audit=True)
    assert st=='weak' and mass(residual(3,a,x,[64,0,-64]))<=32


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    waves(Random(91))
    snapshots(Random(910))
    two_waves()
    trajectories(Random(911))
