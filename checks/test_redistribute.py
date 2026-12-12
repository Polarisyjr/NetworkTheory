from random import Random
from batches import phase,BatchTrace
from test_local import samples,spanning,leaves,Potential
from redistribute import assign


def independent(rng):
    accepted = failed = alone = 0
    for _ in range(3000):
        n,a = samples(rng)
        old = [rng.randrange(1,10) for _ in a]
        now = [rng.randrange(1,90) for _ in a]
        C = spanning(n,a,old)
        cap = [0]*(len(C.parent)-1)
        w = [0]*len(cap)
        for e,path in enumerate(C.inc):
            for j,_ in path:
                w[j] += now[e]
                cap[j] += old[e]
        r = [rng.randint(-v,v) for v in w]
        if all(abs(x)<=2*y for x,y in zip(r,cap)):
            continue
        z = assign(C.inc,now,old,r,cap)
        free = [max(0,x-2*y) for x,y in zip(now,old)]
        spill = [0]*len(w)
        for e,path in enumerate(C.inc):
            for j,_ in path:
                spill[j] += free[e]
        risk = [abs(x)+v>2*y for x,y,v in zip(r,cap,spill)]
        if all(f==0 or sum(risk[j] for j,_ in path)<=1 for f,path in zip(free,C.inc)):
            alone += 1
            assert z is not None
        if z is None:
            failed += 1
            continue
        for e,path in enumerate(C.inc):
            assert abs(z[e])<=len(path)*free[e]
            for j,s in path:
                r[j] -= s*z[e]
        assert all(abs(x)<=2*y for x,y in zip(r,cap))
        accepted += 1
    print('arbitrary stale residuals, passed, unresolved, isolated risk',accepted,failed,alone)


def example():
    a = [(i,i+1,512) for i in range(6)]+[(0,3,90),(3,2,301),(1,3,492),(6,4,112),(1,5,14),(4,1,331)]
    for depth in (None,10):
        P = Potential(7,a,0,6,256,4)
        P.p = [x*P.T//512 for x in [-7,87,65,-81,1,-13,-56]]
        w = BatchTrace()
        out = phase(P,leaves(7,a,None),w,height=5,scale=1,reserve=True,transfer_depth=depth,audit=True)
        print('seven vertices, joint steps, failed growth tests, transfers',w.joint,w.growth_fail,w.transfers)
        assert (out is None)==(depth is None)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    independent(Random(93))
    example()
