from random import Random
from stamped import Stamped
from conflicts import decide
from quotient import Boxes
from hot import Trace,project
from test_local import samples,leaves,spanning,Potential,adaptive


def repeated(rng):
    kept = saved = cross = tests = loose = 0
    for _ in range(80):
        n,a = samples(rng)
        h = [rng.randint(1,10) for e in a]
        C = rng.choice([spanning,leaves])(n,a,h)
        old = [0]*len(C.parent[:-1])
        for e,path in enumerate(C.inc):
            for j,_ in path:
                old[j] += h[e]
        J,T = 2,1<<20
        err = [0]*len(old)
        w = Trace()
        B = Boxes(C,a,h,T,J)
        D = Stamped(C,h,old,err,J,w,None,rng.choice([0,2,4,50]))
        for i in range(90):
            e = rng.randrange(len(a))
            x = rng.randint(1,60)
            for j,s in C.inc[e]:
                err[j] -= s*(x-h[e])
            D.change(B,e,h[e],x)
            B.refresh(e,h[e],x)
            h[e] = x
            if i%3==0:
                move = D.next(B)
                free = [max(0,x-2*y) for x,y in zip(h,D.initial)]
                z = [J*r for r in err]
                exact = decide(C,a,free,z,[2*y for y in old])
                if move is None:
                    assert decide(C,a,[2*f for f in free],z,[4*y for y in old]).flow is not None
                    loose += int(exact.flow is None)
                else:
                    assert exact.flow is None
                tests += 1
            D.audit(h)
        kept += w.retained
        saved += w.saved
        cross += w.joins
    assert kept and saved and cross and loose
    print('checks, relaxed-only, retained row updates, new stamps, joins',tests,loose,kept,saved,cross)


def single():
    a = [(0,1,100)]
    h = [10]
    C = leaves(2,a,None)
    w = Trace()
    err = [106,-106]
    B = Boxes(C,a,h,1<<18,2)
    D = Stamped(C,h,[10,10],err,2,w,2,4)
    for x in [100]+[99,98,97,98,99,100]*40:
        err[0],err[1] = 116-x,x-116
        D.change(B,0,h[0],x)
        B.refresh(0,h[0],x)
        h[0] = x
        assert D.next(B) is None
        D.audit(h)
    assert w.queries==0
    # Force a fresh nonzero certificate with two singletons, then keep it.
    D.limit = 2
    for x in [92]+[91,90,89,90,91,92]*40:
        err[0],err[1] = 116-x,x-116
        D.change(B,0,h[0],x)
        B.refresh(0,h[0],x)
        h[0] = x
        assert D.next(B) is None
        D.audit(h)
    assert w.queries==1 and w.saved==1 and w.retained==480
    print('successive cache changes after nonzero stamp, retained rows',240,w.retained)


def coupled(rng):
    checks = steps = kept = 0
    for _ in range(70):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-24,24)*P.T//512 for _ in range(n)]
        C = rng.choice([leaves,spanning])(n,a,P.current())
        w = Trace()
        assert project(P,C,w,audit=True,signed=4,stamped=True)
        steps += w.joint_moves
        checks += w.queries
        kept += w.retained
    print('70 stages, checks, joint steps, retained rows',checks,steps,kept)
    a = [(0,1,128),(1,2,128),(1,0,9),(2,0,29)]
    assert adaptive(3,a,0,2,64,builder=leaves,quotient='stamped',audit=True)[0]=='weak'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    repeated(Random(96))
    single()
    coupled(Random(940))
