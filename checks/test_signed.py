from random import Random
from signed import Signed
from conflicts import decide
from quotient import Boxes
from hot import Trace,project
from test_local import samples,leaves,spanning,Potential,adaptive


def cycle(n):
    a = [(i,(i+1)%n,1) for i in range(n)]
    C = leaves(n,a,None)
    w = Trace()
    h = [1]*n
    old = [2]*n
    J,T = 2,1<<20
    err = [(-1)**i*3 for i in range(n)]
    B = Boxes(C,a,h,T,J)
    D = Signed(C,h,old,err,J,w,1,2)
    for e in range(n):
        B.refresh(e,1,4)
        D.change(B,e,1,4)
        h[e] = 4
    assert D.next(B) is None
    D.audit(h)
    assert w.peak==1 and w.queries==n
    print('connected growth cycle, signed peak',n,w.peak)


def random_changes(rng):
    calls = cuts = seen = released = 0
    for _ in range(60):
        n,a = samples(rng)
        h = [rng.randint(1,8) for e in a]
        C = rng.choice([spanning,leaves])(n,a,h)
        old = [0]*len(C.parent[:-1])
        for e,path in enumerate(C.inc):
            for j,_ in path:
                old[j] += h[e]
        J,T = 2,1<<20
        err = [0]*len(old)
        w = Trace()
        B = Boxes(C,a,h,T,J)
        D = Signed(C,h,old,err,J,w,None,rng.choice([0,2,4,50]))
        for i in range(80):
            e = rng.randrange(len(a))
            x = rng.randint(1,40)
            for j,s in C.inc[e]:
                err[j] -= s*(x-h[e])
            D.change(B,e,h[e],x)
            B.refresh(e,h[e],x)
            h[e] = x
            if i%5==0:
                move = D.next(B)
                out = decide(C,a,[max(0,x-2*y) for x,y in zip(h,D.initial)],
                             [J*z for z in err],[2*z for z in old])
                assert (move is None)==(out.flow is not None)
                calls += 1
                cuts += int(move is not None)
            D.audit(h)
        seen += w.seen
        released += w.released
    assert cuts and released and seen>released
    print('exact comparisons, separated, rows examined, released',calls,cuts,seen,released)


def coupled(rng):
    checks = steps = peak = 0
    for i in range(150):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-18,18)*P.T//512 for _ in range(n)]
        C = rng.choice([leaves,spanning])(n,a,P.current())
        w = Trace()
        assert project(P,C,w,audit=True,signed=4)
        steps += w.joint_moves
        checks += w.queries
        peak = max(peak,w.peak)
    assert steps
    print('150 stages, checks, steps, largest component',checks,steps,peak)
    a = [(0,1,128),(1,2,128),(1,0,9),(2,0,29)]
    assert adaptive(3,a,0,2,64,builder=leaves,quotient='signed',audit=True)[0]=='weak'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    cycle(1024)
    random_changes(Random(95))
    coupled(Random(940))
