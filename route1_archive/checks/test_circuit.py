from random import Random
from circuit import CutDP,run,weak
from harmonic import Potential
from deficit import mass,residual


def score(D,bits):
    r = sum(b*x for b,x in zip(D.demand,bits))
    w = s = 0
    for h,(u,v,_) in zip(D.h,D.P.arcs):
        z = bits[u]-bits[v]
        r -= h*z
        w += h*abs(z)
        s += h*h*abs(z)
    return D.P.J*r-w,r,w,s


def change(rng):
    total = reads = 0
    for _ in range(60):
        n = rng.randint(3,7)
        a = [(i,i+1,128) for i in range(n-1)]
        for i in range(9):
            u,v = rng.sample(range(n),2)
            a.append((u,v,rng.randint(1,128)))
        P = Potential(n,a,0,n-1,64,4)
        P.p = [rng.randint(-8,8)*P.T//128 for _ in range(n)]
        order = [(True,v) for v in range(n)]+[(False,e) for e in range(P.m)]
        rng.shuffle(order)
        D = CutDP(P,order=order)
        ref = P.p.copy()
        for j in range(40):
            labels = [None]*n
            D.root.expand(0,labels)
            best = D.root.table[0]
            assert score(D,labels)==best[:4]
            assert best[0]==max(score(D,[(k>>i)&1 for i in range(n)])[0] for k in range(1<<n))
            step = P.T//(128*rng.choice([16,64,10000,50000,200000]))
            ref = [x+step*y for x,y in zip(ref,labels)]
            D.apply(step)
            for e,(x,y,_) in enumerate(a):
                assert 16*P.J*abs(P.value(e,ref[x]-ref[y])-D.h[e])<=D.h[e]
            total += 1
        D.finish()
        assert P.p==ref
        reads += D.reads
    print('enumerated updates and leaf rereads',total,reads)


def trajectory(rng):
    steps = 0
    for _ in range(50):
        n = rng.randint(3,8)
        a = [(i,i+1,128) for i in range(n-1)]
        a += [tuple(rng.sample(range(n),2))+(rng.randint(1,128),) for _ in range(8)]
        P = Potential(n,a,0,n-1,64,4)
        D = CutDP(P)
        h = run(D,True)
        assert h is not None
        D.h = h
        assert max(score(D,[(k>>i)&1 for i in range(n)])[0] for k in range(1<<n))==0
        steps += P.moves
    print('zero-start sweeps and steps',50,steps)
    a = [(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16
    st,x = weak(3,a,0,2,512,audit=True)
    assert st=='weak' and mass(residual(3,a,x,[512,0,-512]))<=256
    assert weak(3,a,0,2,512,limit=1)[0]=='open'


def thin():
    m = 4096
    P = Potential(2,[(0,1,1)]*m+[(0,1,1<<28)],0,1,1<<27,16)
    D = CutDP(P)
    assert D.root.table[0][2]==sum(D.h)
    D.apply(P.T//(1<<34))
    assert D.reads==1
    assert D.p!=P.p or any(D.z) or D.root.mass
    D.finish()
    assert D.reads==1
    print('one dense boundary, rereads, threshold pushes',m+1,D.reads,D.flushes)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    change(Random(84))
    trajectory(Random(85))
    thin()
