"""Check fixed rows, lazy notifications, lagged recovery and a failing history."""
from fractions import Fraction as Rat
from random import Random

from cut_sweep import Hierarchy, Stats, leaves, spanning, sweep
from deficit import div, mass, residual
from lagged import lagged
from test_serial import serial


def static_trials(rng, count):
    for _ in range(count):
        n = rng.randint(2,12)
        a = [(rng.randrange(n),rng.randrange(n),rng.randrange(1,40))
             for _ in range(rng.randrange(1,29))]
        w = [c for _,_,c in a]
        grid = 1<<20
        demand = div(n,a,[grid*rng.randint(0,c) for c in w])
        hi = [grid*c for c in w]
        base = [grid*rng.randint(0,c) for c in w]
        C = rng.choice((spanning,leaves))(n,a,w)
        for i,((u,v,_),path) in enumerate(zip(a,C.inc)):
            delta = [int(j==u)-int(j==v) for j in range(n)]
            assert dict(path)=={j:r for j,r in enumerate(C.targets(delta)) if r}
        J = rng.randint(1,6)
        for eager in (True,False):
            stats = Stats()
            x = sweep(C,w,base,[0]*len(a),hi,demand,grid,J,len(a),
                      stats=stats,eager=eager,audit=not eager)
            assert x is not None
            assert all(0<=z<=c for z,c in zip(x,hi))
            rem = C.targets(residual(n,a,x,demand))
            widths = [0]*len(rem)
            for wi,path in zip(w,C.inc):
                for j,_ in path:
                    widths[j] += wi
            assert all(J*abs(r)<=grid*W for r,W in zip(rem,widths))
            assert stats.moves <= 16*J**2*len(a)
            assert stats.notifications <= 16*J**2*C.width*len(a)


def blocked():
    K = 512
    a = [(0,1,2*K),(1,2,2*K)]+[(1,0,K//2)]*32+[(2,0,2*K)]*16
    grid = 1 << (256*63*sum(c for _,_,c in a)).bit_length()
    w = [c for _,_,c in a]
    C = leaves(3,a,w)
    h = sweep(C,w,[v*grid for v in w],[0]*50,[v*grid for v in w],
              [K*grid,0,-K*grid],grid,16,200,audit=True)
    assert h[1]==0 and not any(h[-16:])
    tr = []
    assert lagged(3,a,0,2,K,builder=leaves,trace=tr)[0]=='open'
    assert [row.moves for _,row,_ in tr]==[20,1] and not tr[-1][2]
    print('three-vertex history: zero forward budget, second sweep over limit')


def certify(n,a,t,K,quality=1):
    tr = []
    st,x = lagged(n,a,0,t,K,trace=tr,quality=quality)
    assert st=='weak'
    d = [K*((i==0)-(i==t)) for i in range(n)]
    assert 2*(mass(residual(n,a,x,d))+sum(max(0,-f,f-u)
                 for f,(_,_,u) in zip(x,a)))<=K
    return sum(z.moves for _,z,_ in tr), sum(z.reads for _,z,_ in tr)


def histories(rng,count):
    # On an undirected tree each fundamental cut contains one arc, quality 1.
    for _ in range(count):
        n = rng.randint(2,22)
        K = 512
        t = rng.randint(1,n-1)
        a = [(v-1,v,2*K) for v in range(1,t+1)]
        for v in range(t+1,n):
            u = rng.randrange(v)
            c = rng.randrange(2*K+1)
            a.append((v,u,c) if rng.randrange(2) else (u,v,c))
        certify(n,a,t,K)
    K = 32768
    chain = [(i,i+1,2*K) for i in range(999)]
    print('chain n=1000, updates and reads',certify(1000,chain,999,K))
    for k in (1,2,4,8):
        n,a,t,K,_ = serial(k)
        print('serial k, updates and reads',k,*certify(n,a,t,K))


def staggered():
    # One row with a large coordinate and many tiny ones. No hidden scans.
    a = [(0,1,1<<16)]+[(0,1,1)]*4096
    w = [c for _,_,c in a]
    C = leaves(2,a,w)
    grid = 1<<32
    reads = []
    for eager in (True,False):
        stats = Stats()
        x = sweep(C,w,[0]*len(a),[0]*len(a),[grid*c for c in w],
                  [grid*32768,-grid*32768],grid,64,len(a),stats=stats,eager=eager)
        assert x is not None and abs(sum(x)-grid*32768)*64<=grid*sum(w)
        reads.append(stats.reads)
    assert reads[0]>4*reads[1]
    print('box evaluations, eager and lazy (including final pass)',reads)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(64)
    blocked()
    staggered()
    static_trials(rng,350)
    histories(rng,100)
    print('OK: 350 static instances, 100 tree histories')
