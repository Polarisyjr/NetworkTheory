"""M66-M67. Relative clocks, mixed correction and exact outer verification."""
from collections import Counter
from fractions import Fraction as Rat
from random import Random

from balance import balance, exact
from cut_sweep import leaves, spanning
from deficit import div, mass, residual
from harmonic import Potential, Log
from test_serial import serial


def check(n,a,t,K,**kw):
    trace = []
    st,x = balance(n,a,0,t,K,trace=trace,**kw)
    assert st=='weak'
    err = mass(residual(n,a,x,[K*((v==0)-(v==t)) for v in range(n)]))
    err += sum(max(0,-z,z-u) for z,(_,_,u) in zip(x,a))
    assert 2*err<=K
    return trace


def names():
    K = 512
    a = [(0,1,2*K),(1,2,2*K)]+[(1,0,K//2)]*32+[(2,0,2*K)]*16
    p = Potential(3,a,0,2,K,16)
    y = p.run(leaves(3,a,None))
    assert y[1]>p.T*K
    print('three vertices: forward / K',round(y[1]/(K*p.T),5))
    for n,a,t,K in [(3,a,2,K),serial(1)[:4],serial(4)[:4]]:
        for early in (True,False):
            trace = check(n,a,t,K,builder=leaves if n==3 else spanning,early=early)
            phases = [v.steps for name,v in trace if name=='potential']
            if not early:
                assert any(name=='lag-certified' for name,_ in trace)
            print('n, early, steps',n,early,phases)


def small(rng,count):
    for _ in range(count):
        n = rng.randint(2,7)
        K = 512
        a = [(i,i+1,2*K) for i in range(n-1)]
        a += [(rng.randrange(n),rng.randrange(n),rng.randint(1,2*K))
              for _ in range(rng.randrange(7))]
        P = Potential(n,a,0,n-1,K,4)
        for builder in (leaves,spanning):
            C = builder(n,a,P.current())
            record = Log()
            y = P.run(C,log=record,audit=True)
            assert y is not None and record.peak<=P.R*P.T
            # For g equal to the planted spine, sum g/f <= m + 2m log(1+2KR).
            ratios = sum(Rat(2*K*P.T,z) for z in y[:n-1])
            assert ratios <= 2*len(a)*(1+2*(1+2*K*P.R).bit_length())
            assert record.hits*P.T**2<=128*P.J**2*C.width*record.score


def outer(rng,count):
    stats = []
    for _ in range(count):
        n = rng.randrange(2,8)
        a = [(rng.randrange(n),rng.randrange(n),rng.randrange(5))
             for _ in range(rng.randrange(10))]
        a.extend((i,i+1,rng.randint(1,6)) for i in range(n-1))
        value,x,S = exact(n,a,0,n-1,stats=stats,limit=8000)
        opt = min(sum(c for u,v,c in a if (1<<u)&bits and not (1<<v)&bits)
                  for bits in range(1,1<<(n-1),2))
        assert value==opt==sum(c for i,j,c in a if i in S and j not in S)
        assert div(n,a,x)==[opt]+[0]*(n-2)+[-opt]
        assert all(type(f) is int and 0<=f<=c for f,(_,_,c) in zip(x,a))
    print('exact calls (open uses full M51)',Counter(st for st,_ in stats))
    forced=[]
    assert exact(3,[(0,1,7),(1,2,5)],0,2,stats=forced,limit=0)[0]==5
    assert any(st=='open' for st,_ in forced)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    names()
    small(Random(66),120)
    outer(Random(67),100)
    print('OK: 120 clock histories, 100 independently enumerated exact flows')
