"""M70. Explicit checks of successive-stage interactions and exact outer flow."""
from collections import Counter
from fractions import Fraction as Rat
from random import Random

from cut_sweep import leaves
from deficit import div, residual, mass
from transport import exact, transport, horizon


def complete(a,t,K):
    trace = []
    st,x = transport(t+1,a,0,t,K,trace=trace,builder=leaves,early=False)
    assert st=='weak'
    m,L = len(a),len(trace)
    positive = sum(max(0,z.interaction) for z in trace)
    assert positive<=m*L and trace[-1].anchor>=Rat(1,4)
    assert 8*mass(residual(t+1,a,x,[K]+[0]*(t-1)+[-K]))<=7*K
    print('m, epochs, moves, positive interactions, final anchor/K',m,L,
          sum(z.moves for z in trace),round(float(positive),6),
          round(float(trace[-1].anchor),6))


def high_precision():
    a = [(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16
    L = horizon(len(a))
    tr = []
    st,_ = transport(3,a,0,2,512,trace=tr,builder=leaves,precision=64*L,early=False)
    assert st=='weak' and len(tr)==L and tr[-1].anchor>=Rat(1,4)
    peak = max(row.excess for row in tr)
    assert peak<=1700*L*len(a)
    print('M71, precision factor, peak excess, anchor/K, moves',
          64*L,round(float(peak),6),round(float(tr[-1].anchor),6),sum(row.moves for row in tr))


def sample(rng,count):
    for _ in range(count):
        n = rng.randrange(2,6)
        a = [(i,i+1,1024) for i in range(n-1)]
        a += [(rng.randrange(n),rng.randrange(n),rng.randrange(1,1025))
              for _ in range(rng.randrange(6))]
        tr = []
        transport(n,a,0,n-1,512,rounds=3,audit=True,early=False,trace=tr)
        assert len(tr)==3
        assert tr[0].anchor>=Rat(15,16)


def check_exact():
    stats = []
    for a in [[(0,1,5),(1,2,3)],[(0,1,2),(1,2,4),(0,2,5)],[(1,0,2)]]:
        f,x,S = exact(3,a,0,2,stats=stats)
        assert f==min(sum(u for i,j,u in a if i in side and j not in side)
                      for side in ({0},{0,1}))
        assert div(3,a,x)==[f,0,-f]
        assert f==sum(u for i,j,u in a if i in S and j not in S)
    print('exact calls',Counter(stats))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    complete([(0,1,1024)],1,512)
    complete([(0,1,1024),(1,2,1024)],2,512)
    complete([(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16,2,512)
    sample(Random(70),30)
    print('OK: 30 short trajectories')
    check_exact()
    high_precision()
