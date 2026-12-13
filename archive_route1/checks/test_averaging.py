"""Direct rational regression for M62 and M63."""
from fractions import Fraction as Rat
from random import Random

from averaging import combine, hidden_cut
from deficit import div


def test_combine(rng,count):
    for _ in range(count):
        n = rng.randrange(2,12)
        K = 4096
        arcs = [(i,i+1,2*K) for i in range(n-1)]
        arcs += [(rng.randrange(n),rng.randrange(n),rng.randint(0,2*K))
                 for _ in range(rng.randrange(50))]
        old = [c for _,_,c in arcs]
        history = []
        for j in range(len(arcs).bit_length()):
            # A signed s-t flow, perturbed by random corrections.
            noise = [rng.randint(-int(r//8),int(r//8)) for r in old]
            z = []
            h = []
            for i,((_,_,c),r) in enumerate(zip(arcs,noise)):
                if i < n-1:
                    h.append(K-r)
                    z.append(r)
                else:
                    h.append(abs(r))
                    z.append(-abs(r))
            history.append((h,z))
            old = h
        x = combine(n,arcs,0,n-1,K,history)
        assert div(n,arcs,x)==[Rat(4*K,5)]+[0]*(n-2)+[-Rat(4*K,5)]
    # A constant chain of signed flows can be feasible on a disconnected graph
    # for one round without being feasible through the required horizon.
    n,K = 2,256
    arcs = [(1,0,2*K)]*4
    z = [-K//4]*4
    assert div(n,arcs,z)==[K,-K]
    assert all(8*abs(v)<=c for v,(_,_,c) in zip(z,arcs))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    test_combine(Random(62),1000)
    for H in (128,256,512,1024,2048):
        K,arcs,h,z = hidden_cut(H)
        # At the next step, even 2*h plus h/8 on forward edges and h/8 on
        # backward edges cannot carry K across the cut {s,a}.
        upper = sum(17*v/8 if a<2<=b else v/8 if b<2<=a else 0
                    for (a,b,_),v in zip(arcs,h))
        assert upper == 25*h[0]/8 < K
        print('H, m, next stage bound / K',H,len(arcs),upper/K)
    print('OK: 1000 histories and 5 potential examples')
