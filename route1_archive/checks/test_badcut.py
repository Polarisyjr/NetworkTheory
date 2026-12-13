"""Check M72 coarea and history bounds independently of a max-flow oracle."""
from random import Random
from badcut import threshold
from cut_sweep import leaves
from transport import transport


def random_sweep(rng):
    n = rng.randint(2,12)
    arcs = [(rng.randrange(n),rng.randrange(n),rng.randint(1,20))
            for _ in range(rng.randint(0,32))]
    # Connect nonterminals to avoid arbitrary potential shifts in this comparison.
    arcs += [(v,0,3) for v in range(2,n)]
    p = [rng.randint(1,6),0]+[rng.randint(-3,9) for _ in range(n-2)]
    drops = [p[a]-p[b] for a,b,_ in arcs]+[-p[0]]
    i = rng.randint(1,6)
    scale = 1<<i
    old = [rng.randint(u,scale*u) for _,_,u in arcs]+[scale]
    J = rng.randint(1,99)
    c = threshold(n,arcs,0,1,i,scale,old,drops,J)
    scores = []
    for level in range(p[0],0,-1):
        side = {v for v in range(n) if p[v]>=level}
        left = [k for k,(a,b,_) in enumerate(arcs) if a in side and b not in side]
        right = [k for k,(a,b,_) in enumerate(arcs) if b in side and a not in side]
        f,r = sum(old[k] for k in left),sum(old[k] for k in right)
        scores.append(2*J*f+r)
        if side==c.side:
            assert (f,r)==(c.out,c.incoming)
            assert c.out_cap==scale*sum(arcs[k][2] for k in left)
            assert c.in_cap==scale*sum(arcs[k][2] for k in right)
            assert c.exceptional==scale*sum(arcs[k][2] for k in right if
                                           2*old[k]>=3*arcs[k][2])
    assert c.area==sum(scores) and 2*J*c.out+c.incoming==min(scores)


def prefix(rng):
    from fractions import Fraction as F
    u = rng.randint(1,100)
    h = F(u)
    peak = -1
    for i in range(1,17):
        d = F(rng.randint(-100,5),100)
        peak = max(peak,d)
        h = min(u,max(h/2,h*(1+d)))
        if 2*h*(1<<i)<3*u:
            assert 4*peak < -1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(72)
    for _ in range(3000):
        random_sweep(rng)
        prefix(rng)
    g = [(0,1,40),(1,2,20),(3,4,1)]
    c = threshold(6,g,0,2,1,2,[80,40,2,30],[1,5,2,-6],20)
    assert c.area==40*(80+5*40) and c.out==40
    print('OK: 3000 coarea sweeps, 3000 edge histories, disconnected component')
    g = [(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16
    cuts = []
    st,_ = transport(3,g,0,2,512,builder=leaves,early=False,cut_trace=cuts)
    assert st=='weak' and not any(b for b,_ in cuts) and any(c for _,c in cuts)
    print('M72 potential drops, full run',sum(c is not None for _,c in cuts),len(cuts))
