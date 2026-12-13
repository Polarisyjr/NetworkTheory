"""Numerical comparison of every trial with the same exact-law tail on the
chain family. The graph is represented with merged source arcs."""
from math import sqrt
from test_barrier_chain import R,drain,trial,run


def replay(h):
    _,tail = trial(h,h)
    assert tail>1
    potential = flow = tail
    true,pressure = {},{}
    for i in range(h,0,-1):
        pressure[i] = potential
        load = drain(potential,True)
        assert load>R/2
        true[i] = sqrt(8)*load+potential/sqrt(8)
        flow += load
        potential += flow

    # Source arcs stay inside the trust region, hence give no positive gain.
    c = R*R/512
    last = [None]
    stats = [0,0,0]

    def visit(prefix,new,rows):
        if prefix==h:
            assert not rows
            return
        assert prefix<new
        old = sum(1+true[i] for i in range(prefix+1,h+1))
        if last[0] is not None:
            assert last[0]==old
        remaining = sum(1+true[i] for i in range(new+1,h+1))
        last[0] = remaining
        loss = sum(4*(drain(pressure[i],True)-d)*(pressure[i]-p) for i,p,d in rows
                   if i>new)
        hit = sum(true[i]**2 for i in range(prefix+1,new+1))
        assert c*remaining<=loss<=2*hit+1e-8
        assert c*remaining<=2*(old-remaining)**2
        assert sqrt(old)-sqrt(remaining)>=sqrt(c/2)/3
        stats[0] += 1
        stats[1] += int(any(sqrt(8)*d+p/sqrt(8)>.5 for _,p,d in rows))
        stats[2] += int(remaining>0)

    calls,_ = run(h,visit=visit)
    assert calls==stats[0]+1 and last[0]==0
    return stats


if __name__=='__main__':
    for h in (32,128,512):
        print('chain, promotions, severe, with remaining tail',h,*replay(h))
