"""Adaptive stress replay on an oriented cycle. Versions deliberately span scales."""
from random import Random
from curve_stream import Stream


def test(seed):
    rng = Random(seed)
    n = 15
    root = [1.]*n
    y = [0.]*n
    g = [0.]*n
    def draw(i):
        # For the projection vv^T/(v^Tv), row j has mass v_j^2/(v^Tv).
        slot = rng.random()*sum(t*t for t in root)
        for j,z in enumerate(root):
            slot -= z*z
            if slot<0:
                return j,root[i]/z
        raise AssertionError('empty draw')

    factor = 2**.25
    tracker = Stream(root,y,g,8,.016)
    clocks = [0,0]
    def readback(j,which):
        clocks[which] += 1
        assert i==j
        return (y,g)[which][j]
    peak = 0.
    for t in range(176):
        # Impulse signs depend on prior sampled answers. The two extreme
        # coordinates exchange places after going up and down eight octaves.
        if t%11==10:
            i = rng.randrange(2,n)
            new = root[i]*rng.choice((factor,1/factor))
        else:
            j = t-t//11
            i = j%2
            new = root[i]*(factor if (j//80)==i else 1/factor)
        F = .03 if tracker.g[i]/root[i]<tracker.y[i]*root[i]+.01 else -.03
        norm2 = sum(z*z for z in root)
        for j,w in enumerate(root):
            q = root[i]*w/norm2
            y[j] -= F*q/w
            g[j] += F*((i==j)-q)*w
        dirty = tracker.update(i,F,draw,root,new,readback)
        root[i] = new
        assert i in dirty and clocks==tracker.reads
        assert abs(sum(g))<1.e-8 and max(y)-min(y)<1.e-9
        for j,z in enumerate(root):
            assert tracker.high[j]<=tracker.ratio*z and z<=tracker.ratio*tracker.low[j]
            peak = max(peak,abs(tracker.y[j]-y[j])*z,abs(tracker.g[j]-g[j])/z)
    assert min(clocks)>5 and peak<.1
    assert tracker.calls==4*sum(q*(q+1) for q in tracker.seen)
    return tracker.calls,tracker.clips,*tracker.reads


if __name__=='__main__':
    trials = [test(i) for i in range(8)]
    print('trials samples clips flow_reads dual_reads',len(trials),*map(sum,zip(*trials)))
