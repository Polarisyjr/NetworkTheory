"""Independent checks of quotient labels, aggregated widths and cut updates."""
from collections import Counter
from fractions import Fraction
from random import Random
from cut_sweep import spanning,leaves
from deficit import div,residual,mass
from family import exact_quality
from harmonic import Potential
from hot import Trace,project
from local import adaptive
from quotient import Boxes
from test_local import samples


def certificates(rng,count):
    queries = 0
    for _ in range(count):
        n,a = samples(rng)
        old = [rng.randint(1,23) for _ in a]
        C = spanning(n,a,old)
        h = [rng.randint(1,60) for _ in a]
        d = [rng.randint(-20,20) for _ in range(n-1)]
        d.append(-sum(d))
        err = C.targets(d)
        B = Boxes(C,a,h,1<<20,8)
        width = [0]*len(err)
        base = [0]*len(err)
        for e,path in enumerate(C.inc):
            for j,_ in path:
                width[j] += h[e]
                base[j] += old[e]
        hot = {j for j,z in enumerate(width) if z>2*base[j]}
        if not hot:
            continue
        queries += 1
        runs,links,b,g = B.shrink(hot,err)
        label = []
        for v in range(n):
            block, = [x for l,r,x in runs if l<=B.left[v]<r]
            label.append(block)
        lifted = [0]*len(b)
        flow = Counter()
        for v,x in enumerate(label):
            lifted[x] += d[v]
        for e,(u,v,_) in enumerate(a):
            x,y = sorted((label[u],label[v]))
            if x!=y:
                flow[x,y] += h[e]
        assert lifted==b and flow=={(x,y):z for x,y,z in g}
        out = B.query(hot,err,8)
        if out:
            coeff,r,W = out
            keys = list(B.boundary(coeff))
            assert len(keys)==len(set(keys))
            assert 8*abs(r)>W==sum(B.mass[k] for k in keys)
        t = max([Fraction(0)]+[Fraction(abs(z),w) for z,w in zip(err,width) if w])
        F = spanning(len(b),g,[z for _,_,z in g])
        caps = [0]*(len(F.parent)-1)
        for path,(_,_,z) in zip(F.inc,g):
            for j,_ in path:
                caps[j] += z
        for z,w in zip(F.targets(b),caps):
            if w:
                t = max(t,Fraction(abs(z),w))
            else:
                assert z==0
        alpha = exact_quality(n,a,old,C)
        for mask in range(1,1<<(n-1)):
            z = abs(sum(v for k,v in enumerate(d) if mask>>k&1))
            W = sum(4*alpha*old[e]+h[e] for e,(i,j,_) in enumerate(a)
                    if ((mask>>i)^(mask>>j))&1)
            assert z<=t*F.quality*W
    print('quotient checks, nonempty',count,queries)


def dynamics():
    rng = Random(77)
    queries = steps = joint = 0
    for _ in range(70):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-12,12)*P.T//512 for _ in range(n)]
        work = Trace()
        assert project(P,spanning(n,a,P.current()),work,audit=True)
        queries += work.queries
        steps += work.steps
        joint += work.joint_moves
    assert joint>0
    print('70 dynamic tests, moves, queries, joint moves',steps,queries,joint)


def examples():
    g = [(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16
    log = []
    st,x = adaptive(3,g,0,2,512,quotient=True,builder=leaves,trace=log)
    assert st=='weak' and len(log)==6 and mass(residual(3,g,x,[512,0,-512]))<=256
    print('M65, full quotient phases, moves',len(log),sum(w.steps for w in log))
    # Large parallel bundle maps to just two hot rows.
    g = [(0,1,1)]*10000
    B = Boxes(leaves(2,g,None),g,[5]*len(g),1024,8)
    _,_,b,arcs = B.shrink({0,1},[10,-10])
    assert len(b)==3 and arcs==[(1,2,50000)]
    assert not B.query({0,1},[10,-10],8)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    certificates(Random(76),240)
    dynamics()
    examples()
