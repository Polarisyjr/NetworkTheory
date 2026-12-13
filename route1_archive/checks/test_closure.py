"""M79. Independent verification of omitted-row leakage and closure selection."""
from closure import Influence
from local import adaptive,Potential
from reuse_hot import Epochs,solve
from cut_sweep import spanning,leaves
from test_local import samples,Random


def closure_trials(rng,count):
    small = 0
    for _ in range(count):
        n,a = samples(rng)
        w = [rng.randrange(1,12) for _ in a]
        C = spanning(n,a,w)
        old = [0]*(len(C.parent)-1)
        for e,path in enumerate(C.inc):
            for j,_ in path:
                old[j] += w[e]
        h = w.copy()
        I = Influence(C.inc,h,old)
        for _ in range(20):
            e = rng.randrange(len(a))
            v = rng.choice([1,10,50,250,w[e]])
            I.change(e,v-h[e])
            h[e] = v
            H = [0]*len(old)
            for val,path in zip(h,C.inc):
                for j,_ in path:
                    H[j] += val
            hot = {j for j,z in enumerate(H) if z>2*old[j]}
            seeds = {j for j in hot if rng.randint(0,3)==0}
            U = I.select(seeds,hot)
            assert seeds<=U and len(U)<=len(hot)
            if not hot<=U:
                assert I.stable(U)
                small += int(bool(U))
            leak = [0]*len(old)
            for val,path in zip(h,C.inc):
                if any(j in U for j,_ in path):
                    for j,_ in path:
                        leak[j] += val
            assert all(v<=2*old[j] for j,v in enumerate(leak) if j not in U)
    print('dynamic closure tests, strict reductions with retained rows',20*count,small)


def local_trials(rng,count):
    totals = [0]*5
    for _ in range(count):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-12,12)*P.T//512 for _ in range(n)]
        C = spanning(n,a,P.current())
        w = Epochs()
        assert solve(P,C,w,audit=True,selective=True)
        totals = [x+y for x,y in zip(totals,[w.peak,w.hot_peak,w.builds,w.avoided,w.joint_moves])]
    assert totals[0]<totals[1] and all(totals)
    print('sum of selected peaks, all peaks, builds, exits without seeds, joint moves',totals)
    g = [(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16
    assert adaptive(3,g,0,2,512,quotient='selective',builder=leaves)[0]=='weak'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    closure_trials(Random(79),250)
    local_trials(Random(77),100)
