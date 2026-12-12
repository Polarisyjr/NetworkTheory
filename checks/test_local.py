"""M74-75. Independent cut enumeration and audits of deferred evaluation."""
from random import Random
from cut_sweep import spanning,leaves
from deficit import div,mass,residual
from kernel import assemble,connected
from local import Work,local,adaptive,Potential


def samples(rng):
    n = rng.randrange(3,8)
    a = [(i,i+1,512) for i in range(n-1)]
    a.extend((rng.randrange(n),rng.randrange(n),rng.randrange(1,513)) for _ in range(7))
    return n,[e for e in a if e[0]!=e[1]]


def certificates(rng,reps):
    from family import exact_quality
    total = 0
    for _ in range(reps):
        n,a = samples(rng)
        old = [rng.randrange(1,16) for _ in a]
        h = [rng.randrange(1,40) for _ in a]
        C = spanning(n,a,old)
        d = [rng.randint(-60,60) for _ in range(n-1)]
        d.append(-sum(d))
        r = C.targets(d)
        width = [0]*len(r)
        active = [set() for _ in r]
        for e,path in enumerate(C.inc):
            for j,_ in path:
                width[j] += old[e]
                if h[e]>2*old[e]:
                    active[j].add(e)
        done = set()
        beta = 1
        from fractions import Fraction
        maxratio = Fraction(0)
        for j in range(len(r)):
            if j in done:
                continue
            if not active[j]:
                if width[j]:
                    maxratio = max(maxratio,Fraction(abs(r[j]),width[j]))
                else:
                    assert not r[j]
                continue
            rows,heavy = connected(j,C.inc,active)
            assert not done.intersection(rows)
            done.update(rows)
            obj = assemble(C,a,rows,heavy,width,h,r)
            total += 1
            k = len(obj.nodes)
            w = [u for _,_,u in obj.arcs]
            B = spanning(k,obj.arcs,w)
            beta = max(beta,B.quality)
            cap = [0]*(len(B.parent)-1)
            for path,v in zip(B.inc,w):
                for t,_ in path:
                    cap[t] += v
            errors = B.targets(obj.demand)
            for z,v in zip(errors,cap):
                if v:
                    maxratio = max(maxratio,Fraction(abs(z),v))
                else:
                    assert z==0
            cut = obj.violation(8)
            if cut:
                coeff,z,W = cut
                assert 8*abs(z)>W and z==sum(r[t]*s for t,s in coeff.items())
                signs = [sum(coeff.get(t,0)*s for t,s in path) for path in C.inc]
                assert all(abs(s)<=1 for s in signs)
                assert sum(v*abs(s) for v,s in zip(h,signs))<=2*W
        alpha = exact_quality(n,a,old,C)
        for mask in range(1,1<<(n-1)):
            err = abs(sum(z for i,z in enumerate(d) if (mask>>i)&1))
            boundary = [e for e,(x,y,_) in enumerate(a) if ((mask>>x)^(mask>>y))&1]
            bound = sum(alpha*old[e]+(h[e] if h[e]>2*old[e] else 0) for e in boundary)
            assert err<=beta*maxratio*bound
    print('kernel certificates, independent original cuts',total,reps)


def dynamics(rng,reps):
    steps = joined = peak = 0
    for _ in range(reps):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-12,12)*P.T//512 for _ in range(n)]
        C = spanning(n,a,P.current())
        work = Work()
        assert local(P,C,work,audit=True)
        steps += work.steps
        joined += work.joined
        peak = max(peak,work.peak)
    assert joined and peak>=2
    print('arbitrary starting potentials, steps, kernel steps, peak',reps,steps,joined,peak)


def end_to_end():
    a = [(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16
    tr = []
    st,x = adaptive(3,a,0,2,512,builder=leaves,trace=tr)
    assert st=='weak' and len(tr)==len(a).bit_length()
    assert all(0<=z<=c for z,(_,_,c) in zip(x,a))
    assert mass(residual(3,a,x,[512,0,-512]))<=256
    print('M65 example, full phases',len(tr),sum(w.steps for w in tr))
    st,x = adaptive(2,[(0,1,128)],0,1,64,check_quality=True)
    assert st=='weak' and div(2,[(0,1,128)],x)[0]>=32
    a = [(0,1,512),(1,2,512),(0,2,512)]
    P = Potential(3,a,0,2,256,4)
    P.p[0] = -P.T*30//512
    w = Work()
    assert local(P,spanning(3,a,P.current()),w,limit=1) is None
    assert w.reason=='path component'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    certificates(Random(74),240)
    dynamics(Random(75),120)
    end_to_end()
