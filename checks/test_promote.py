from random import Random
from promote import Promotion
from reuse_hot import solve,Epochs
from test_local import samples,spanning,leaves,adaptive,Potential
from deficit import residual,mass


def test(rng):
    feasible = mixed = 0
    for _ in range(120):
        n,a = samples(rng)
        w = [rng.randint(2,20) for _ in a]
        h = w.copy()
        C = spanning(n,a,w)
        old = [0]*(len(C.parent)-1)
        for e,path in enumerate(C.inc):
            for j,_ in path:
                old[j] += w[e]
        J,B,beta = 3,rng.randint(2,16),rng.randint(1,3)
        P = Promotion(C,a,h,old,J,B,beta,anchor=0)
        b = [0]*n
        U = set()
        for _ in range(25):
            e = rng.randrange(len(a))
            z = rng.randint(1,100)
            P.change(e,z-h[e])
            h[e] = z
            d = residual(n,a,h,b)
            err = C.targets(d)
            assert U.issubset(P.settle(err))
            U = P.terminals.copy()
            P.audit(err)
            if 0<len(U)<n:
                mixed += 1
            # Contract every non-terminal into one point. Check all cuts there.
            ok = True
            for k in range(1,1<<len(U)):
                X = {v for i,v in enumerate(sorted(U)) if k>>i&1}
                cap = sum(y for (i,j,_),y in zip(a,h) if (i in X)!=(j in X))
                if J*abs(sum(d[v] for v in X))>beta*cap:
                    ok = False
                    break
            if not ok:
                continue
            feasible += 1
            for k in range(1,1<<(n-1)):
                r = abs(sum(z for v,z in enumerate(d) if (k>>v)&1))
                cost = sum((B*C.quality*x+(B+beta)*y) for (i,j,_),x,y in zip(a,w,h)
                           if (k>>i^k>>j)&1)
                assert J*r<=cost
    assert mixed and feasible
    print('settlements, partial terminal sets, projected passes',3000,mixed,feasible)


def trajectories(rng):
    exits = builds = steps = peak = 0
    for i in range(84):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-16,16)*P.T//512 for _ in range(n)]
        w = Epochs()
        assert solve(P,spanning(n,a,P.current()),w,audit=True,promotion=(1 if i%2 else 64,4))
        exits += w.label_pass
        builds += w.builds
        steps += w.joint_moves
        peak = max(peak,w.terminal_peak)
    assert exits and builds and steps
    print('84 trajectories, early passes, builds, joint steps, peak',exits,builds,steps,peak)
    a = [(0,1,128),(1,2,128),(1,0,9),(2,0,29)]
    st,x = adaptive(3,a,0,2,64,builder=leaves,quotient='promote',height=2,audit=True)
    assert st=='weak' and mass(residual(3,a,x,[64,0,-64]))<=32


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    test(Random(90))
    trajectories(Random(900))
