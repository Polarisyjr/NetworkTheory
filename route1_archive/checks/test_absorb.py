from itertools import product
from random import Random
from absorb import least
from harmonic import Potential
from reuse_hot import Epochs,solve
from cut_sweep import leaves
from test_local import samples


def brute(rng):
    passes = 0
    for _ in range(450):
        n = rng.randint(2,6)
        arcs = [(*rng.sample(range(n),2),rng.randint(1,15)) for _ in range(rng.randint(1,12))]
        root = rng.randrange(n)
        d = [rng.randint(-8,8) for i in range(n)]
        d[root] -= sum(d)
        bound = rng.randint(1,4)
        need = list(map(abs,d))
        t = least(n,arcs,need,root,bound)
        found = False
        for other in product(range(bound+1),repeat=n-1):
            x = list(other)
            x.insert(root,0)
            lap = [0]*n
            for u,v,w in arcs:
                val = (x[u]-x[v])*w
                lap[u] += val
                lap[v] -= val
            if all(i==root or lap[i]>=need[i] for i in range(n)):
                if not found:
                    assert t==x
                found = True
                assert all(a<=b for a,b in zip(t,x))
        assert found==(t is not None)
        if found:
            passes += 1
            for mask in range(1<<n):
                cut = sum(w for u,v,w in arcs if (mask>>u^mask>>v)&1)
                mass = sum(z for i,z in enumerate(d) if (mask>>i)&1)
                assert abs(mass)<=bound*cut
    print('exhaustive labels and cut checks, accepted',450,passes)


def layers():
    for r in [2,8,32,128,512]:
        n = 2*r+2
        a = [(i+1,j+r+1,1000+(i*j)%4) for i in range(r) for j in range(r)]
        a += [(0,i+1,999*r) for i in range(r)]
        a += [(i+r+1,n-1,1002*r) for i in range(r)]
        a.append((n-1,0,777*r*r))
        w = [0]*n
        for u,v,c in a:
            w[u] += c
            w[v] += c
        t = least(n,a,w,0,22)
        assert t is not None and max(t)<=22
    print('dense layered widths, order and max label',n,max(t))


def replay(rng):
    exits = 0
    for _ in range(48):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-16,16)*P.T//512 for _ in range(n)]
        w = Epochs()
        assert solve(P,leaves(n,a,None),w,audit=True,absorb_beta=24)
        exits += w.absorb_pass
        if w.absorb_pass:
            assert w.builds==0 and w.queries==0
    assert exits
    print('prescribed trajectories, pre-build exits',48,exits)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    brute(Random(89))
    layers()
    replay(Random(890))
