"""Fixed dyadic time snapshots. Reset the absolute endpoint equation every time."""
from random import Random
from fractions import Fraction as Q
from itertools import product
from random_curve import projection


def instance(rng):
    n = 4
    edges = [(0,1,1),(1,2,1),(2,3,1),(3,0,1),(0,2,1),(3,1,1)]
    m = len(edges)
    c = [rng.randint(-2,2) for _ in edges]
    H = [Q(rng.randint(8,16),8) for _ in edges]
    r = [Q(rng.randint(5,11),16) for _ in edges]
    direction = [rng.choice((-1,1)) for _ in edges]
    q = Q(1,64)

    def signs(x):
        return tuple(d*(z-t)>0 for d,z,t in zip(direction,x,r))

    def data(t,active):
        weights = [w+q*a for w,a in zip(H,active)]
        rhs = [w/2+q*a*b-t*k for w,a,b,k in zip(H,active,r,c)]
        return weights,rhs

    def direct(t):
        for active in product((False,True),repeat=m):
            x = projection(n,edges,*data(t,active))
            if signs(x)==active:
                return x
        raise AssertionError

    def grid(x):
        return Q(round(x*(1<<100)),1<<100)

    flips = 0
    prev = direct(0)
    for t in (Q(1,16),Q(1,8),Q(1,4)):
        answer = direct(t)
        a = signs(prev)
        # An artificial nonconservative error must not enter the new equation.
        noisy = [z+Q(1 if on else -1,1<<12)*d for z,on,d in zip(prev,a,direction)]
        assert signs(noisy)==a
        F,b = data(t,signs(noisy))
        z = [Q(0)]*m
        for _ in range(16):
            load = [p-q*(new-old)*(v-k) for p,new,old,v,k in zip(b,signs(z),a,z,r)]
            z = list(map(grid,projection(n,edges,F,load)))
        assert max(abs(w-v) for w,v in zip(answer,z))<Q(1,1<<86)
        flips += sum(i!=j for i,j in zip(a,signs(answer)))
        prev = answer
    return flips


if __name__=='__main__':
    rng = Random(499)
    print('dyadic snapshots, endpoint sign changes',72,sum(instance(rng) for _ in range(24)))
