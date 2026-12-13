"""Audit all dyadic intervals against direct rational circulation solves."""
from fractions import Fraction as F
from random import Random
from curve_grid import cube
from curve_separator import build,leaf,replace,report
from random_curve import lift,projection


def test(d,seed):
    n,g = cube(d,seed,True)
    arcs,c = lift(g,0,1)
    N = len(arcs)
    # Keep the two orientations adjacent in the interval tree.
    order = [i+j for i in range(N//2) for j in (0,N//2)]
    position = {x:i for i,x in enumerate(order)}
    rng = Random(seed)
    a = [F(u,2) for s,t,u in arcs]
    H = [0]*N
    b = [0]*N
    def item(i):
        x = a[i]
        v = arcs[i][2]-x
        H[i] = 1/x**2+1/v**2
        b[i] = H[i]*x+1/x-1/v
        return leaf(i,arcs[i],H[i],b[i],c[i],x)
    root = build([item(i) for i in order])
    t = F(0)
    states = [(root,t,a[:],H[:],[F(0)]*N)]
    counts = [0,0,0]
    intervals = 0
    tol = F(1,1<<10)
    for j in range(1,17):
        if j%3:
            t += F(1,1<<rng.randrange(11,15))
        else:
            i = rng.randrange(N)
            a[i] += F(rng.choice((-1,1)),1<<9)
            root = replace(root,N,position[i],item(i))
        y = projection(n,arcs,H,[x-t*w for x,w in zip(b,c)])
        z = [u-v for u,v in zip(y,a)]
        k = 1
        while j%k==0:
            old,s,A,h,x = states[j-k]
            table,cost = report(old,root,s,t,tol)
            intervals += 1
            counts = [a0+b0 for a0,b0 in zip(counts,cost)]
            for i in range(N):
                if i in table:
                    assert table[i]==(x[i],z[i])
                else:
                    assert (A[i],h[i])==(a[i],H[i])
                    assert H[i]*(z[i]-x[i])**2<=tol**2
            k *= 2
        states.append((root,t,a[:],H[:],z))
    assert counts[1]>0 and 0<counts[2]<N*intervals
    print('grid',d,'intervals',intervals,'dense',N*intervals,
          'visited pruned emitted',*counts)


if __name__=='__main__':
    for d in (3,4,5):
        test(d,d+123)
