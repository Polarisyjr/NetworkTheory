"""High precision stress test of the actual log-odds scale at a fixed time."""
from decimal import Decimal as D, localcontext
from random import Random
from curve_grid import cube
from random_curve import lift, parameters


def test(L,seed):
    n,g = cube(L,seed,True)
    h,c = lift(g,0,1)
    U = len(g)
    P = parameters(len(g),U)[0]
    p = 8*P
    r = D(1)/(2**36*p*P**2)
    eta = r/(2**14*p*32*P)
    t = D(1)/U
    u = [D(w) for i,j,w in h]
    rng = Random(seed)

    def solve(a):
        H = [1/x**2+1/(w-x)**2 for x,w in zip(a,u)]
        b = [x*f+1/x-1/(w-x)-t*j for x,f,w,j in zip(a,H,u,c)]
        # Ground the last vertex. These grids are connected.
        rows = [[D(0)]*n for _ in range(n)]
        for (i,j,_),f,v in zip(h,H,b):
            for s,d in ((i,1),(j,-1)):
                if i!=n-1:
                    rows[s][i] += d/f
                if j!=n-1:
                    rows[s][j] -= d/f
                rows[s][-1] += d*v/f
        for i in range(n-1):
            assert rows[i][i]>0
            for j in range(i+1,n-1):
                q = rows[j][i]/rows[i][i]
                for k in range(i+1,n):
                    rows[j][k] -= q*rows[i][k]
        v = [D(0)]*n
        for i in reversed(range(n-1)):
            v[i] = (rows[i][-1]-sum(rows[i][j]*v[j] for j in range(i+1,n-1)))/rows[i][i]
        y = [(z-v[i]+v[j])/f for (i,j,_),z,f in zip(h,b,H)]
        balance = [D(0)]*n
        for (i,j,_),x in zip(h,y):
            balance[i] += x
            balance[j] -= x
        assert max(map(abs,balance))<D('1e-80')
        return y,[f.sqrt() for f in H]

    a = [w/2 for w in u]
    for _ in range(12):
        y,H = solve(a)
        if max(abs(f*(x-b)) for x,b,f in zip(y,a,H))<D('1e-70'):
            break
        a = y
    else:
        raise AssertionError('failed to center')
    # Synthetic safe initial state. All arcs are eligible for a reset.
    a = [x+r*rng.choice((-5,5))/(4*f) for x,f in zip(y,H)]
    logbook = []
    touched = []
    nonzero = 0
    while True:
        y,H = solve(a)
        z = [f*(x-b) for x,b,f in zip(y,a,H)]
        assert max(map(abs,z))<=4*r
        logit = [(x/(w-x)).ln() for x,w in zip(y,u)]
        for j,old in enumerate(logbook):
            sq = [(x-b)**2 for x,b in zip(logit,old)]
            assert sum(sq)<=8192*(32*r)**2*r**2*len(set(touched[j:]))
            nonzero += sum(w>=(eta/2)**2 for w in sq)
        logbook.append(logit)
        if max(map(abs,z))<=r:
            break
        weights = [(abs(x)/r)**(p-2) if abs(x)>=r/4 else 0 for x in z]
        target = D(rng.getrandbits(256))*sum(weights)/2**256
        for i,w in enumerate(weights):
            target -= w
            if target<0:
                break
        assert abs(z[i])>=r/4
        a[i] = y[i]
        touched.append(i)
        assert len(touched)<=len(h)
    assert len(touched)==len(h) and nonzero==0
    print('L seed P edits chords logit_reports',L,seed,P,len(touched),
          len(touched)*len(logbook)//2,nonzero)


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 100
        for seed in (126,451):
            test(3,seed)
