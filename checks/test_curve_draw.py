"""One-step expectations with dyadic steps and arbitrary individual MST edits."""
from fractions import Fraction as F
from random import Random
from curve_grid import cube
from curve_skew import data,tree_columns
from random_curve import lift,parameters
from test_curve_skew import norm2,root


def down(x):
    k = x.numerator.bit_length()-x.denominator.bit_length()
    v = F(2)**k
    return v if v<=x else v/2


def tree_test(n,edges,rng,s):
    N = len(edges)
    def kruskal(levels):
        parent = list(range(n))
        def find(i):
            while parent[i]!=i:
                i = parent[i]
            return i
        tree = set()
        for j in sorted(range(N),key=levels.__getitem__):
            u,v,w = edges[j]
            a,b = find(u),find(v)
            if a!=b:
                parent[a] = b
                tree.add(j)
        return tree
    levels = [rng.randrange(-4,5) for _ in s]
    seq = [(rng.randrange(N),rng.randrange(-4,5)) for _ in range(60)]
    seq += [(j,down(x).numerator.bit_length()-down(x).denominator.bit_length())
            for j,x in enumerate(s)]
    T = kruskal(levels)
    cols = tree_columns(n,edges,T)
    swaps = 0
    for i,v in seq:
        levels[i] = v
        if i in T:
            j = min(cols[i],key=levels.__getitem__)
            if levels[j]>=v:
                continue
            e,f = j,i
        else:
            j = max(cols[i],key=levels.__getitem__)
            if levels[j]<=v:
                continue
            e,f = i,j
        T.remove(f)
        T.add(e)
        swaps += 1
        cols = tree_columns(n,edges,T)
        assert sum(levels[j] for j in T)==sum(levels[j] for j in kruskal(levels))
    assert sum(levels[j] for j in T)==sum(levels[j] for j in kruskal(levels))
    return T,cols,swaps


def test(d,seed,full):
    n,raw = cube(d,seed,True)
    edges,_ = lift(raw,0,1)
    N = len(edges)
    rng = Random(seed)
    K = 1024
    p = 32*parameters(len(raw),len(raw))[0] if full else 32
    delta = F(1,2**20*K)
    gamma = F(1,2**16*p*K)
    s0 = root(F(8),48)
    u = [F(w) for a,b,w in edges]
    y = [w/2 for w in u]
    # Both faces are pinned to zero. No contribution from the large return arc.
    pi = [0,0]+[rng.randrange(2) for _ in range(n-2)]
    x = [F(pi[a]-pi[b]) for a,b,w in edges]
    g = [xi*delta*s0 for xi in x]
    s = [root(8/w**2,48) for w in u]
    eps = F(1,2**20*p*K)
    assert all((1-eps)**2*8<=w*w*t*t<=8 for w,t in zip(s,u))
    assert max(map(abs,x))==1
    T,cols,swaps = tree_test(n,edges,rng,s)
    a,z,v,G,m = data(cols,T,x,s,p)
    Z = sum(t*t for t in z)
    assert sum(abs(t)*b for t,b in zip(z,m))<=K*Z
    floor = sum(t**p for t in x)/N
    assert sum(t*b for t,b in zip(G,z))==Z
    # Outward rounding for a rigorous bound on each power change.
    scale = 1<<144
    def term(i,a,b):
        val = norm2(a,b,u[i],delta)
        lo = int(val*scale)
        return (lo**(p//2)//scale**(p//2-1),
                (lo+1)**(p//2)//scale**(p//2-1)+1)
    base = [term(i,y[i],g[i]) for i in range(N)]
    mass = drop = cost = 0
    rising = tried = 0
    rates = set()
    for i,t in enumerate(z):
        if not t:
            continue
        assert max(map(abs,v[i].values()))<=2
        unit = delta*(s[i] if i in T else 1/s[i])
        # Exercise nonuniform valid step ceilings on purpose.
        step = down(unit*gamma/(2+i%3))
        alpha = step/unit
        U = gamma/alpha
        assert 2<=U<8
        rates.add(U)
        weight = abs(t)*U
        assert weight*alpha==abs(t)*gamma
        mass += weight
        amp = step*(1 if t>0 else -1)
        lo = hi = variation = 0
        for j,r in cols[i].items():
            yy,gg = y[j],g[j]
            if i in T:
                gg -= amp*r
            else:
                yy += amp*r
            l,h = term(j,yy,gg)
            lo += base[j][0]-h
            hi += base[j][1]-l
            variation += abs(y[j]-yy)*s[j]+abs(g[j]-gg)/s[j]
        cost += weight*(1+variation/(delta*gamma))
        drop += weight*F(lo,scale)
        tried += 1
        rising += hi<0
    assert len(rates)>1 and 0<rising<tried
    assert mass*floor<=K*Z
    assert drop>=p*gamma*Z/2
    assert cost*floor<=2*K*Z
    assert cost*p*gamma*floor<=4*K*drop
    print('side power swaps active uphill rates',d,p,swaps,tried,rising,len(rates))


if __name__=='__main__':
    test(3,126,True)
    test(4,127,False)
    test(5,128,False)
