"""Exact skew identity, walk accounting and certified objective drops."""
from fractions import Fraction as F
from math import isqrt,ceil
from random import Random

from curve_grid import cube
from curve_skew import choose_tree,data,sample,tree_columns
from deficit import div
from random_curve import lift,parameters


def norm2(y,g,u,delta):
    return ((g+1/y-1/(u-y))/delta)**2/(1/y**2+1/(u-y)**2)


def root(x,bits=100):
    return F(isqrt((x.numerator<<(2*bits))//x.denominator),1<<bits)


def obj(y,g,u,p,delta,upper):
    # Directed rounding before and after exponentiation.
    scale = 1<<160
    def rnd(x):
        return (ceil(x*scale) if upper else int(x*scale))
    return F(sum(rnd(F(rnd(norm2(t,w,c,delta)),scale)**(p//2))
                 for t,w,c in zip(y,g,u)),scale)


def test(d,seed,full):
    rng = Random(seed)
    n,raw = cube(d,seed,True)
    edges,c = lift(raw,0,1)
    N = len(edges)
    u = [F(w) for i,j,w in edges]
    P = parameters(len(raw),len(raw))[0]
    p = 32*P if full else 24
    K = 1<<32
    delta = F(1,2**20*K)
    eps = F(1,2**20*p*K)
    gamma = F(1,2**16*p*K)
    # Opposite arcs use the same primal perturbation. Pin both faces at zero.
    perturb = [rng.randint(-1,1)*delta/32 for _ in raw]+[F(0)]
    if full:
        perturb = [F(0)]*len(perturb)
    y = [w/2+q for w,q in zip(u,perturb*2)]
    pi = [F(0)]*2+[rng.randint(-2,2)*delta for _ in range(n-2)]
    if full:
        pi = [F(0)]*2+[root(F(8))*delta*rng.randrange(2) for _ in range(n-2)]
    g = [pi[i]-pi[j] for i,j,w in edges]
    assert not any(div(n,edges,y))
    s,x = [],[]
    for t,w,k in zip(y,g,u):
        H = 1/t**2+1/(k-t)**2
        scale = root(H,76)
        estimate = (w+1/t-1/(k-t))/(delta*scale)
        estimate = F(round(estimate*2**76)+rng.randint(-1,1),2**76)
        if full:
            estimate = F(round(estimate))
        assert (1-eps)**2*H<=scale**2<=(1+eps)**2*H
        assert abs(estimate-(w+1/t-1/(k-t))/(delta*root(H)))<eps/2
        s.append(scale)
        x.append(estimate)
    assert 1<=max(map(abs,x))<2
    floor = sum(t**p for t in x)/N
    a = [t**(p-2)+floor for t in x]
    tree,P0 = choose_tree(n,edges,a,s)
    cols = tree_columns(n,edges,tree)
    aa,z,v,G,m = data(cols,tree,x,s,p)
    assert a==aa
    Z = sum(w*w for w in z)
    D = sum(b*c for b,c in zip(a,m))
    assert D<=28*(1+8*P0)*Z and D<=K*Z
    assert sum(w*b for w,b in zip(z,G))==Z
    assert sum(t*t for t in a)<=28*Z
    traffic = 0
    for i,col in enumerate(cols):
        if i in tree:
            for e in range(N):
                if e not in tree:
                    assert sum(row*col.get(j,0) for j,row in cols[e].items())==0
        else:
            assert not any(div(n,edges,[col.get(j,0) for j in range(N)]))
        for j,k in v[i].items():
            if j!=i:
                assert v[j][i]==-k
        loss = sum(max(0,-z[i]*k*z[j]) for j,k in v[i].items() if j!=i)
        gain = sum(max(0,z[i]*k*z[j]) for j,k in v[i].items() if j!=i)
        assert z[i]**2+gain-loss==z[i]*G[i]
        traffic += loss
    assert 2*traffic<=9*D
    before = obj(y,g,u,p,delta,False)
    steps = 0
    applied = set()
    for _ in range(6 if full else 20):
        i,count = sample(rng,z,v,G,m,K)
        steps += count
        if i is None or i in applied:
            continue
        applied.add(i)
        assert z[i]*G[i]>0 and 16*K*abs(G[i])>=m[i]
        L = sum(map(abs,v[i].values()))
        alpha = gamma*3/(4*L)
        amp = (1 if z[i]>0 else -1)*delta*alpha
        yy,gg = y[:],g[:]
        for j,r in cols[i].items():
            if i in tree:
                gg[j] -= amp*s[i]*r
            else:
                yy[j] += amp*r/s[i]
        assert not any(div(n,edges,yy))
        assert sum(h*abs(b-a)+abs(r-q)/h for h,a,b,q,r in
                   zip(s,y,yy,g,gg))==delta*alpha*L
        after = obj(yy,gg,u,p,delta,True)
        assert before-after>=p*gamma*m[i]/(64*K*L)
        assert before-after>=p*gamma*before/(128*K*N)
    assert applied
    print('grid power N ceil(D/Z) visits cycles cuts',
          d,p,N,ceil(D/Z),steps,len(applied-tree),len(applied&tree))


if __name__=='__main__':
    test(3,126,True)
    test(3,126,False)
    test(4,127,False)
