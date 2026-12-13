"""Local residual energy and an obstruction on wired unit cubical ladders."""
from fractions import Fraction as F
from random import Random
from curve_grid import cube
from random_curve import lift,projection
from deficit import div


def test_energy():
    n,raw = cube(3,126,True)
    edges,_ = lift(raw,0,1)
    rng = Random(123)
    S = [F(2) for _ in edges]
    b = [F(2*w) for u,v,w in edges]
    pi = [F(0)]*n
    energy = bound = drops = F(0)
    m = 0
    def trial():
        return [(p+pi[u]-pi[v])/(s*s)
                for (u,v,w),p,s in zip(edges,b,S)]
    def check(Y):
        out = trial()
        return sum((s*(x-y))**2 for s,x,y in zip(S,out,Y))/2
    def solve():
        return projection(n,edges,[s*s for s in S],b)
    y = solve()
    for j in range(15):
        i = rng.randrange(len(edges))
        x = trial()
        if j%3==1:
            t = S[i]*2 if S[i]==2 else S[i]/2
            b[i] += (t*t-S[i]**2)*x[i]
            S[i] = t
        else:
            b[i] += S[i]*F(rng.choice((-1,1)),4)
        change = ((trial()[i]-y[i])*S[i])**2/2
        bound += change
        y = solve()
        assert check(y)<=energy+change
        for _ in range(4):
            x = trial()
            r = div(n,edges,x)
            v = max(range(n),key=lambda v:abs(r[v]))
            den = sum(1/s**2 for s,(u,w,_) in zip(S,edges) if v in (u,w))
            start = check(y)
            pi[v] -= r[v]/(2*den)
            drops += 3*r[v]**2/(8*den)
            assert start-check(y)==3*r[v]**2/(8*den)
            m += 1
        energy = check(y)
        assert energy+drops<=bound
    print('single edits local moves energy telescopes',j+1,m,True)


def geometry(k):
    # Cube of side k+2. All rungs end on the two rails, not on terminals.
    graph = []
    def path(points):
        for u,v in zip(points,points[1:]):
            assert sum(abs(x-y) for x,y in zip(u,v))==1
            graph.append((u,v))
    path([(i,0,0) for i in range(1,k+1)])
    for z in range(1,k+1):
        path([(x,y,z) for x in range(1,k+1)
              for y in (range(k) if x%2 else reversed(range(k)))])
    path([(1,0,z) for z in reversed(range(k+1))])
    path([(k,0,z) for z in range(k+1)])
    path([(0,0,k),(1,0,k)])
    path([(k,0,k),(k+1,0,k)])
    assert len(set(map(frozenset,graph)))==len(graph)==k**3+2*k+1
    assert all(min(p)>=0 and max(p)<=k+1 for e in graph for p in e)
    return graph


def ladder(k,return_ratio):
    # Backward recurrence normalized to voltage 1 at the final rung.
    D = [F(1)]
    I = 1/(2+1/return_ratio)
    length = k*k-1
    for _ in range(k):
        I += D[-1]/length
        D.append(D[-1]+2*I)
    scale = 1/(D[-1]+(k-1)*I)
    assert I/D[-1]<=F(2,k)
    assert D[-1]*scale>=F(1,3)
    assert all(a>=D[-1]/2 for a in list(reversed(D))[1:k//8+1])
    load = sum(D[:-1])*scale
    assert load>=F(k,48)
    return load


def direct(k):
    graph = geometry(k)
    idx = {(0,0,k):0,(k+1,0,k):1}
    g = [(idx.setdefault(u,len(idx)),idx.setdefault(v,len(idx)),1)
          for u,v in graph]
    edges,c = lift(g,0,1)
    w = [F(1) if i!=len(g) else F(1,len(g)**2)
         for i in range(len(g)+1)]*2
    ell = [F(i==0) for i in range(len(w))]
    q = projection(len(idx),edges,w,ell)
    x = [abs(a-b) for a,b in zip(ell,q)]
    rung = slice(k-1,k-1+k*(k*k-1))
    assert sum(x[rung])+sum(x[len(g)+1:][rung])==ladder(k,F(len(g)**2))
    print('direct augmented comparison',k,len(edges))


if __name__=='__main__':
    test_energy()
    direct(4)
    for k in (8,16,32,64):
        m = k**3+2*k+1
        if k<=32:
            geometry(k)
        lower = min(ladder(k,r) for r in (F(1,m*m),F(1),F(m*m)))
        print('rail length floor_rung_load',k,int(lower))
