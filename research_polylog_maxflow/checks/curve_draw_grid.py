"""Direct skew sampling. No test of a proposed direction, no backtracking."""
from curve_grid import cube
from curve_skew import tree_columns
from random_curve import lift,decode


def run(L,seed,rate=.08):
    import numpy as np
    rng = np.random.default_rng(seed)
    n,raw = cube(L,seed,True)
    edges,c = lift(raw,0,1)
    c = np.array(c,dtype=float)
    u = np.array([w for i,j,w in edges],dtype=float)
    N = len(c)
    D = np.zeros((n,N))
    for i,(a,b,w) in enumerate(edges):
        D[a,i],D[b,i] = 1,-1
    y,g = u/2,np.zeros(N)
    t = 0.
    delta = .16
    power = 6
    stages = cycles = cuts = uphill = swaps = 0
    worst = peak = 0.

    def columns(tree):
        cols = tree_columns(n,edges,tree)
        mat = np.zeros((N,N))
        for i,col in enumerate(cols):
            for j,k in col.items():
                mat[j,i] = k
        return mat

    # Initial tree by Kruskal, with scale rounded to powers of two.
    def metrics():
        s = np.hypot(1/y,1/(u-y))
        return s,(g+1/y-1/(u-y))/(delta*s)

    level = np.frexp(metrics()[0])[1]
    parent = list(range(n))
    def root(i):
        while parent[i]!=i:
            i = parent[i]
        return i
    T = set()
    for i in np.argsort(level,kind='stable'):
        l,r,_ = edges[i]
        a,b = root(l),root(r)
        if a!=b:
            parent[a] = b
            T.add(i)
    mat = columns(T)
    while t<128*N:
        nt = min(128*N,t+.08*(t+1/len(raw)))
        g += (nt-t)/(t+1/len(raw))*(g-c/len(raw))
        t = nt
        stages += 1
        while True:
            s,x = metrics()
            new = np.frexp(s)[1]
            for i in np.flatnonzero(new!=level):
                level[i] = new[i]
                support = np.flatnonzero(mat[:,i])
                if i in T:
                    j = support[np.argmin(level[support])]
                    if level[j]>=level[i]:
                        continue
                    f,e = i,j
                else:
                    j = support[np.argmax(level[support])]
                    if level[j]<=level[i]:
                        continue
                    f,e = j,i
                T.remove(f)
                T.add(e)
                mat = columns(T)
                swaps += 1
            peak = max(peak,float(abs(x).max()))
            if abs(x).max()<=1:
                break
            b = x**(power-2)
            z = b*x
            W = x@z
            # Periodic diagnostic, not used to select a direction.
            if (cycles+cuts)%128==0:
                mask = np.array([i in T for i in range(N)])
                V = mat*s[:,None]/s[None,:]
                V[:,mask] = mat[:,mask]*s[mask]/s[:,None]
                assert abs(V).max()<=2
                assert np.max(np.abs(V+V.T-2*np.eye(N)))<1.e-10
                U = abs(V).T@(b+W/N)
                worst = max(worst,abs(z)@U/(z@z))
            total = abs(z).cumsum()
            i = int(np.searchsorted(total,rng.random()*total[-1],side='right'))
            alpha = np.sign(z[i])*delta*rate
            if i in T:
                g -= alpha*s[i]*mat[:,i]
                cuts += 1
            else:
                y += alpha*mat[:,i]/s[i]
                cycles += 1
            assert min(y)>0 and min(u-y)>0
            xx = metrics()[1]
            uphill += int(xx@(xx**(power-1))>W)
            assert cycles+cuts<500000
        assert max(abs(D@y))<1.e-7
        assert max(abs(mat[:,[i for i in range(N) if i not in T]].T@(g+t*c)))<1.e-6
    result = decode(n,raw,0,1,y)
    assert result
    print(L,N,stages,cycles,cuts,uphill,swaps,round(peak,2),
          round(worst,2),result[0],flush=True)


if __name__=='__main__':
    print('L N stages cycles cuts uphill swaps peak sampled_K flow=cut')
    for L in (3,4,5):
        run(L,L+123)
