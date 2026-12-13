"""Paired updates for the same face-to-face grids as curve_draw_grid."""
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
    q = N//2
    def tau(s):
        return np.minimum(s[:q],s[q:])
    D = np.zeros((n,N))
    for i,(a,b,w) in enumerate(edges):
        D[a,i],D[b,i] = 1,-1
    y,g = u/2,np.zeros(N)
    t = 0.
    delta = .16
    power = 6
    stages = common = cycles = cuts = uphill = swaps = 0
    worst = peak = 0.

    def columns(tree):
        cols = tree_columns(n,edges[:q],tree)
        mat = np.zeros((q,q))
        for i,col in enumerate(cols):
            for j,k in col.items():
                mat[j,i] = k
        return mat

    # Initial tree by Kruskal, with scale rounded to powers of two.
    def metrics():
        s = np.hypot(1/y,1/(u-y))
        return s,(g+1/y-1/(u-y))/(delta*s)

    level = np.frexp(tau(metrics()[0]))[1]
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
            lo = tau(s)
            new = np.frexp(lo)[1]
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
            mask = np.zeros(q,dtype=bool)
            mask[list(T)] = True
            plus,minus = s[:q],s[q:]
            hi = np.maximum(plus,minus)
            d = 1+(lo/hi)**2
            r = (lo/plus)**2/d
            rr = (lo/minus)**2/d
            local = (plus*z[:q]+minus*z[q:])/(hi*d)
            net = lo*(z[:q]/plus-z[q:]/minus)
            net[mask] /= d[mask]
            w = np.concatenate((local,net))
            if (common+cycles+cuts)%128==0:
                # Each block contains changes in normalized coordinates.
                V = np.zeros((N,N))
                V[:q,:q] = np.diag(plus/hi)
                V[q:,:q] = np.diag(minus/hi)
                A,B = V[:q,q:],V[q:,q:]
                A[:,~mask] = (plus*r)[:,None]*mat[:,~mask]/lo[~mask]
                B[:,~mask] = -(minus*rr)[:,None]*mat[:,~mask]/lo[~mask]
                A[:,mask] = mat[:,mask]*lo[mask]/plus[:,None]
                B[:,mask] = -mat[:,mask]*lo[mask]/minus[:,None]
                assert abs(V).max()<=2
                assert np.isclose(z@(V@w),z@z)
                worst = max(worst,abs(w)@(abs(V).T@(b+W/N))/(z@z))
            total = abs(w).cumsum()
            i = int(np.searchsorted(total,rng.random()*total[-1],side='right'))
            alpha = np.sign(w[i])*delta*rate
            j = i-q
            if i<q:
                y[i] += alpha/hi[i]
                y[i+q] += alpha/hi[i]
                common += 1
            elif j in T:
                dv = alpha*lo[j]*mat[:,j]
                g[:q] -= dv
                g[q:] += dv
                cuts += 1
            else:
                dy = alpha*mat[:,j]/lo[j]
                y[:q] += r*dy
                y[q:] -= rr*dy
                cycles += 1
            assert min(y)>0 and min(u-y)>0
            xx = metrics()[1]
            uphill += int(xx@(xx**(power-1))>W)
            assert common+cycles+cuts<500000
        assert max(abs(D@y))<1.e-7
        h = g+t*c
        assert max(abs(h[:q]+h[q:]))<1.e-6
        assert max(abs(mat[:,[i for i in range(q) if i not in T]].T@h[:q]))<1.e-6
    result = decode(n,raw,0,1,y)
    assert result
    print(L,N,stages,common,cycles,cuts,uphill,swaps,round(peak,2),
          round(worst,2),result[0],flush=True)


if __name__=='__main__':
    print('L N stages common cycles cuts uphill swaps peak sampled_K flow=cut')
    for L in (3,4,5):
        run(L,L+123)
