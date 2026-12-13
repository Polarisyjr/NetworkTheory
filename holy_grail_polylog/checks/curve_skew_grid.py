"""Numerical walkthrough with accelerated steps, explicit paths and exact output."""
from curve_grid import cube
from curve_skew import tree_columns
from random_curve import lift,decode


def run(L,seed):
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
    stages = cycles = cuts = visits = builds = 0
    worst = prior = 0.

    def make(s):
        # Deterministic diagnostic heuristic, not the weighted cone theorem.
        parents = list(range(n))
        def root(i):
            while parents[i]!=i:
                i = parents[i]
            return i
        T = set()
        for i in np.argsort(s,kind='stable'):
            a,b,_ = edges[i]
            a,b = root(a),root(b)
            if a!=b:
                parents[a] = b
                T.add(i)
        cols = tree_columns(n,edges,T)
        mask = np.array([i in T for i in range(N)])
        mat = np.zeros((N,N))
        for i,col in enumerate(cols):
            for j,k in col.items():
                mat[j,i] = k
        return mask,mat

    def radius(y,g):
        s = np.hypot(1/y,1/(u-y))
        return s,(g+1/y-1/(u-y))/(delta*s)

    def design(mat,mask,s,a,z):
        V = mat*s[:,None]/s[None,:]
        V[:,mask] = mat[:,mask]*s[mask]/s[:,None]
        m = abs(V).T@a
        return V,m,(m@a)/(z@z)

    def pick(weights):
        total = weights.cumsum()
        return int(np.searchsorted(total,rng.random()*total[-1],side='right'))

    mask,mat = make(radius(y,g)[0])
    while t<128*N:
        nt = min(128*N,t+.08*(t+1/len(raw)))
        g += (nt-t)/(t+1/len(raw))*(g-c/len(raw))
        t = nt
        stages += 1
        while True:
            s,x = radius(y,g)
            if max(abs(x))<=1:
                break
            b = x**(power-2)
            z = b*x
            W = x@z
            a = b+W/N
            V,m,K = design(mat,mask,s,a,z)
            prior = max(prior,K)
            if K>32 and np.max(abs(V))>2:
                mask,mat = make(s)
                builds += 1
                V,m,K = design(mat,mask,s,a,z)
            worst = max(worst,K)
            G = V.T@z
            assert abs(G@z-z@z)<1.e-8*(z@z)
            i = pick(z*z)
            while True:
                visits += 1
                out = np.maximum(0.,-z[i]*V[:,i]*z)
                out[i] = max(0.,G[i]*z[i])
                j = pick(out)
                if i==j:
                    break
                i = j
                assert visits<2000000
            if 16*max(2.,K)*abs(G[i])<m[i]:
                continue
            alpha = np.sign(z[i])*delta/max(abs(V[:,i]))
            # Backtrack along the accepted direction, using actual W.
            while True:
                yy,gg = y,g
                if mask[i]:
                    gg = g-alpha*s[i]*mat[:,i]
                else:
                    yy = y+alpha*mat[:,i]/s[i]
                if min(yy)>0 and min(u-yy)>0:
                    _,xx = radius(yy,gg)
                    if sum(xx**power)<W:
                        break
                alpha /= 2
                if abs(alpha)<1.e-10:
                    break
            if abs(alpha)<1.e-10:
                continue
            y,g = yy,gg
            if mask[i]:
                cuts += 1
            else:
                cycles += 1
            assert cycles+cuts<300000
        assert max(abs(D@y))<1.e-7
        # The non-tree columns span the circulation space.
        assert max(abs(mat[:,~mask].T@(g+t*c)))<1.e-6
    result = decode(n,raw,0,1,y)
    assert result
    print(L,N,stages,cycles,cuts,visits,builds,
          round(prior,2),round(worst,2),result[0],flush=True)


if __name__=='__main__':
    print('L N stages cycles cuts visits rebuilds before_K used_K flow=cut')
    for L in (3,4,5):
        run(L,L+123)
