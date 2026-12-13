"""Tests of the mixed residual and forest repair; dense, accelerated steps."""
from itertools import product
import numpy as np

from curve_frame_bands import incidence,contract


def instance(side,neck):
    points = list(product(range(2 if neck else side),range(side),range(side)))
    ids = {p:i for i,p in enumerate(points)}
    edges = []
    for p in points:
        for j in range(3):
            v = tuple(x+int(k==j) for k,x in enumerate(p))
            if v not in ids:
                continue
            if neck and p[0]==0 and p[1]<side//2<=v[1] and p[2]!=0:
                continue
            edges.append((ids[p],ids[v]))
    return len(ids),edges


def frame(D,s):
    F = D/s
    lam,U = np.linalg.eigh(F@F.T)
    B = (U[:,1:]/np.sqrt(lam[1:]))@U[:,1:].T
    H = D.T@B
    # One dependent column already, then duplicate all columns nonuniformly.
    H = np.hstack([H*.6,H*.8])
    assert np.linalg.norm((H/s[:,None])@(H/s[:,None]).T-np.linalg.pinv(F)@F)<1e-8
    return H


def identities(n,edges,rng):
    D = incidence(n,edges)
    m = D.shape[1]
    base = 2.**rng.uniform(-2,2,m)
    H = frame(D,base)
    d = H.shape[1]
    low,high,minmass,loss = np.inf,0,1,0
    for _ in range(40):
        s = base*2.**rng.uniform(-1.5,1.5,m)
        A = H/s[:,None]
        C = 3.
        x = rng.uniform(-1.6,1.6,m)
        b = abs(x)**8
        z = b*x
        q = H.T@rng.normal(size=m)
        q *= np.sqrt(m)*rng.uniform(.5,2)/np.linalg.norm(q)
        r = np.linalg.norm(q)/np.sqrt(m)
        w = r**8*q
        F = np.mean(abs(x)**10)+r**10
        if F<=2:
            continue
        u,v = z-A@w,A.T@z
        Z = z@z+w@w
        ratio = (u@u+v@v)/Z
        assert ratio>=1/(4*C**4)
        assert m*F**2<=32*Z and np.sum((b+F)**2)<=100*Z
        a = b+F
        cost = abs(A).T@a
        mass = 2*z*z+2*d*(A*A)@(w*w)
        assert np.min(mass-u*u)>-1e-7
        # Verify exactly the marginal law of the two-stage sampler.
        norms = np.sum(A*A,axis=0)
        marginal = ((A*A)/norms)@(w*w*norms)
        assert np.allclose(mass,2*z*z+2*d*marginal)
        K = 1024*(1+d)*C**4
        prob = (mass[abs(u)*K>=a].sum()+(v*v)[abs(v)*K>=cost].sum())/(mass.sum()+v@v)
        assert prob>=1/(8*C**4*(2+2*d*C**2+C**2))
        # Stronger practical threshold, reported separately.
        practical = (mass[abs(u)*64>=a].sum()+(v*v)[abs(v)*64>=cost].sum())/(mass.sum()+v@v)
        minmass = min(minmass,practical)
        low,high = min(low,ratio),max(high,ratio)
        old = q**9
        loss = max(loss,np.linalg.norm(old-np.linalg.pinv(A)@(A@old))/np.linalg.norm(old))
    print('algebra n=%d m=%d gain_ratio=[%.5g,%.5g] mass_1over64=%.5g componentwise_leak=%.5g'
          %(n,m,low,high,minmass,loss))


def trial(side,neck):
    n,edges = instance(side,neck)
    m = len(edges)
    # Unit capacity graph with the prescribed return and reverse arcs.
    raw = edges+[(n-1,0)]
    arcs = raw+[(v,u) for u,v in raw]
    D = incidence(n,arcs)
    cap = np.tile(np.r_[np.ones(m),m],2)
    N = len(cap)
    c = np.r_[np.zeros(m),-1,2*np.ones(m+1)]
    t = .12/m
    g = -t*c
    y = cap/2
    p = 10
    delta = .025
    H = frame(D,np.sqrt(8)/cap)
    forest,_ = contract(n,arcs,np.zeros(N,dtype=int))
    count = [0,0]
    max_div,max_r,err = 0.,0.,0.

    def read(y,g):
        s = np.hypot(1/y,1/(cap-y))
        x = (g+1/y-1/(cap-y))/(s*delta)
        return s,x

    def energy(y,g,q):
        _,x = read(y,g)
        return np.sum(abs(x)**p)+N*(q@q/N)**(p//2)

    def project(y):
        # Tree restoration by a subtree pass. Independent of the least-norm solver.
        net = (D@y).copy()
        out = np.zeros_like(y)
        links = [[] for _ in range(n)]
        for i in forest:
            u,v = arcs[i]
            links[u].append((v,i,1))
            links[v].append((u,i,-1))
        queue = [0]
        parent = {0:None}
        for node in queue:
            for other,i,sign in links[node]:
                if other not in parent:
                    queue.append(other)
                    parent[other] = node,i,sign
        for node in queue[:0:-1]:
            par,i,sign = parent[node]
            out[i] = -sign*net[node]
            net[par] += net[node]
        return y-out

    for phase in range(15):
        q = H.T@(y-cap/2)/delta
        while True:
            s,x = read(y,g)
            A = H/s[:,None]
            r = np.linalg.norm(q)/np.sqrt(N)
            W = np.sum(abs(x)**p)+N*r**p
            if W<=2*N:
                break
            b = abs(x)**(p-2)
            z,w = b*x,r**(p-2)*q
            u,v = z-A@w,A.T@z
            a = b+W/N
            cost = np.r_[a,abs(A).T@a]
            gains = np.r_[u,v]
            k = np.argmax(abs(gains)/cost)
            direct = k<N
            step = .45
            while True:
                change = step*np.sign(gains[k])*delta
                if direct:
                    yn,gn = y.copy(),g
                    dy = change/s[k]
                    yn[k] += dy
                    qn = q+H[k]*(dy/delta)
                else:
                    yn,qn = y,q
                    vec = H[:,k-N]
                    gn = g-vec*(change/np.linalg.norm(vec/s))
                if np.min(yn)>0 and np.min(cap-yn)>0 and energy(yn,gn,qn)<W:
                    break
                step /= 2
                assert step>1e-13
            y,g,q = yn,gn,qn
            count[0 if direct else 1] += 1
            max_div = max(max_div,abs(D@y).max())
            max_r = max(max_r,r)
            err = max(err,np.linalg.norm(q-H.T@(y-cap/2)/delta))
            assert sum(count)<150000 and err<1e-7
        if phase==7:
            early = abs(read(project(y),g)[1]).max()*delta
        if phase<14:
            delta /= 2

    y = project(y)
    final = abs(read(y,g)[1]).max()*delta
    assert abs(D@y).max()<1e-10 and final<.025
    assert np.linalg.norm(np.linalg.lstsq(D.T,g+t*c,rcond=None)[1])<1e-12
    assert np.all((y>0)&(y<cap))
    print('side=%d neck=%d arcs=%d y_steps=%d g_steps=%d peak_div=%.5g peak_r=%.5g q_error=%.2g k8=%.5g k15=%.5g'
          %(side,neck,N,*count,max_div,max_r,err,early,final))


if __name__=='__main__':
    rng = np.random.default_rng(946)
    for side,neck in [(3,False),(4,True)]:
        identities(*instance(side,neck),rng)
        trial(side,neck)
