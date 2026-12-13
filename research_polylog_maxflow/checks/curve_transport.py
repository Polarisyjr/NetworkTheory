"""Independent dense checks of cross-version identities, replicas and selection."""
import numpy as np


def projection(G,h):
    A = np.sqrt(h)[:,None]*G
    return A@np.linalg.solve(A.T@A,A.T)


def W(h0,h1,P):
    r = np.sqrt(h1/h0)
    return (np.eye(len(P))-P)*r+P/r


def graph(rng):
    n = 9
    E = [(i,i+1) for i in range(n-1)]+[(0,n-1),(1,6),(1,4),(5,8),(3,7)]
    return np.vstack([np.eye(n)[i]-np.eye(n)[j] for i,j in E])[:,1:]


def identities(G,rng):
    m = len(G)
    vals = [rng.uniform(.5,2,m) for _ in range(40)]
    matrices = [projection(G,h) for h in vals]
    step = np.eye(m)
    stepabs = np.eye(m)
    peak = 0
    for t in range(1,len(vals)):
        T = W(vals[t-1],vals[t],matrices[t])
        step = T@step
        stepabs = abs(T)@stepabs
        target = W(vals[0],vals[t],matrices[t])
        peak = max(peak, np.linalg.norm(step-target))
        assert peak<1e-10 and np.linalg.norm(target,2)<2*np.sqrt(2)
    print("space_dim=%d steps=39 product_error=%.2g norm=%.3f abs_product_norm=%.3g" %
          (G.shape[1],peak,np.linalg.norm(step,2),np.linalg.norm(stepabs,2)))


def timeline(G,rng):
    m = len(G)
    R = 63
    D = 9
    eta = .03
    B = 2.
    lam = eta/(16*D*(1+B))
    # Increase noise above the sufficient theoretical setting for the test.
    sig = lam/8
    library = [np.ones(m)]
    for j in range(4):
        library.append(library[-1].copy())
        library[-1][j] = 2.
    P = [projection(G,h) for h in library]
    base = rng.normal(size=m)*1e4
    init = P[0]@base
    # version, load, exact, approximations, live, all noise sources
    states = [(0,base,init,np.tile(init,(R,1)),np.ones(R,bool),[])]
    idx = 0
    maxerr = 0
    maxid = 0
    total_drop = 0
    energies = 0
    total = 0
    worst_ratio = 0
    for t in range(1,256):
        s = t&(t-1)
        j,b,ys,Y,live,sources = states[s]
        previous = states[t-1]
        public = np.median(previous[3][previous[4]],axis=0)
        idx = (idx+int(abs(public[t%m])*100)+1)%len(library)
        h0,h = library[j],library[idx]
        S = np.sqrt(h)
        b1 = previous[1].copy()
        coord = np.argmax(abs(public))
        b1[coord] -= np.sign(public[coord])*rng.uniform(.1,3)
        exact = (P[idx]@(b1/S))/S
        xhat = (b1-b-Y*(h-h0))/S
        raw = xhat@P[idx].T
        radii = np.linalg.norm(raw,axis=1)
        a = 2*B*D*lam*np.sqrt(np.count_nonzero(h-h0))
        med = np.median(radii[live])
        now = live & (radii<=med+2*a+2*sig)
        total_drop += sum(live & ~now)
        assert sum(now)>R*.8
        truth = (exact-ys)*S
        energies += truth@truth
        total += (S*exact)@(S*exact)
        worst_ratio = max(worst_ratio,radii[now].max()/(np.linalg.norm(truth)+2*a+2*sig))
        noise = sig*rng.choice([-1.,1.],size=raw.shape)
        # A deterministic stress outlier on a designated copy. This injection
        # is for checking the cap, not a claim about conditional variance.
        if t in (64,128):
            noise[0,:] = 1e5
        delta = raw+noise
        updated = Y+delta/S
        history = sources+[(h,noise)]
        calc = sum(e@W(k,h,P[idx]).T for k,e in history)
        maxid = max(maxid,np.max(abs(calc[now]-(updated[now]-exact)*S)))
        assert maxid<1e-7
        estimate = np.median(delta[now],axis=0)
        cover = np.median(updated[now],axis=0)*S
        maxerr = max(maxerr,max(abs(estimate-truth)),max(abs(cover-S*exact)))
        assert maxerr<eta
        states.append((idx,b1,exact,updated,now,history))
    assert total_drop>0
    print("adaptive_menu=%d nodes=255 copies=%d cap_drops=%d identity=%.2g report=%.2g endpoint/delta=%.2g max_cost_scale=%.4f" %
          (len(library),R,total_drop,maxid,maxerr,total/energies,worst_ratio))


def majority(rng):
    # Flow calculation with all signs chosen independently. Recheck one
    # small example by solving the graph with uncompressed unit edges.
    for n,r in [(8,5),(128,9),(384,9),(640,17)]:
        eps = 2*rng.integers(0,2,(n,n,r),dtype=np.int8)-1
        mark = eps.sum(axis=2)>0
        values = []
        for mask in (rng.uniform(size=mark.shape)<.5,mark):
            resistance = n-mask.sum(axis=1)/2
            flow = 1/resistance/(1+(1/resistance).sum())
            out = -.5*flow@(eps*mask[:,:,None]).sum(axis=1)
            if n==8:
                incidence = np.zeros((n*n+1,n*(n-1)+1))
                incidence[0,0] = 1
                for j in range(n):
                    for i in range(n):
                        row = 1+j*n+i
                        incidence[row,0 if i==0 else j*(n-1)+i] = 1
                        if i<n-1:
                            incidence[row,j*(n-1)+i+1] = -1
                h = np.r_[1,1+mask.ravel()]
                y = np.vstack([np.zeros(r),eps.reshape(-1,r)])
                direct = W(np.ones(len(h)),h,projection(incidence,h))@y
                assert np.allclose(direct[0],out)
            values.append(np.median(out))
        if n>=128:
            assert -out.max() > .01*n/np.sqrt(r)
        print("paths=%d copies=%d independent=%.3f majority=%.3f least_aligned=%.3f scaled=%.3f" %
              (n,r,values[0],values[1],-out.max(),-values[1]*np.sqrt(r)/n))


def centered(rng):
    G = graph(rng)
    m = len(G)
    worst = 0.
    max_raw = 0.
    for j in range(42):
        s = rng.uniform(.5,2,m)
        t = s.copy()
        t[rng.choice(m,3,replace=False)] = [2.**-8,2.**8,4]
        E = t!=s
        Q = projection(G,t*t)
        T = W(s*s,t*t,Q)
        a1 = np.linalg.norm(Q*(s/t),2)**2
        a2 = np.linalg.norm((np.eye(m)-Q)*(t/s),2)**2
        assert max(a1,a2)-1e-7<=np.linalg.norm(T,2)**2<=a1+a2+1e-7
        b = rng.normal(size=m)
        d = np.zeros(m)
        d[E] = rng.normal(size=3)
        y = projection(G,s*s)@(b/s)/s
        true = Q@((b+d)/t)/t
        e = rng.normal(size=m)*.01
        hat = y+e/s
        c = hat.copy()
        c[E] = (b+d)[E]/(t[E]**2)
        z = t*(hat-c)
        g = (d+s*s*hat-t*t*c)/t
        f1 = (np.eye(m)-Q)@z
        f2 = Q@g
        target = t*(true-np.where(E,c,y))
        err = np.linalg.norm(f1+f2-target-T@(e*E))
        worst = max(worst,err)
        assert err<1e-7 and abs(f1@f2)<1e-7
        max_raw = max(max_raw,np.linalg.norm(np.r_[z,g])/np.linalg.norm(f1+f2))
    # A single cycle with the first resistance dropping arbitrarily.
    cycle = np.ones((8,1))
    r = np.ones(8)
    r[0] = 2.**-40
    T = W(np.ones(8),r,projection(cycle,r))
    assert np.linalg.norm(T,2)<2
    print("centered changes=42 max_error=%.2g max_raw/centered=%.3g scale_ratio=2^20 transfer=%.5g" %
          (worst,max_raw,np.linalg.norm(T,2)))


if __name__ == "__main__":
    rng = np.random.default_rng(72137)
    G = graph(rng)
    identities(G,rng)
    identities(np.linalg.qr(G,mode="complete")[0][:,G.shape[1]:],rng)
    timeline(G,rng)
    majority(rng)
    centered(np.random.default_rng(9142))
