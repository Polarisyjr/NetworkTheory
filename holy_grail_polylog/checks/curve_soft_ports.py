"""Rank-restricted large changes: compare projected moves and sparse accounting."""
import numpy as np

from curve_frame_bands import incidence
from curve_soft_balance import instance,frame


def run(side,neck,rng):
    n,edges = instance(side,neck)
    # Include an entire cut and a triangle of terminal pairs, oriented both ways.
    extra = [(0,1),(1,2),(2,0)]*5+[(1,0),(2,1)]
    E = np.array([i for i,(a,b) in enumerate(edges) if 0 in (a,b)]
                 +list(range(len(edges),len(edges)+len(extra))))
    edges = edges+extra
    D = incidence(n,edges).astype(float)
    N = len(edges)
    O = np.setdiff1d(np.arange(N),E)
    k = np.linalg.matrix_rank(D[:,E])
    # All exceptional vertices belong to one component rooted at 0.
    ids = np.flatnonzero(np.any(D[:,E]!=0,axis=1))
    assert len(ids)==k+1
    G = D[ids[1:]].T
    free = np.setdiff1d(np.arange(n),ids)
    collapsed = np.vstack([D[ids].sum(axis=0),D[free]])
    T = 2.**rng.integers(-1,2,N)
    H0 = frame(collapsed,T)
    A = H0/T[:,None]
    assert np.linalg.norm(H0[E])<1e-12
    d = A.shape[1]
    # Contracted Parseval frame, so a single multiplication realizes P0.
    H1 = G-T[:,None]*(A@(A.T@(G/T[:,None])))
    H1 = np.round(H1*2.**42)*2.**-42
    # Rounding an arbitrary gradient may violate exact telescoping. Round
    # underlying vertex potentials instead.
    pot = np.linalg.lstsq(D.T,H1,rcond=None)[0]
    pot[ids] = pot[ids[0]]+np.vstack([np.zeros(k),np.eye(k)])
    H1 = D.T@(np.round(pot*2.**42)*2.**-42)
    assert np.array_equal(H1[E],G[E])
    basis,s,_ = np.linalg.svd(H1[O]/T[O,None],full_matrices=False)
    keys = sorted({tuple(sorted(edges[i])) for i in E})
    h = np.sum(s>1e-9)
    F1 = np.zeros((N,h+len(keys)))
    F1[O,:h] = basis[:,:h]*T[O,None]
    for i in E:
        a,b = edges[i]
        F1[i,h+keys.index(tuple(sorted(edges[i])))] = 1 if a<b else -1
    J1 = np.linalg.lstsq(F1,H1,rcond=None)[0]
    assert np.linalg.norm(F1@J1-H1)<1e-11
    y = np.zeros(N)
    q = np.zeros(d)
    total,noise,hard,soft,score,naive = 0.,0.,0.,0.,np.inf,0.
    maxQ = 0.
    for step in range(96):
        T[E] = 2.**rng.integers(-6,7,len(E))
        R = 2.**rng.uniform(-1,1,N)
        U = F1/T[:,None]
        lengths = np.sum(U*U,axis=0)
        assert np.linalg.norm(U.T@U-np.diag(lengths))<1e-9
        J = J1.T@(lengths[:,None]*J1)
        Q = np.linalg.inv(np.linalg.cholesky(J).T)
        Q = np.round(Q*2.**42)*2.**-42
        maxQ = max(maxQ,np.linalg.norm(Q,2),np.linalg.norm(np.linalg.inv(Q),2))
        M = J1@Q
        V = U@M
        B = abs(U)@abs(M)
        noise = max(noise,np.linalg.norm(A.T@V,2),np.linalg.norm(V.T@V-np.eye(k),2))
        assert np.max(abs(V)-B)<1e-10
        assert np.linalg.norm(B,2)<=2*np.sqrt(k*len(lengths))
        naive = max(naive,np.linalg.norm(abs(U)@abs(J1)@abs(Q),2))
        z = rng.normal(size=N)
        w = q*3
        c = M.T@(U.T@(R*z))
        u = R*z-U@(M@c)-A@w
        v = A.T@(z/R)
        t = V.T@(z/R)
        assert abs(z@z-(z/R)@u-w@v-c@t)<1e-8
        score = min(score,(u@u+v@v+t@t)/(z@z+w@w))
        mass = 3*(R*z)**2+3*d*(A*A)@(w*w)+12*(c@c)*np.sum(U**2/lengths,axis=1)
        assert np.all(mass>=u*u-1e-10)
        i = int(rng.integers(N))
        coeff = M@V[i]
        action = -(F1@coeff)/(T*T)
        action[i] += 1/T[i]
        direct = (np.eye(N)[:,i]-V@V[i])/T
        assert np.linalg.norm(direct-action)<1e-10
        bound = R*(np.eye(N)[:,i]+B@B[i])
        assert np.all(abs(action*T*R)<=bound+1e-10)
        alpha = rng.uniform(-.05,.05)
        total += abs(alpha)
        y += alpha*action
        q += alpha*A[i]
        hard = max(hard,np.linalg.norm(H1.T@y))
        soft = max(soft,np.linalg.norm(H0.T@y-q))
    assert hard<=2*maxQ*noise*total+1e-10 and soft<=2*noise*total+1e-10
    assert max(soft,hard)<1e-6
    print('n=%d m=%d exceptional=%d rank=%d updates=96 min_gain=%.5g soft_err=%.2g hard_err=%.2g premature_abs=%.5g'
          %(n,N,len(E),k,score,soft,hard,naive))


if __name__=='__main__':
    rng = np.random.default_rng(119)
    run(3,False,rng)
    run(4,True,rng)
