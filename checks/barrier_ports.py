"""Dense tests of the interval bound obtained by deleting and contracting S.
All graph matrices are in normalized coordinates.
"""
import numpy as np
from barrier_envelope import screen


def endpoints(L,B,S):
    n,k = B.shape
    G = ~S
    A = B[:,G]
    K = L+A@A.T
    labels = np.arange(n)
    for col in B[:,S].T:
        u,v = np.flatnonzero(col)
        labels[labels==labels[u]] = labels[v]
    # Rebuild the actual membership columns, with the last class grounded.
    lift = (labels[:,None]==np.unique(labels)[None,:-1]).astype(float)
    def response(U):
        if not U.shape[1]:
            return np.zeros_like(A)
        return U@np.linalg.solve(U.T@K@U,U.T@A)
    X0 = response(np.eye(n)[:,:-1])
    X1 = response(lift)
    P = np.eye(A.shape[1])-A.T@X0
    V = np.eye(A.shape[1])-A.T@X1
    J = V-P
    assert np.max(np.abs(J-(X0-X1).T@K@(X0-X1)))<1e-9
    return P,V


def bound(P,V,e,charge,counts=None,margin=1.):
    M = np.eye(len(e))-P-V
    J = V-P
    mass = np.ones(len(e)) if counts is None else counts
    root = np.sqrt(np.maximum(0,np.diag(J)/mass))
    N = np.abs(M)
    if counts is not None:
        # Off-diagonal entries of a group block come from M+I.
        d = (np.diag(M)+1)/mass
        np.fill_diagonal(N,np.abs(d-1)+(mass-1)*np.abs(d))
    center = np.abs(e-M@e)
    norm = np.sqrt(max(0,np.dot(e*mass,J@e)))
    def extent(f):
        inflow = norm+np.sqrt(np.dot(mass*f,f))
        return center+margin*(N@f+root*np.hypot(inflow,np.sqrt(charge)))+1e-13
    z = 1.1*extent(np.zeros_like(e))
    for step in range(16):
        a = extent(z*z/(2+np.hypot(2,z)))
        if np.all(a<z):
            return a
        z = np.maximum(z,1.1*a)
        if z.max()>1e5:
            break
    return None


def stress(m,j,delta=2**-12):
    k = 2**j
    mass = np.array([m,k],float)
    row = np.array([1.,np.sqrt(.25*m/k)])
    L = 1e-6
    P = np.eye(2)-np.outer(row,row*mass)/(L+(row*mass)@row)
    v = np.array([.5,.99])
    e = delta*(2*v-1)/np.hypot(v,1-v)
    out = screen(P,e,v,counts=mass)
    state = 'fallback' if out is None else 'split' if out[-1].any() else 'box'
    if out is not None:
        assert not out[0][1]
    left = np.array([[L/(L+.25*m)]])
    right = np.eye(1)
    z = bound(left,right,e[1:],0.,mass[1:])
    assert z is not None and z[0]<1/64
    # Independent scalar monotone solve, using the exact normalized link law.
    D = np.hypot(1/v,1/(1-v))
    def evaluate(p):
        grad = (1/(1-v)-1/v)+D*(e-row*p)
        t = 2/(2+np.abs(grad)+np.hypot(2,grad))
        x = np.where(grad<0,t,1-t)
        u = (x-v)*D
        return (row*mass)@u-L*p,u+e-row*p
    lo,hi = -1e10,1e10
    for _ in range(150):
        mid = .5*(lo+hi)
        if evaluate(mid)[0]>0:
            lo = mid
        else:
            hi = mid
    diff,w = evaluate(mid)
    assert abs(diff)<.01*(1+abs(mid))
    assert abs(w[1])<=z[0]+1e-10
    return state


def random_check(rng):
    n,k = 9,26
    L = np.zeros((n,n))
    for i in range(n):
        x = np.zeros(n)
        x[i],x[(i+1)%n] = 1.,-1.
        L += rng.uniform(.01,1.)*np.outer(x,x)
    B = np.zeros((n,k))
    for j in range(k):
        i,h = rng.choice(n,2,replace=False)
        B[i,j] = 10**rng.uniform(-1.,1.)
        B[h,j] = -B[i,j]
    S = rng.random(k)<.28
    S[0],S[1] = True,False
    G = ~S
    P,V = endpoints(L,B,S)
    J = V-P
    b = 10**rng.uniform(-3.,-.5)
    v = rng.uniform(.02,.98,k)
    e = b*(2*v-1)/np.hypot(v,1-v)
    D = np.hypot(1/v,1/(1-v))
    charge = np.dot(e[S],e[S])/(1-b)
    z = bound(P,V,e[G],charge)
    # Solve the complete circuit independently in vertex potentials.
    p = np.zeros(n)
    for _ in range(50):
        grad = 1/(1-v)-1/v+D*(e-B.T@p)
        t = 2/(2+np.abs(grad)+np.hypot(2,grad))
        x = np.where(grad<0,t,1-t)
        u = (x-v)*D
        rhs = B@u-L@p
        if max(abs(rhs))<1e-10:
            break
        diag = (D/np.hypot(1/x,1/(1-x)))**2
        H = L+(B*diag)@B.T
        p[:-1] += np.linalg.solve(H[:-1,:-1],rhs[:-1])
    else:
        raise ArithmeticError('full equilibrium')
    y = e-B.T@p
    w = u[G]+y[G]
    t = e[G]-y[G]+u[G]
    center = e[G]+(P+V-np.eye(len(w)))@t
    width = np.sqrt(np.maximum(0,np.diag(J))*max(0,t@J@t+charge))
    assert np.max(np.abs(w-center)-width)<2e-9
    if z is not None:
        assert np.all(np.abs(w)<z+1e-9)
    return z is not None


def oriented_grid(l):
    from itertools import product
    pts = list(product(range(l),repeat=3))
    order = {x:i for i,x in enumerate(pts)}
    n = len(pts)
    arcs = []
    for p in pts:
        for d in range(3):
            if p[d]==l-1:
                continue
            q = tuple(x+(j==d) for j,x in enumerate(p))
            a,b = order[p],order[q]
            if d and p[0] not in (0,l-1) and (p[1]+p[2])%2:
                a,b = b,a
            arcs.append((a,b))
    U = len(arcs)
    A = np.zeros((n,U+1))
    for j,(a,b) in enumerate(arcs):
        A[a,j],A[b,j] = 1,-1
    A[-1,-1],A[0,-1] = U,-U
    cost = np.zeros(U+1)
    cost[-1] = -U/(2**14*n)
    def evaluate(p):
        grad = -A.T@p-cost
        t = 2/(2+np.abs(grad)+np.hypot(2,grad))
        x = np.where(grad<0,t,1-t)
        return A@x-p,x,A/np.hypot(1/x,1/(1-x))
    p = np.zeros(n)
    for i in range(60):
        residual,x,B = evaluate(p)
        if max(abs(residual))<1e-9:
            break
        dp = np.linalg.solve(np.eye(n)+B@B.T,residual)
        for j in range(50):
            y = p+(.5**j)*dp
            if max(abs(evaluate(y)[0]))<max(abs(residual)):
                p = y
                break
        else:
            raise ArithmeticError('grid Newton')
    else:
        raise ArithmeticError('grid convergence')
    delta = 2**-12
    P = np.eye(U+1)-B.T@np.linalg.solve(np.eye(n)/(1+delta)+B@B.T,B)
    T = np.eye(U+1)-2*P
    norm = abs(T).sum(axis=1).max()
    assert norm<10
    interior = np.array([a not in (0,n-1) and b not in (0,n-1) for a,b in arcs]+[False])
    lev = np.diag(P)[interior]
    assert lev.min()>=2/3 and 1-lev.max()>=1/(4*26**2)
    e = delta*(2*x-1)/np.hypot(x,1-x)
    E = e@e/(1-max(abs(e)))**2
    out = screen(P,e,x)
    assert out is not None and not out[0].any()
    return U,round(norm,4),round(E/(delta**2*U),5),round(np.trace(P)/U,4)


if __name__=='__main__':
    rng = np.random.default_rng(5781)
    print('random systems, accepted boxes',500,sum(random_check(rng) for _ in range(500)))
    print('heavy log2_light original delete_contract')
    for m in (3,30,1000):
        for j in (26,30,34,38,42):
            print(m,j,stress(m,j),'pass')
    print('side arcs infinity_norm energy_over_m_delta2 trace_P_over_m')
    for l in (4,5,6,8):
        print(l,*oriented_grid(l))
