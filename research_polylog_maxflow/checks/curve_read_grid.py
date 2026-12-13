"""Build the lattice with shortened wires, then solve with actual wire lengths."""
from collections import defaultdict
import numpy as np


def build(a,rng,complete=False):
    height = 8 if complete else 7
    n = a*a
    X = np.ones((n,a),int)
    for i in range(n//2,n,2):
        for j in range(0,a,2):
            d = rng.integers(2)
            X[i:i+2,j:j+2] = [[d,1-d],[1-d,d]]
    edges,owners,adj = [],{},defaultdict(list)
    def segment(u,v,owner):
        dirs = [i for i in range(3) if u[i]!=v[i]]
        assert len(dirs)==1
        i = dirs[0]
        while u!=v:
            w = list(u)
            w[i] += 1 if v[i]>u[i] else -1
            w = tuple(w)
            assert w not in adj[u]
            for pt in u,w:
                assert owners.setdefault(pt,owner)==owner
            adj[u].append(w)
            adj[w].append(u)
            edges.append((u,w))
            u = w
        return u
    def z(p):
        return -8*(n-p)-(n//p).bit_length()+1
    roots,meas,outs,wires = [],[],[],[]
    for j in range(a):
        x0 = 4*j+4
        roots.append((x0,4,z(1)))
        meas.append(len(edges))
        segment(roots[-1],(x0+1,4,z(1)),j)
        for side in range(2):
            x = x0+side
            p = 1
            while p<n:
                for r in range(2*p):
                    u = (x,8*(r//2)+4,z(p))
                    u = segment(u,(x,4*r+2,z(p)),j)
                    for t in range(1,8*p+1):
                        u = segment(u,(x,u[1],u[2]+1),j)
                        y = 4*r+2+t*(4*r+2)//(8*p)
                        if y!=u[1]:
                            u = segment(u,(x,y,u[2]),j)
                    segment(u,(x,8*r+4,z(2*p)),j)
                p *= 2
            for i in range(n):
                y = 8*i+3+2*side
                segment((x,8*i+4,0),(x,y,0),j)
                if X[i,j] or complete:
                    wires.append(((x,y,0),(x,y,height)))
    for i in range(n):
        root = (0,8*i+3,height)
        roots.append(root)
        y = root[1]
        for side in range(2):
            segment((side,y+2*side,height),(4*a+side,y+2*side,height),a+i)
        outs.append(len(edges))
        u = segment(root,(-a,y,height),a+i)
        u = segment(u,(-a,y+2,height),a+i)
        segment(u,(1,y+2,height),a+i)
    assert len(edges)==len(adj)-len(roots)
    parent = {}
    ids = {}
    for h,(u,v) in enumerate(edges):
        ids[u,v] = (h,1)
        ids[v,u] = (h,-1)
    for u in roots:
        parent[u] = None
        todo = [u]
        while todo:
            pt = todo.pop()
            for w in adj[pt]:
                if w not in parent:
                    parent[w]=pt
                    todo.append(w)
    assert len(parent)==len(adj)
    B = np.zeros((len(edges),len(wires)),np.int8)
    D = np.zeros((len(roots),len(wires)))
    for j,(u,v) in enumerate(wires):
        for vertex,sign in ((u,1),(v,-1)):
            D[owners[vertex],j]=sign
            while parent[vertex] is not None:
                h,d = ids[parent[vertex],vertex]
                B[h,j]=d*sign
                vertex=parent[vertex]
        row,col = (u[1]-3)//8,(u[0]-4)//4
        bent = not X[row,col]
        last = u
        route = [u]
        for t in range(1,height+1):
            if bent and 2<=t<height:
                last = (u[0]+(t%2==0),u[1],t-1)
                route.append(last)
            last = (last[0],last[1],t)
            route.append(last)
        assert last==v and len(route)-1==(2*height-2 if bent else height)
        for l,r in zip(route,route[1:]):
            assert r not in adj[l] and (not adj[r] if r!=v else r in owners)
            assert sum(abs(x-y) for x,y in zip(l,r))==1
            adj[l].append(r)
            adj[r].append(l)
    assert max(map(len,adj.values()))==3
    assert len(wires)==(2*n*a if complete else 3*n*a//2)
    return X,B.astype(float),D,meas,outs


def grid(a,rng):
    n = a*a
    H = 2**20*n*n.bit_length()**2
    X,B,D,meas,outs = build(a,rng)
    z = np.eye(len(B))[:,meas]
    W = np.linalg.svd(D,full_matrices=True)[2][np.linalg.matrix_rank(D):].T
    Z = B@W
    # Direct constrained minimum with all forest and long-wire energies.
    t = -W@np.linalg.solve(H*np.eye(W.shape[1])+Z.T@Z,Z.T@z)
    flow = z+B@t
    Y = 2*H*flow[outs]
    delta = np.max(np.sum(abs(Y-X),axis=0))/n
    assert delta<1/1023 and np.array_equal(Y>.5,X)
    assert all(np.max(abs(flow[i:i+2*a+3]-flow[i]))<1e-12 for i in outs)
    print("a=%d forest_edges=%d wires=%d degree=3 H=%d code_l1/N=%.3g" %
          (a,len(B),len(B[0]),H,delta))

    # Estimate the worst absolute path norm by its Gram column sums.
    bound = np.linalg.norm(2*(abs(B).T@abs(B))/H,1)
    assert bound < 1/(600*np.log(2*(len(B)+H*D.shape[1])))
    maxerr,maxratio,mingap = 0,0,2
    for _ in range(5):
        rt = rng.uniform(1.,2.,B.shape[0])
        rn = H*rng.uniform(1.,2.,D.shape[1])
        V = np.sqrt(rt[:,None]/rn[None,:])*B
        deg = abs(D)@(1/rn)
        C = D/np.sqrt(deg[:,None]*rn[None,:])
        gap = np.linalg.eigvalsh(C@C.T)[1]
        mingap = min(gap,mingap)
        assert gap>1/6
        # Check the individual row second moment for the lazy walk.
        P0 = np.eye(len(C))-.5*C@C.T
        prob = P0*np.sqrt(deg[:,None]/deg[None,:])
        assert np.allclose(prob.sum(0),1)
        assert np.allclose((prob*deg[None,:]/deg[:,None]).sum(1),1)
        z = rng.normal(size=(len(V),3))
        d = C@rng.normal(size=(len(rn),3))
        M = np.eye(len(rn))+V.T@V
        t0 = np.linalg.pinv(C)@d
        W = np.linalg.svd(C,full_matrices=True)[2][len(C)-1:].T
        ref = t0-W@np.linalg.solve(W.T@M@W,W.T@(M@t0+V.T@z))
        # Truncated series. Keep the identity cancellation explicit.
        change = M-np.eye(len(M))
        tail = change-change@change+change@change@change
        inv = np.eye(len(M))-tail
        R = P0+.5*C@tail@C.T
        src = d+C@inv@V.T@z
        sol = np.zeros_like(d)
        for i in range(240):
            sol = .5*src+R@sol
        t = inv@(C.T@sol-V.T@z)
        err = np.linalg.norm(t-ref)/(1+np.linalg.norm(ref))
        assert err<1e-9
        maxerr = max(maxerr,err)
        energy = np.linalg.norm(z+V@t)**2+np.linalg.norm(t)**2
        cost = np.linalg.norm(z)**2+np.linalg.norm(d)**2
        assert cost<=4*energy and energy<=3*cost/gap
        maxratio = max(maxratio,cost/energy)
    print("  Gram_bound=%.3g min_gap=%.4f max_series_error=%.2g cost/energy<=%.4f" %
          (bound,mingap,maxerr,maxratio))


def common(rng):
    # Test a much more expensive raw tree flow with a low-dimensional correction.
    for scale in (1.,1e3,1e6):
        V = rng.normal(size=(12,16))
        V *= .4/np.linalg.norm(abs(V),2)
        R = rng.normal(size=(3,16))*scale
        U = np.linalg.inv(np.linalg.cholesky(np.eye(3)+R@R.T))
        F = U@R
        P = np.vstack((V,np.eye(16)))
        M = P.T@P
        G = U@U.T+F@np.linalg.solve(M,F.T)
        A = np.vstack((P@np.linalg.solve(M,F.T),-U.T))
        z,y = rng.normal(size=12),scale*rng.normal(size=3)
        base = np.r_[z,np.zeros(16)]
        g = np.r_[base-P@np.linalg.solve(M,P.T@base),np.zeros(3)]
        g += A@np.linalg.solve(G,F@np.linalg.solve(M,P.T@base)-U@y)
        full = np.r_[base,y]
        Q = np.linalg.qr(np.vstack((P,R)))[0]
        target = full-Q@(Q.T@full)
        gap = np.linalg.norm(g-target)
        assert gap<1e-6
        rho = z@z+np.linalg.norm(U@y)**2
        assert .5*g@g <= rho <= 2.25*(g@g)
        print("common scale=%.0e raw/energy=%.3g budget/energy=%.4f error=%.2g" %
              (scale,(full@full)/(g@g),rho/(g@g),gap))


def chains(rng):
    r = rng.uniform(1.,3.,45)
    d = np.zeros(len(r))
    for _ in range(200):
        i = rng.integers(1,len(d))
        d[i:] += rng.integers(-3,4)
        r[rng.integers(len(d))] = rng.uniform(.2,5.)
        mu = r@d/r.sum()
        q = np.sqrt(r)*(d-mu)
        s = np.sqrt(r/r.sum())
        assert abs(q@s)<1e-10
        assert np.isclose(q@q,r@(d*d)-(r@d)**2/r.sum())
        assert np.allclose((s*s)*(1/s)**2,1)
    print("chain changes=200 mean_and_second_moment=ok")


if __name__ == "__main__":
    rng = np.random.default_rng(2910)
    for a in (2,4):
        grid(a,rng)
    chains(rng)
    common(rng)
