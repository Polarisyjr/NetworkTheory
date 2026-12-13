"""Dense finite identities for the balanced forest and star circuits.
Runs the local low-stretch-tree code. Uses exact components in place of
asymptotic expander partitioning and a dense perturbation in place of MW fit.
"""
import numpy as np
from cones import cones

rng = np.random.default_rng(20913)


def norm(x):
    return np.linalg.norm(x, 2) if x.size else 0.


def incidence(n, edges):
    return np.array([np.eye(n)[a]-np.eye(n)[b] for a, b in edges]).T


def grow(adj, root):
    order = [root]
    prev = {root: (-1, -1)}
    for a in order:
        for b,e in adj[a]:
            if b not in prev:
                order.append(b)
                prev[b] = (a,e)
    return order, prev


def integral(vals):
    return [int(round(x/np.min(vals))) for x in vals]


def branch(n, edges, scales, k, w, *, details=None):
    m = len(edges)
    v = np.exp2(np.ceil(.5*np.log2(w/w.sum()+1/m)))
    c, length = v/scales, v*scales
    tree, _ = cones(int(n), [(a,b,z) for (a,b),z in zip(edges, integral(c))], integral(v*v))
    adj = [[] for _ in range(n)]
    for e in tree:
        a,b = edges[e]
        adj[a].append((b,e))
        adj[b].append((a,e))
    order, prev = grow(adj, 0)
    assert len(order)==n
    D = incidence(n, edges)
    full = np.zeros((m,n))
    for x in order[1:]:
        a,e = prev[x]
        full[:,x] = full[:,a]
        full[e,x] = D[x,e]
    cut = abs(full@D)@c
    mass = cut*length
    load = abs(D)@mass
    portals = {0}
    for x in reversed(order[1:]):
        if load[x] > k/m:
            portals.add(x)
        else:
            load[prev[x][0]] += load[x]
    assert len(portals)<=1+2*mass.sum()*m/k
    active = set(portals)
    children = np.zeros(n)
    for x in reversed(order[1:]):
        if x in active:
            y = prev[x][0]
            active.add(y)
            children[y] += 1
    portals |= set(np.flatnonzero(children>=2))
    assert len(portals)<=2+4*mass.sum()*m/k
    remaining = set(range(n))-portals
    drop = {e for e in tree if set(edges[e])<=portals}
    double = 0
    while remaining:
        comp = [remaining.pop()]
        outside = []
        local = set()
        for x in comp:
            for y,e in adj[x]:
                local.add(e)
                if y in remaining:
                    remaining.remove(y)
                    comp.append(y)
                if y in portals:
                    outside.append(y)
        assert 1<=len(outside)<=2 and mass[list(local)].sum()<=k/m+1e-10
        if len(outside)==2:
            double += 1
            ids = np.flatnonzero(full[:,outside[0]] != full[:,outside[1]])
            drop.add(ids[np.argmin(cut[ids])])
    adj = [[(y,e) for y,e in row if e not in drop] for row in adj]
    U = np.zeros_like(full)
    roots = np.full(n, -1)
    for j, root in enumerate(sorted(portals)):
        order, prev = grow(adj, root)
        assert np.all(roots[order]<0)
        roots[order] = j
        for x in order[1:]:
            a,e = prev[x]
            U[:,x] = U[:,a]
            U[e,x] = D[x,e]
    assert min(roots)>=0
    B = (scales[:,None]*(U@D))/scales
    l = abs(B)@v/v
    h = abs(B).T@v/v
    assert max(l)<=2*k and max(h)<=4*k
    assert np.all(l*c<=2*cut+1e-9)
    assert (w@(h+l))/sum(w)<=4*sum(mass)+1e-8
    N = [j for j,(x,y) in enumerate(edges) if roots[x]!=roots[y]]
    E = [(roots[edges[j][0]], roots[edges[j][1]]) for j in N]
    f = np.exp2(np.ceil(.5*np.log2(1+h[N])))
    C = f[:,None]*np.eye(m)[N]
    L = (np.eye(m)-B)[:,N]/f
    assert np.linalg.eigvalsh(np.diag(1+l)-abs(L)@abs(L).T)[0] > -1e-8
    assert np.all(np.diag(C.T@C)<=4*(1+h))
    R = np.eye(len(portals))[roots].T
    F = D/scales
    G = R@D[:,N]/(f*scales[N])
    embed = np.eye(n)[:,sorted(portals)]
    assert norm(F@L-embed@G)<1e-9 and norm(G@C-R@F)<1e-9
    assert norm(F@B-(np.eye(n)-embed@R)@F)<1e-9
    if details is not None:
        details.update(roots=roots, portals=sorted(portals), forest=adj)
    return B,L,C,E,f*scales[N],l+h,double


def star(n, edges, s, t):
    # Whole connected piece as one block. Use measured gap, no partition oracle.
    D = incidence(n, edges)
    deg = abs(D).sum(1)
    rho = np.exp2(np.floor(.5*np.log2(deg)))
    A = D/rho[:,None]
    V = D/np.sqrt(deg)[:,None]
    M = np.eye(n)-V@V.T/2
    gap = 1-np.linalg.eigvalsh(M)[-2]
    assert gap>0
    H = np.eye(n)
    Q = M
    assert t & (t-1)==0
    for _ in range(t.bit_length()-1):
        H += Q@H
        Q = Q@Q
    Gt = .5*V.T@H*(rho/np.sqrt(deg))
    G = .5*V.T@np.linalg.pinv(np.eye(n)-M)*(rho/np.sqrt(deg))
    assert norm(Gt-G)<=np.exp(-t*gap)/gap+1e-9
    assert norm(abs(A))<=2*np.sqrt(2)+1e-9
    assert norm(.5*abs(V.T)@H*(rho/np.sqrt(deg)))<=t/np.sqrt(2)+1e-9
    assert norm(D@G@A-D)<1e-9
    return A,G,Gt,s/rho


def star_pieces(n, edges, s, t):
    parts = []
    for scale in np.unique(s):
        remaining = set(np.flatnonzero(s==scale))
        while remaining:
            first = remaining.pop()
            vertices = set(edges[first])
            part = [first]
            while True:
                new = {j for j in remaining if vertices.intersection(edges[j])}
                if not new:
                    break
                remaining -= new
                part.extend(sorted(new))
                for j in new:
                    vertices.update(edges[j])
            vertices = sorted(vertices)
            index = {x:i for i,x in enumerate(vertices)}
            arcs = [(index[edges[j][0]],index[edges[j][1]]) for j in part]
            parts.append((vertices,part,star(len(vertices), arcs, scale,t)))
    size = sum(len(v) for v,_,_ in parts)
    A = np.zeros((size,len(edges)))
    G = np.zeros((len(edges),size))
    Gt = G.copy()
    new_edges, new_s = [], []
    for j,(verts, ids,(a,g,gt,sc)) in enumerate(parts):
        sl = np.arange(len(new_edges), len(new_edges)+len(verts))
        A[np.ix_(sl,ids)] = a
        G[np.ix_(ids,sl)] = g
        Gt[np.ix_(ids,sl)] = gt
        new_edges.extend((v,n+j) for v in verts)
        new_s.extend(sc)
    new_s = np.array(new_s)
    F = incidence(n,edges)/s
    F1 = incidence(n+len(parts),new_edges)/new_s
    assert norm(F1@A-np.vstack([F,np.zeros((len(parts),len(edges)))]))<1e-8
    return A,G,Gt,new_edges,new_s


def solve_small(n, edges, s, k, rounds, levels, t):
    F = incidence(n,edges)/s
    J = np.linalg.pinv(F)@F
    if levels==0:
        # Use one low-stretch tree for the leaf algebra, without a packet bound.
        w = np.ones(len(edges))
        B = branch(n, edges, s, 2**40, w)[0]
        assert norm(F@B-F)<1e-9
        return B,B
    m = len(edges)
    w = np.ones(m)
    if levels == 2:
        w = np.linspace(1., 2., m)
    exact, approx = np.zeros((m,m)), np.zeros((m,m))
    Bsum, Lsum, Csum = np.zeros_like(exact), np.zeros_like(exact), np.zeros_like(exact)
    zsum = np.zeros(m)
    sizes = []
    doubles = 0
    for j in range(rounds):
        B,L,C,E,sc,z,both = branch(n,edges,s,k,w)
        w *= 1+np.ceil(z)/(8*k)
        zsum += z
        doubles += both
        Bsum += abs(B)
        Lsum += abs(L)@abs(L).T
        Csum += C.T@C
        exact += B
        approx += B
        if not E:
            continue
        v = max(max(pair) for pair in E)+1
        sizes.append(v)
        A,G,Gt,e1,s1 = star_pieces(v,E,sc,t)
        H,Ht = solve_small(max(max(pair) for pair in e1)+1,e1,s1,k,3,levels-1,t)
        exact += L@G@H@A@C
        approx += L@Gt@Ht@A@C
    exact /= rounds
    approx /= rounds
    assert norm(F@exact-F)<1e-8 and norm(exact@J-exact)<1e-8
    bound = 1+max(zsum)/rounds
    assert norm(Bsum)/rounds<=bound+1e-8
    assert norm(Lsum)/rounds<=bound+1e-8
    assert norm(Csum)/rounds<=4*bound+1e-8
    if levels==2:
        print("forests", rounds, "roots range", min(sizes),max(sizes),
              "two-root regions", doubles)
        print("max avg load %.5g, mean absolute B norm %.5g, lift second moment %.5g" %
              (bound-1,norm(Bsum)/rounds,norm(Lsum)/rounds))
        print("divergence %.3g, kills cycles %.3g, walk drift %.3g" %
              (norm(F@exact-F),norm(exact@J-exact),norm(exact-approx)))
    return exact,approx


def trial():
    n = 4**3
    edges = []
    for v in range(n):
        possible = [v-step for step in [1,4,16] if (v//step)%4]
        rng.shuffle(possible)
        for i,u in enumerate(possible):
            if i==0 or rng.random() < .66:
                edges.append((u,v))
    m = len(edges)
    s = np.exp2(rng.integers(-1,2,m))
    print("weighted grid vertices",n,"edges",m)
    for t in [512,65536]:
        print("steps",t)
        H,Ht = solve_small(n,edges,s,64,24,2,t)
    F = incidence(n,edges)/s
    J = np.linalg.pinv(F)@F
    assert norm(H-Ht)<1e-6
    assert norm(H-H.T)>.05
    E = rng.normal(size=(m,m))
    E = (E+E.T)/norm(E+E.T)
    Z = J+E*.125/norm(H)**2
    B = H.T@Z@H
    Bt = Ht.T@Z@Ht
    assert norm(B-J)<.125+1e-10
    for q in (1,3,6,9):
        I = np.eye(m)
        error = norm(I-np.linalg.matrix_power(I-Bt,q)-J)
        tau = norm(Bt-B)
        assert error <= norm(B-J)**q+q*tau*(1+tau)**(q-1)+1e-10
        print("q %d, projection error %.4g" % (q,error))


def stress():
    count = two = 0
    for n in (13,23,37):
        edges = [(j, int(rng.integers(j))) for j in range(1,n)]
        for _ in range(2*n):
            u,v = rng.choice(n, 2, replace=False)
            edges.extend([(int(u),int(v))]*int(rng.integers(1,4)))
        m = len(edges)
        F = incidence(n, edges)
        for span in (0,2,8,18):
            for _ in range(12):
                s = np.exp2(rng.integers(-span,span+1,m))
                w = np.exp2(rng.integers(-14,15,m))
                B,L,C,E,sc,z,h = branch(n,edges,s,int(rng.choice([8,16,32,64])),w)
                two += h
                count += 1
    print("mixed-weight forest trials",count,"two-root regions",two)


if __name__=="__main__":
    trial()
    stress()
