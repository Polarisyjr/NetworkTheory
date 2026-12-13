"""Exact edge-space checks. Contract whole patches only in the global graph."""
from fractions import Fraction as F
from random import Random
from test_barrier_reduce import mv,sub,grad,solve,product,transpose,inverse
from test_barrier_ports import dot


def cols(edges,vertices):
    return [[w*(int(a==v)-int(b==v)) for v in vertices] for a,b,w in edges]


def proj(edges):
    # Input is connected after ignoring isolated vertices. Loops are allowed.
    vertices = sorted({v for a,b,w in edges for v in (a,b)})[:-1]
    if not vertices:
        return [[F() for _ in edges] for _ in edges]
    C = cols(edges,vertices)
    return [list(r) for r in product(product(C,inverse(product(transpose(C),C))),transpose(C))]


def build(rng):
    # Each patch includes a path link and two variable edges. The chords
    # create redundant ports. Some are parallel or reversed.
    n = rng.randrange(4,7)
    edges,part,linear = [],[],[]
    a,x,scale = [],[],[]
    for i in range(n-1):
        for j in range(3):
            u = i if j<2 else i+1
            v = i+1 if j==0 else rng.choice([t for t in range(n) if t!=u])
            edges.append((u,v,F(rng.randint(1,5),4)))
            part.append(i)
            linear.append(j==0)
            p,q,r = rng.choice([(3,4,5),(4,3,5),(12,5,13)])
            a.append(F(p,p+q))
            scale.append(F((p+q)*r,p*q))
            x.append(a[-1]+(0 if not j else F(rng.randint(-4,4),10**8)))
    C = cols(edges,range(n-1))
    Z = [row for row,lin in zip(C,linear) if lin]
    u = [s*(t-b) for s,t,b in zip(scale,x,a)]
    v = [(grad(t)-grad(b))/s for s,t,b in zip(scale,x,a)]
    potential = solve(product(transpose(Z),Z),mv(transpose(C),u))
    drops = mv(C,potential)
    z = [r-t if lin else r for r,t,lin in zip(u,drops,linear)]
    e = [F() if lin else r+t for r,t,lin in zip(v,drops,linear)]
    assert not any(mv(transpose(C),z))
    d = sub(v,u)
    assert sub(e,d)==[r+t for r,t in zip(z,drops)]
    b = F(1,2048)
    assert max(map(abs,e))<=b
    E = dot(e,e)/(1-b)**2
    z1 = [F() if abs(t)<=abs(r) else t-r for t,r in zip(u,v)]
    z2 = sub(z,z1)
    assert dot(z2,z2)<=2*E and sum(map(abs,z1))<=E

    local = [[F() for _ in edges] for _ in edges]
    for p in range(n-1):
        ids = [i for i,t in enumerate(part) if t==p]
        P = proj([edges[i] for i in ids])
        for i,row in zip(ids,P):
            for j,w in zip(ids,row):
                local[i][j] = w
    j = mv(local,z)
    for i,lin in enumerate(linear):
        if not lin:
            rhs = 2*j[i]+2*e[i]-2*dot(local[i],e)+2*dot(local[i],d)-d[i]
            assert rhs==u[i]+v[i]
        indices = [l for l,p in enumerate(part) if part[i]==p]
        # All vertex injections of z and j agree separately within each patch.
        assert not any(mv(transpose([C[t] for t in indices]),[z[t]-j[t] for t in indices]))

    def restrict(mask):
        rep = list(range(n))
        for (s,t,_),p in zip(edges,part):
            if not (mask>>p)&1:
                rep = [rep[t] if v==rep[s] else v for v in rep]
        ids = [i for i,p in enumerate(part) if (mask>>p)&1]
        left = [(rep[edges[i][0]],rep[edges[i][1]],edges[i][2]) for i in ids]
        Q = proj(left)
        J = [sub([local[i][k] for k in ids],row) for i,row in zip(ids,Q)]
        zz,jj = [z[i] for i in ids],[j[i] for i in ids]
        assert mv(J,zz)==jj
        assert J==[list(r) for r in product(J,J)]
        diag = {i:row[l] for l,(i,row) in enumerate(zip(ids,J))}
        assert sum(diag.values()).denominator==1
        for monitored in (ids,[i for i in ids if not linear[i]]):
            H = max([abs(j[i]) for i in monitored]+[F()])
            assert dot(jj,jj)<=2*(1+H)*E
            assert all(j[i]**2<=diag[i]*2*(1+H)*E for i in monitored)
        return ids,J,diag,int(any(s==t for s,t,w in left))

    count = (1<<(n-1))-1
    _,base,full,_ = restrict(count)
    loops = up = 0
    for mask in range(1,count+1):
        ids,J,diag,loop = restrict(mask)
        loops += loop
        assert sum(diag.values())<=sum(full.values())
        # The restricted columns of the old projector lie in the new image.
        vectors = [base[i] for i in ids]
        assert [list(r) for r in product(J,vectors)]==vectors
        up += int(any(diag[i]>full[i] for i in ids))
    return count,loops,up


def ring(n,b):
    # Each link has two columns. After deleting whole links there is still
    # exactly one circulation, proportional to 1/w for each surviving link.
    weights = [F(2)**(i//4) for i in range(n)]
    denom = sum(1/w**2 for w in weights)
    E = n*b*b
    base = F(1)
    while base**2*denom>E:
        base /= 2
    z = [base/w for w in weights]
    assert dot(z,z)<=E
    H = F(2)
    while H<1+2*E:
        H *= 2
    G = set(range(n))
    bounds = [b]*n
    removed = []
    while G and H>b:
        den = sum(1/weights[i]**2 for i in G)
        tau = {i:1/(2*weights[i]**2*den) for i in G}
        assert 2*sum(tau.values())==1
        cut = {i for i in G if 2*(1+H)*E*tau[i]>=H**2/4}
        if cut:
            for i in cut:
                bounds[i] = H
            G -= cut
            removed.append(len(cut))
        H /= 2
    assert all(v<=s for v,s in zip(z,bounds))
    assert len(removed)>1
    return len(removed),len(G)


if __name__=='__main__':
    rng = Random(5084)
    data = [build(rng) for _ in range(32)]
    print('graphs, restrictions, loops, increased diagonals',len(data),*map(sum,zip(*data)))
    print('weighted ring batches and final remainders',
          [ring(96,F(1,2**j)) for j in (5,8,12)])
