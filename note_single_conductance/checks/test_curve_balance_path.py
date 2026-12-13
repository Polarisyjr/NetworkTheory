"""Certify extended trials from the half-capacity center with Fractions."""
from fractions import Fraction as Q
from curve_grid import cube
from random_curve import lift,projection
from deficit import div


def restore(n,edges,p):
    scale = 1<<70
    q = [round(v*scale) for v in p]
    d = div(n,edges,q)
    adj = [[] for _ in range(n)]
    for i,(a,b,_) in enumerate(edges):
        adj[a].append((b,i,1))
        adj[b].append((a,i,-1))
    seen = set()
    for root in range(n):
        if root in seen:
            continue
        seen.add(root)
        tree = [(root,None,None,None)]
        for a,_,_,_ in tree:
            for b,i,s in adj[a]:
                if b not in seen:
                    seen.add(b)
                    tree.append((b,a,i,s))
        for b,a,i,s in tree[:0:-1]:
            q[i] += d[b]*s
            d[a] += d[b]
        assert not d[root]
    assert not any(div(n,edges,q))
    q = [Q(a,scale) for a in q]
    assert max(abs(x-y) for x,y in zip(q,p))<=Q(len(edges),scale)
    return q


def trial(n,raw,eta):
    edges,c = lift(raw,0,1)
    N = len(c)
    a = [Q(u,2) for _,_,u in edges]
    w = [1+Q(i%4,4) for i in range(N)]
    dt = eta/sum(u for _,_,u in raw)
    H = [2*k/v**2 for k,v in zip(w,a)]
    norm2 = lambda p: sum(h*v*v for h,v in zip(H,p))
    p = a
    prev = None
    for it in range(64):
        g = []
        for v,k,b,x,r in zip(a,w,c,p,H):
            y = min(5*v/4,max(3*v/4,x))
            f = 1/(2*v-y)-1/y
            h = 1/(2*v-y)**2+1/y**2
            assert Q(16,25)*r<=k*h<=Q(16,9)*r
            g.append(k*(f+h*(x-y))+dt*b)
        d = projection(n,edges,H,g)
        res = norm2(d)
        if prev is not None:
            assert res<=Q(1,2)*prev
        prev = res
        # Strong convexity gives H-distance to the true trial <= 2 sqrt(res).
        if 4*res<Q(1,1<<60):
            break
        p = restore(n,edges,[x-Q(3,4)*b for x,b in zip(p,d)])
    else:
        raise AssertionError("trial did not converge")
    err = Q(1,1<<30)
    z2 = [2*((x-v)/v)**2 for x,v in zip(p,a)]
    assert 2*sum(k*z for k,z in zip(w,z2))+2*err**2<=36*eta**2*sum(w)
    if max(z2)<(Q(1,8)-err)**2:
        state = 'inside'
        assert all(3*v/4<x<5*v/4 for x,v in zip(p,a))
    else:
        assert max(z2)>(Q(1,4)+err)**2
        state = 'outside'
    print(n,N,eta,it,state)
    return state


if __name__=='__main__':
    for data in (cube(3,126), (4,[(0,1,5),(1,2,2),(2,0,1),(0,1,3)])):
        for eta in (Q(1,1<<20),Q(1,8),Q(4)):
            assert trial(*data,eta)==('outside' if eta>1 else 'inside')
