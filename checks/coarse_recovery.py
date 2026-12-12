"""Conditional recursion. The caller supplies a coarse dual solver.
As in M101 vertices are compacted, source 0 and sink n-1.
"""
from deficit import mass
from light_core import reduce_core
from tight_tree import prepare, verify_transport


def attempt(n,a,rng,dual,child):
    assert a and n<=2*len(a)+2
    p,d,old = prepare(n,a,0,n-1,rng,False)
    N,m = len(d),len(old)
    L = 1<<(m-1).bit_length()
    r = L<<15
    unit = 1+8*m*(N-1)*mass(d)
    A = 1+r*(N-1)*mass(d)
    c = [(u,v,A*(w//unit)+rng.randint(1,r)) for u,v,w in old]
    reply = dual(d,c,L)
    if reply is None:
        return None
    y,T = reply
    assert T>0 and len(y)==N
    chosen = [j for j,(u,v,w) in enumerate(c) if T*w-y[u]+y[v]<=T*L]
    if len(chosen)>N-1+m//512:
        return None
    I = [j for j in chosen if j<2*(len(a)+1)]
    return lift(n,a,p,c,I,child)


def lift(n,a,p,c,I,child):
    U = sum(w for _,_,w in a)

    def recurse(rem,edges,cap,true_cap):
        assert all(b is not None for b in true_cap)
        num = {v:i for i,v in enumerate(rem,1)}
        t = len(num)+1
        g = [(num[u],num[v],b) for (u,v),b in zip(edges,cap)]
        g.extend((0,num[v],z) if z>0 else (num[v],t,-z)
                 for v,z in rem.items() if z)
        D = sum(max(z,0) for z in rem.values())
        assert D<=2*U and sum(b for _,_,b in g)<=6*U
        if not D:
            return [0]*len(edges)
        if 4*len(g)>=len(a):
            return None
        value,x,_ = child(t+1,g)
        if value!=D:
            return None
        return x[:len(edges)]

    small,_,_ = reduce_core(p,[(c[i][0],c[i][1]) for i in I],kernel=recurse)
    if small is None:
        return None
    f = [0]*len(c)
    for i,z in zip(I,small):
        f[i] = z
    return verify_transport(n,a,0,n-1,f)


def direct(n,a,rng,dual,child):
    """Ask only for n potentials on the original graph plus a return arc.
    Use the incidence subdivision only for the final linear compression.
    """
    assert a and n<=2*len(a)+2
    edges = list(a)+[(n-1,0,sum(w for _,_,w in a))]
    q = len(edges)
    L = 1<<(q-1).bit_length()
    r = L<<256
    cost = [rng.randint(1,r) for _ in edges]
    cost[-1] -= 2*q*r
    reply = dual(n,edges,cost,L)
    if reply is None:
        return None
    y,T = reply
    assert T>0 and len(y)==n
    p = [0]*(n+q)
    c,I = [],[]
    for j,((u,v,w),b) in enumerate(zip(edges,cost)):
        z = b*T-y[u]+y[v]
        p[v] += w
        p[n+j] -= w
        c.extend([(u,n+j),(v,n+j)])
        if z<=L*T:
            I.append(2*j)
        if z>=-L*T:
            I.append(2*j+1)
    return lift(n,a,p,c,I,child)
