"""Explicit fundamental directions and local sampling for one tree."""
from fractions import Fraction as F
from math import gcd
from cones import cones,parameters


def tree_columns(n,edges,tree):
    """Sparse columns. Entries are signed physical moves before normalization."""
    adj = [[] for _ in range(n)]
    for f in tree:
        u,v,_ = edges[f]
        adj[u].append((v,f,1))
        adj[v].append((u,f,-1))
    tree = set(tree)
    assert len(tree)==n-1
    cols = [{i:1} for i in range(len(edges))]
    for e,(a,b,_) in enumerate(edges):
        if e in tree:
            continue
        seen = {a:None}
        todo = [a]
        for u in todo:
            if b in seen:
                break
            for v,f,d in adj[u]:
                if v not in seen:
                    seen[v] = u,f,d
                    todo.append(v)
        while b!=a:
            b,f,d = seen[b]
            cols[e][f] = -d
            cols[f][e] = d
    return cols


def power_coeffs(v):
    """Round up to dyadic powers and clear a common denominator."""
    def exponent(x):
        k = x.numerator.bit_length()-x.denominator.bit_length()
        return k+int(F(2)**k<x)
    exps = [exponent(x) for x in v]
    low = min(exps)
    return [1<<(e-low) for e in exps]


def choose_tree(n,edges,a,s):
    cap = power_coeffs([x/y for x,y in zip(a,s)])
    w = power_coeffs([x*x for x in a])
    g = [(i,j,c) for (i,j,_),c in zip(edges,cap)]
    tree,_ = cones(n,g,w,audit=True)
    return set(tree),parameters(n,g)[2]


def choice(rng,masses):
    entries = [(i,b) for i,b in masses if b]
    den = 1
    for _,b in entries:
        den = den//gcd(den,b.denominator)*b.denominator
    scaled = [(i,int(b*den)) for i,b in entries]
    r = rng.randrange(sum(b for i,b in scaled))
    for i,b in scaled:
        r -= b
        if r<0:
            return i
    raise AssertionError


def data(cols,tree,x,s,p):
    N = len(cols)
    b = [u**(p-2) for u in x]
    z = [u*w for u,w in zip(x,b)]
    floor = sum(t*u for t,u in zip(x,z))/N
    a = [w+floor for w in b]
    v = [{j:d*(s[i]/s[j] if i in tree else s[j]/s[i])
          for j,d in row.items()} for i,row in enumerate(cols)]
    G = [sum(d*z[j] for j,d in row.items()) for row in v]
    m = [sum(abs(d)*a[j] for j,d in row.items()) for row in v]
    return a,z,v,G,m


def sample(rng,z,v,G,m,K):
    """Each visited column uses only the incident entries."""
    i = choice(rng,enumerate(w*w for w in z))
    for count in range(1,8*(1+18*K)+1):
        masses = [(i,max(0,z[i]*G[i]))]
        masses.extend((j,-z[i]*d*z[j]) for j,d in v[i].items()
                      if j!=i and z[i]*d*z[j]<0)
        j = choice(rng,masses)
        if i==j:
            if 16*K*abs(G[i])>=m[i]:
                return i,count
            break
        i = j
    return None,count
