"""M53 disjoint layer certificates and M54 robust central cuts.

All data used by the solver are integers or fractions. A failed fit never
certifies infeasibility. Only a saturated cut can do that.
"""
from dataclasses import dataclass
from fractions import Fraction as Rat
from math import isqrt

from reference import solve


@dataclass
class Layer:
    j: int
    entries: list
    margin: int

    def dot(self, x):
        return sum(sign*x[e] for e, sign in self.entries)


def independent_layers(arcs, K, h, result, t):
    """Only call after a separator. Uses no knowledge of a comparison flow."""
    assert result.status == 'separator'
    p = result.label
    d = p[t]
    rows = [Layer(j, [], 2*K - result.value) for j in range(d)]
    charges = [0]*d
    for i, ((a,b,_),f,z) in enumerate(zip(arcs, result.flow, h)):
        change = p[b] - p[a]
        if abs(change) != 1:
            continue
        j = min(p[a], p[b])
        rows[j].entries.append((i, change))
        rows[j].margin += (f-z)*change
        if change < 0:
            charges[j] += max(0,f-z)
        else:
            assert f >= z
    assert sum(charges) <= result.paid <= d*result.value
    assert all(r.margin >= 2*K-result.value-charges[r.j] for r in rows)
    groups = [[r for r in rows[parity::2] if 2*r.margin >= K] for parity in (0,1)]
    selected = max(groups, key=len)
    assert 4*len(selected) >= d
    return selected


def matvec(A, x):
    return [sum(a*b for a,b in zip(row,x)) for row in A]


def inverse(A):
    """Gauss-Jordan on a positive definite matrix. No floating point."""
    n = len(A)
    M = [[Rat(x) for x in row]+[Rat(i == j) for j in range(n)]
         for i,row in enumerate(A)]
    for j in range(n):
        pivot = M[j][j]
        assert pivot > 0
        M[j] = [x/pivot for x in M[j]]
        for i in range(n):
            if i != j and M[i][j]:
                z = M[i][j]
                M[i] = [a-z*b for a,b in zip(M[i],M[j])]
    return [row[n:] for row in M]


def leverage_cut(rows, b):
    """Discard high ridge-leverage rows until the sum is robust to b outliers.
    The caller can try fewer rows than the sufficient worst-case count.
    """
    p = len(rows[0])
    vectors = list(rows)
    if b and p == 1:
        # A strict majority of good scalar signs gives a valid cut.
        if len(rows) <= 2*b:
            return None
        score = sum((r[0] > 0) - (r[0] < 0) for r in rows)
        return [score] if score else None
    while b and len(vectors) > b:
        G = [[int(i == j) + sum(r[i]*r[j] for r in vectors)
              for j in range(p)] for i in range(p)]
        H = inverse(G)
        leverage = [sum(x*y for x,y in zip(r, matvec(H,r))) for r in vectors]
        i = max(range(len(vectors)), key=leverage.__getitem__)
        if 8*b*leverage[i] <= 1:
            break
        del vectors[i]
    if len(vectors) <= b:
        return None
    normal = [sum(r[i] for r in vectors) for i in range(p)]
    return normal if any(normal) else None


def sample_limit(p, b, width):
    """Sufficient number of vertex-disjoint inequalities in dimension p."""
    if b == 0:
        return 1
    if p == 1:
        return 2*b+1
    k = b+1
    while k <= b + 8*b*p*(1+k*width*width).bit_length():
        k *= 2
    return k


class Ellipsoid:
    """Finite-precision central cuts retaining normal dot (x-center) >= 0."""
    def __init__(self, p):
        assert p >= 1
        self.c = [Rat(1,p+1)]*p
        self.A = [[Rat(i == j) for j in range(p)] for i in range(p)]
        self.turn = 0

    def cut(self, normal):
        p = len(self.c)
        assert any(normal) and len(normal) == p
        if p == 1:
            self.c[0] += Rat(1 if normal[0] > 0 else -1, 1 << (self.turn+2))
            self.turn += 1
            return
        w = matvec(self.A,normal)
        z = sum(a*b for a,b in zip(normal,w))
        assert z > 0
        D = 1 << (2*self.turn + 10 + 3*p.bit_length())
        scale = Rat(p*p,p*p-1)*(1+Rat(1,32*p*p))**2
        for i in range(p):
            # Approximate D*w[i]/((p+1)*sqrt(z)) toward zero.
            delta = isqrt((D*w[i])**2 // ((p+1)**2*z))
            self.c[i] = Rat(self.c[i]*D//1 + (delta if w[i] >= 0 else -delta),D)
            for j in range(p):
                entry = scale*(self.A[i][j] - 2*w[i]*w[j]/((p+1)*z))
                self.A[i][j] = Rat(entry*D//1 + (p if i==j else 0),D)
        self.turn += 1

    def domain_cut(self):
        p = len(self.c)
        for i, v in enumerate(self.c):
            if v < 0:
                return [int(i == j) for j in range(p)]
        return [-1]*p if sum(self.c) > 1 else None


def fit(n, arcs, s, t, K, templates, b, *, trace=None, max_queries=None,
        witness=None):
    """Try convex combinations. Return (status, result) where only 'flow'
    and 'cut' certify graph properties. 'miss' is a model/search outcome.
    The input is a list of at least two integer box vectors including base.
    """
    base, *others = templates
    p = len(others)
    assert p >= 1 and b >= 0 and K >= 8*len(arcs) and K % 2 == 0
    for h in templates:
        assert len(h) == len(arcs)
        assert all(0 <= v <= u and isinstance(v,int) for v,(_,_,u) in zip(h,arcs))
    columns = [[y-x for x,y in zip(base,h)] for h in others]
    width = max(1,sum(u for _,_,u in arcs))
    k = sample_limit(p,b,width)
    # If the safe row bound is too large, at most n finite phases suffice.
    threshold = min(4*k-1,n-1)
    steps = 4*p*(p+1)*(2*p*max(1, (16*width+K-1)//K)).bit_length()+1
    if p == 1:
        steps = ((16*width+K-1)//K).bit_length()+1
    search = Ellipsoid(p)
    queries = 0
    for _ in range(steps):
        side = search.domain_cut()
        if side is not None:
            search.cut(side)
            continue
        if max_queries is not None and queries >= max_queries:
            break
        queries += 1
        h = [x + sum(c*col[e] for c,col in zip(search.c,columns))//1
             for e,x in enumerate(base)]
        result = solve(n,arcs,s,t,K,h,budget=threshold,witness=witness)
        if trace is not None:
            trace.append(dict(step=search.turn, status=result.status, phases=len(result.phases),
                              center=tuple(search.c), K=K))
        if result.status != 'separator':
            return result.status, result
        rows = independent_layers(arcs,K,h,result,t)[:k]
        assert len(rows) == k
        vectors = [[r.dot(col) for col in columns] for r in rows]
        # A good row would allow a shift of at least K/4 inside
        # the simplex. Too many violated support bounds exclude this fit.
        impossible = sum(4*(max(0,*r)-sum(x*v for x,v in zip(search.c,r))) < K
                         for r in vectors)
        if impossible > b:
            break
        normal = leverage_cut(vectors,b)
        if trace is not None:
            trace[-1].update(normal=normal)
        if normal is None:
            break
        search.cut(normal)
    return 'miss', None
