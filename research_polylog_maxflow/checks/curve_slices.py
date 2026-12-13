"""Exact small-instance oracle for a weighted axis with absorbing or free ends."""
from fractions import Fraction as F


def transpose(a):
    return list(map(list,zip(*a)))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mul(a,b):
    cols = transpose(b)
    return [[dot(row,col) for col in cols] for row in a]


def diag(v):
    return [[F(x if i==j else 0) for j in range(len(v))] for i,x in enumerate(v)]


def identity(n):
    return diag([1]*n)


def add(a,b,factor=1):
    return [[x+factor*y for x,y in zip(r,s)] for r,s in zip(a,b)]


def inverse(M):
    n = len(M)
    rows = [a+b for a,b in zip(M,identity(n))]
    for k in range(n):
        v = rows[k][k]
        assert v>0
        rows[k] = [x/v for x in rows[k]]
        for i in range(n):
            if i!=k and rows[i][k]:
                t = rows[i][k]
                rows[i] = [a-t*b for a,b in zip(rows[i],rows[k])]
    return [r[n:] for r in rows]


class Axis:
    def __init__(self,weights,wired):
        self.wired = wired
        self.d = list(map(F,weights))
        n = len(self.d)+1
        self.vertices = list(range(n))
        self.live = self.vertices[1:-1] if wired else self.vertices
        self.D = [[F((u==i)-(u==i+1)) for i in range(n-1)] for u in self.live]
        self.B = mul(self.D,diag([1/d for d in self.d]))
        self.lap = mul(self.B,transpose(self.B))

    def kernel(self,b):
        return Kernel(self,b)


class Kernel:
    def __init__(self,axis,b):
        self.axis,self.b = axis,b
        n = len(axis.live)
        I = identity(n)
        if b is None:
            assert axis.wired
            H = inverse(axis.lap)
            self.S = diag([0]*n)
        else:
            self.S = inverse(add(I,axis.lap,b*b))
            H = [[b*b*x for x in row] for row in self.S]
        self.R = mul(diag([1/d for d in axis.d]),mul(transpose(axis.B),H))
        self.P = identity(len(axis.vertices))
        for k,u in enumerate(axis.live):
            col = [r[k] for r in self.S]
            if axis.wired:
                col = [-self.R[0][k]]+col+[self.R[-1][k]]
            assert min(col)>=0 and sum(col)==1
            for i,x in enumerate(col):
                self.P[i][u] = x
        self.J = add(identity(len(axis.d)),mul(self.R,axis.D),-1)
        self.couplings = [couple(x,y) for x,y in zip(transpose(self.P),transpose(self.P)[1:])]


def couple(p,q):
    """Maximal agreement. On the remaining mass, the first point is smaller."""
    x,y = list(p),list(q)
    result = []
    for i,(a,b) in enumerate(zip(p,q)):
        v = min(a,b)
        if v:
            result.append((v,i,i))
            x[i] -= v
            y[i] -= v
    i = j = 0
    while i<len(x) and j<len(y):
        if not x[i]:
            i += 1
        elif not y[j]:
            j += 1
        else:
            v = min(x[i],y[j])
            assert i<j
            x[i] -= v
            y[j] -= v
            result.append((v,i,j))
    assert not any(x+y)
    return result


def intervals(row):
    """Signed superlevel expansion. A returned interval is inclusive."""
    out = []
    for sign in (1,-1):
        old = 0
        for t in sorted({sign*x for x in row if sign*x>0}):
            where = [j for j,x in enumerate(row) if sign*x>=t]
            assert where==list(range(min(where),max(where)+1))
            out.append((sign*(t-old),min(where),max(where)))
            old = t
    return out
