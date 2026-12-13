"""Boundary elimination with promoted edges. Dense rational reference oracle."""
from fractions import Fraction as F
from curve_separator import Node,dot
from random_curve import projection


def action(A,x):
    return [dot(row,x) for row in A]


def solve(A,R):
    """Gauss-Jordan with several right-hand sides."""
    if not A:
        return []
    n = len(A)
    rows = [a+b for a,b in zip(A,R)]
    for i in range(n):
        p = next(j for j in range(i,n) if rows[j][i])
        rows[p],rows[i] = rows[i],rows[p]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(n):
            if i!=j:
                rows[j] = [x-rows[j][i]*a for x,a in zip(rows[j],rows[i])]
    return [row[n:] for row in rows]


class Core:
    def __init__(self,n,edges,ids,boundary,S):
        self.ids = ids
        self.A = tuple(sorted(boundary))
        self.s = [F(S[i]) for i in ids]
        self.edges = [edges[i] for i in ids]
        # Collapse all boundary vertices. Loops are free circulation rows.
        def wire(u):
            return n if u in boundary else u
        graph = [(wire(u),wire(v),w) for u,v,w in self.edges]
        self.F = [[(F(u==v)-F(w==v))/s for v in self.A]
                  for (u,w,_),s in zip(self.edges,self.s)]
        def project(x):
            y = projection(n+1,graph,[s*s for s in self.s],
                           [a*s for a,s in zip(x,self.s)])
            return [a*s for a,s in zip(y,self.s)]
        self.Q = [project([int(i==j) for j in ids]) for i in ids]
        assert list(map(list,zip(*self.Q)))==self.Q
        self.H = [[dot(row,col) for col in zip(*self.F)] for row in self.Q]
        self.L = [[dot(f,h) for h in zip(*self.H)] for f in zip(*self.F)]

    def state(self,S,load,T):
        # The reference rebuilds X and the products. The paper updates summaries.
        P = [j for j,i in enumerate(self.ids) if i in T]
        x = [load[i]/s for i,s in zip(self.ids,self.s)]
        r = [S[i]/s for i,s in zip(self.ids,self.s)]
        a = [t*t-1 for t in r]
        assert all(not a[j] or j in P for j in range(len(a)))
        M = [[int(i==j)+self.Q[i][j]*a[j] for j in P] for i in P]
        Z = solve(M,[[dot(self.Q[i],x)]+self.H[i] for i in P])
        # The constant in the boundary energy is irrelevant for differences.
        b = len(self.A)
        D = [[F(0)]*(b+2) for _ in range(b+2)]
        for h,f in enumerate(zip(*self.H)):
            row = [dot(f,x)]+self.L[h]
            for i,z in zip(P,Z):
                row = [v-f[i]*a[i]*c for v,c in zip(row,z)]
            D[h+2][1:] = row
            D[1][h+2] = row[0]
        assert list(map(list,zip(*D)))==D
        return Node((-2,-1)+self.A,D,data=(self,x,P,r,a,Z))


def interval(old,new,tol):
    reset,diff = {},{}
    stats = [0]*5
    def visit(l,r,u,v):
        stats[0] += 1
        if l is r:
            d = [v[i]-u[i] for i in l.keys]
            energy = dot(d,action(l.M,d))
            assert energy>=0
            if energy<=tol**2:
                stats[1] += 1
                return
        if l.data is None:
            u,v = l.extend(u),r.extend(v)
            visit(l.left,r.left,u,v)
            visit(l.right,r.right,u,v)
            return
        stats[2] += 1
        C,x,P,t,a,Z = l.data
        C1,y,R,s,b,Y = r.data
        assert C is C1 and set(P)<=set(R)
        p,q = [u[i] for i in C.A],[v[i] for i in C.A]
        before = dict(zip(P,action(Z,[1]+p)))
        after = dict(zip(R,action(Y,[1]+q)))
        for j in R:
            reset[C.ids[j]] = s[j]*after[j]
        dx = [g-f for f,g in zip(x,y)]
        alpha = [dx[i]-b[i]*after[i]+a[i]*before.get(i,0) for i in R]
        h = [val if i not in R else 0 for i,val in enumerate(dx)]
        coeff = [w-z for w,z in zip(q,p)]+alpha
        rows = [(C.ids[j],C.H[j]+[C.Q[j][i] for i in R])
                for j in range(len(x)) if j not in R]
        out = {}
        # Compute Gram sums explicitly to audit the stopping condition.
        def scan(block):
            if not block:
                return
            stats[3] += 1
            gram = [[dot(c,d) for d in zip(*(z for _,z in block))]
                    for c in zip(*(z for _,z in block))]
            energy = dot(coeff,action(gram,coeff))
            if energy<=(tol/2)**2:
                stats[4] += 1
                return
            if len(block)==1:
                i,row = block[0]
                out[i] = dot(row,coeff)
            else:
                m = len(block)//2
                scan(block[:m])
                scan(block[m:])
        scan(rows)
        for j,i in enumerate(C.ids):
            if j not in R:
                z = dot(C.Q[j],h)
                val = out.get(i,0)+(z if abs(z)>tol/2 else 0)
                if val:
                    diff[i] = val
    visit(old,new,{-2:0,-1:1},{-2:0,-1:1})
    return reset,diff,stats
