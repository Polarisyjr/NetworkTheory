"""Persistent boundary quadratic forms. Exact reference using rational arithmetic."""
from fractions import Fraction as F


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


class Node:
    """Keys -2 and -1 are time and homogenizing coordinate, respectively."""
    def __init__(self, keys, M, left=None, right=None, back=(), data=None):
        self.keys = keys
        self.M = M
        self.left = left
        self.right = right
        self.back = back
        self.data = data

    def extend(self, values):
        p = values.copy()
        for i,coeff in reversed(self.back):
            p[i] = sum(v*p[j] for j,v in coeff)
        return p

    def residual(self, values):
        i,s,t,weight,linear,cost,anchor = self.data
        return (values[s]-values[t]+linear-cost*values[-2])/weight-anchor


def leaf(i,arc,weight,linear,cost,anchor):
    s,t,_ = arc
    keys = (-2,-1,s,t)
    v = [-cost,linear,1,-1]
    return Node(keys,[[F(x*y)/weight for y in v] for x in v],
                data=(i,s,t,weight,linear,cost,anchor))


def join(left,right,keys):
    all_keys = sorted(set(left.keys+right.keys))
    M = {i:{j:F(0) for j in all_keys} for i in all_keys}
    for part in (left,right):
        for i,row in zip(part.keys,part.M):
            for j,x in zip(part.keys,row):
                M[i][j] += x
    back = []
    for i in all_keys:
        if i in keys:
            continue
        row = M.pop(i)
        pivot = row[i]
        if pivot:
            assert pivot>0
            coeff = [(j,-row[j]/pivot) for j in M if row[j]]
        else:
            assert not any(row[j] for j in M)
            coeff = []
        back.append((i,coeff))
        for r in M.values():
            a = r.pop(i)
            if a:
                for j,b in coeff:
                    r[j] += a*b
    return Node(keys,[[M[i][j] for j in keys] for i in keys],left,right,back)


def build(leaves):
    # Leaves are allowed to retain both endpoints, including private vertices.
    # Precompute inclusive first and last incidence positions.
    span = {}
    for i,x in enumerate(leaves):
        for u in x.keys[2:]:
            span.setdefault(u,[i,i])[1] = i

    def make(l,r):
        if r-l==1:
            return leaves[l]
        m = (l+r)//2
        left,right = make(l,m),make(m,r)
        keys = tuple(v for v in sorted(set(left.keys+right.keys))
                     if v<0 or span[v][0]<l or span[v][1]>=r)
        return join(left,right,keys)
    return make(0,len(leaves))


def replace(root,n,index,item):
    if n==1:
        assert index==0
        return item
    m = n//2
    l,r = root.left,root.right
    if index<m:
        l = replace(l,m,index,item)
    else:
        r = replace(r,n-m,index-m,item)
    return join(l,r,root.keys)


def report(old,new,t0,t1,tol):
    # Store leaf residual pairs. Squared normalized error is rational even
    # when the square roots of the two leaf curvatures differ.
    out = {}
    counts = [0,0,0]
    def visit(a,b,u,v):
        counts[0] += 1
        if a is b:
            x = [v[i]-u[i] for i in a.keys]
            energy = dot(x,[dot(x,row) for row in a.M])
            assert energy>=0
            if energy<=tol**2:
                counts[1] += 1
                return
        if a.data:
            counts[2] += 1
            out[a.data[0]] = a.residual(u),b.residual(v)
            return
        x,y = a.extend(u),b.extend(v)
        for l,r in ((a.left,b.left),(a.right,b.right)):
            visit(l,r,{i:x[i] for i in l.keys},{i:y[i] for i in r.keys})
    visit(old,new,{-2:t0,-1:1},{-2:t1,-1:1})
    return out,counts
