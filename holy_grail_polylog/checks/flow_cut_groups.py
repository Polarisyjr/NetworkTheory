"""Capacity averaging on the original arcs. Slow exact reference, s=0, t=1."""
from fractions import Fraction as Q

from deficit import div
from random_curve import projection


def source(edges):
    return tuple(int(a == 0) - int(b == 0) for a,b,_ in edges)


def project(n, edges, z):
    # Identify the terminals. Physical flow has resistance 1/u.
    short = [(a if a!=1 else 0, b if b!=1 else 0, u) for a,b,u in edges]
    r = [Q(1,u) for a,b,u in edges]
    return tuple(t*x for t,x in zip(r,projection(n,short,r,z)))


def average(edges, ids, z):
    d,m = {},{}
    for i,(_,_,u),x in zip(ids,edges,z):
        d[i] = d.get(i,0)+u*x
        m[i] = m.get(i,0)+u
    return tuple(Q(d[i],m[i]) if i else Q(0) for i in ids)


def basis(ids):
    for j in range(1,max(ids,default=0)+1):
        yield tuple(int(i==j) for i in ids)


def refine(n, edges, full=False, cap=None):
    """One probe per independent block direction. Block zero is omitted."""
    ids = (int(full),)*len(edges)
    queue = [source(edges)] + list(basis(ids))
    history = []
    for probe in queue:
        z = project(n,edges,probe)
        keys = {}
        nxt = tuple(keys.setdefault((j,x),len(keys)+1) if j or x else 0
                    for j,x in zip(ids,z))
        history.append(len(keys))
        if cap is not None and len(keys)>cap:
            return None,history
        seen = set()
        for (old,_),new in keys.items():
            if not old or old in seen:
                queue.append(tuple(int(i==new) for i in nxt))
            seen.add(old)
        ids = nxt
    assert len(history)==max(ids,default=0)+1
    return ids,history


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Q,row))
        while any(v):
            i = next(j for j,a in enumerate(v) if a)
            x = v[i]
            if i not in pivots:
                pivots[i] = [a/x for a in v]
                break
            v = [a-x*b for a,b in zip(v,pivots[i])]
    return len(pivots)


def residuals(n, edges, z):
    """Subtract forest gradient. Gauge zero at both terminals."""
    adj = [[] for _ in range(n)]
    for (a,b,_),x in zip(edges,z):
        adj[a].append((b,x))
        adj[b].append((a,-x))
    p = [None]*n
    p[0] = p[1] = 0
    for root in range(n):
        if root>1 and p[root] is not None:
            continue
        p[root] = 0
        todo = [root]
        for a in todo:
            for b,x in adj[a]:
                if p[b] is None:
                    p[b] = p[a]-x
                    todo.append(b)
    return tuple(x-p[a]+p[b] for (a,b,_),x in zip(edges,z)),p


def ranks(n, edges, ids):
    f = list(basis(ids))
    a = [div(n,edges,[u*x for (_,_,u),x in zip(edges,z)])[2:] for z in f]
    h = [residuals(n,edges,z)[0] for z in f]
    b = residuals(n,edges,source(edges))[0]
    return rank(a),rank(h),rank(h+[b])


def accept(n, edges, ids):
    r,q,qb = ranks(n,edges,ids)
    return r+q==max(ids,default=0) and q==qb


def retract_cut(n, edges, ids, cut):
    b = source(edges)
    z = [int(a in cut)-int(v in cut) for a,v,_ in edges]
    y = average(edges,ids,z)
    error,p = residuals(n,edges,[t-x for t,x in zip(y,b)])
    assert not any(error)
    p[0] += 1
    return p


def solve_columns(cols, rhs):
    """Solve a consistent rational system with free entries zero."""
    k = len(cols)
    rows = [list(map(Q,row)) for row in zip(*cols,rhs)]
    pivots = []
    for j in range(k):
        i = len(pivots)
        t = next((r for r in range(i,len(rows)) if rows[r][j]),None)
        if t is None:
            continue
        rows[t],rows[i] = rows[i],rows[t]
        rows[i] = [x/rows[i][j] for x in rows[i]]
        for r,row in enumerate(rows):
            if r!=i:
                rows[r] = [x-row[j]*y for x,y in zip(row,rows[i])]
        pivots.append(j)
    if any(row[-1] for row in rows[len(pivots):]):
        return None
    x = [Q(0)]*k
    for i,j in enumerate(pivots):
        x[j] = rows[i][-1]
    return x


def combine(cols, x, size):
    return tuple(sum(t*v[i] for v,t in zip(cols,x)) for i in range(size))


def nullspace(cols):
    base,indices,output = [],[],[]
    for j,v in enumerate(cols):
        a = solve_columns(base,v)
        if a is None:
            base.append(v)
            indices.append(j)
        else:
            y = [0]*len(cols)
            y[j] = 1
            for i,t in zip(indices,a):
                y[i] = -t
            output.append(y)
    return output


def directions(n, edges, ids):
    """Return QF columns using exactly the rank excess in projection calls."""
    f = list(basis(ids))
    a = [div(n,edges,[u*x for (_,_,u),x in zip(edges,z)])[2:] for z in f]
    h = [residuals(n,edges,z)[0] for z in f]
    fixed,zero = nullspace(a),nullspace(h)
    base = fixed+zero
    out = [combine(f,y,len(edges)) for y in fixed]+[(0,)*len(edges)]*len(zero)
    probes = 0
    k = len(f)
    for i,z in enumerate(f):
        e = [int(i==j) for j in range(k)]
        if solve_columns(base,e) is None:
            base.append(e)
            out.append(project(n,edges,z))
            probes += 1
    cols = [combine(out,solve_columns(base,[int(i==j) for j in range(k)]),
                    len(edges)) for i in range(k)]
    return cols,probes


def totals(edges, ids, z):
    result = [0]*max(ids,default=0)
    for j,x,(_,_,u) in zip(ids,z,edges):
        if j:
            result[j-1] += u*x
    return result


def electrical_lift(edges, ids, cols, amounts):
    a = solve_columns([totals(edges,ids,z) for z in cols],amounts)
    return None if a is None else combine(cols,a,len(edges))
