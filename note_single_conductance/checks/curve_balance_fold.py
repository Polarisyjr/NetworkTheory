"""Exact small-graph reference for signed averaging on the circulation space."""
from fractions import Fraction as Q

from random_curve import projection


def project(n, edges, z):
    """Euclidean projection onto ker(D diag(u)) in capacity coordinates."""
    inv = [Q(1,u) for _,_,u in edges]
    y = projection(n,edges,[t*t for t in inv],[a*t for a,t in zip(z,inv)])
    return tuple(v*t for v,t in zip(y,inv))


def classes(vectors):
    """Smallest signed block space containing the supplied columns."""
    keys = {}
    out = []
    for row in zip(*vectors):
        first = next((x for x in row if x),0)
        if not first:
            out.append(0)
        else:
            sign = 1 if first>0 else -1
            key = tuple(sign*x for x in row)
            out.append(sign*keys.setdefault(key,len(keys)+1))
    return tuple(out)


def basis(ids):
    for k in range(1,max(map(abs,ids),default=0)+1):
        yield tuple(int(j==k)-int(j==-k) for j in ids)


def average(ids, vec):
    totals, sizes = {}, {}
    for j,x in zip(ids,vec):
        k = abs(j)
        totals[k] = totals.get(k,0)+(1 if j>0 else -1)*x
        sizes[k] = sizes.get(k,0)+1
    return tuple(Q(totals[abs(j)],sizes[abs(j)])*(1 if j>0 else -1)
                 if j else Q(0) for j in ids)


def refine(n, edges, cost):
    q = project(n,edges,[u*c for (_,_,u),c in zip(edges,cost)])
    ids = classes([q])
    history = []
    while True:
        columns = list(basis(ids))
        history.append(len(columns))
        probes = [project(n,edges,v) for v in columns]
        if all(average(ids,v)==v for v in probes):
            return ids,history
        nxt = classes(columns+probes)
        assert max(map(abs,nxt)) > len(columns)
        ids = nxt


def weights(ids):
    from collections import Counter
    count = Counter(abs(j) for j in ids if j)
    return [1+Q(len(ids),len(count)*count[abs(j)]) if j else Q(1) for j in ids]
