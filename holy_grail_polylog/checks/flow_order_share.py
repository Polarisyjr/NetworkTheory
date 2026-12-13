"""Exact simultaneous row prices, with implicit interval incidences."""
from fractions import Fraction as Q

from deficit import residual


class Events:
    """Changes to slope, intercept and twice the constant of the conjugate."""
    def __init__(self, keys):
        self.keys = sorted(set(keys))
        self.rank = {t:i for i,t in enumerate(self.keys)}
        self.size = 1 << max(0,(len(self.keys)-1).bit_length())
        self.items = [(0,0,0)]*(2*self.size)

    def add(self,t,s,a,c):
        i = self.size+self.rank[t]
        while i:
            x,y,z = self.items[i]
            self.items[i] = x+s,y+a,z+c
            i //= 2

    def price(self,d):
        if d<=0:
            return Q(0),Q(0)
        if self.items[1][1]<d:
            return None,None
        # First key at which the continuous, piecewise affine response >= d.
        i = 1
        s = a = c = 0
        while i<self.size:
            i *= 2
            x,y,z = self.items[i]
            k = (i+1)*(self.size >> (i.bit_length()-1))-self.size-1
            if k<len(self.keys) and (s+x)*self.keys[k]+a+y<d:
                i += 1
                s,a,c = s+x,a+y,c+z
        assert s>0
        t = Q(d-a,s)
        assert t<=self.keys[i-self.size]
        return t,(d-a)*t-c


def row_prices(d,cols,g,free=()):
    return family_prices(d,[([(l,r)],u,w) for l,r,u,w in cols],g,free)


def family_prices(d,cols,g,free=()):
    """Column (disjoint intervals,cap,offset). Free columns contribute full capacity to each row.
    Return bad row or (price increments, twice the lower bound).
    """
    h = len(d)
    assert len(g)==h and min(g,default=1)>0
    starts,ends = [[] for _ in range(h+1)],[[] for _ in range(h+1)]
    credit = [0]*(h+1)
    pref = [0]
    for t in g:
        pref.append(pref[-1]+t)
    events = []
    free = set(free)
    for i,(spans,u,w) in enumerate(cols):
        assert u>=0 and w>=0 and all(0<=l<r<=h for l,r in spans)
        if not u or not spans:
            continue
        if i in free:
            for l,r in spans:
                credit[l] += u
                credit[r] -= u
            continue
        k = sum(pref[r]-pref[l] for l,r in spans)
        for v,z in [(w,1),(w+u,-1)]:
            event = (Q(v,k),z*k,-z*v,z*Q(v*v,k))
            events.append(event[0])
            for l,r in spans:
                starts[l].append(event)
                ends[r].append(event)
    tree = Events(events)
    prices = []
    score = bonus = 0
    for j,need in enumerate(d):
        for t,s,a,c in ends[j]:
            tree.add(t,-s,-a,-c)
        for event in starts[j]:
            tree.add(*event)
        bonus += credit[j]
        t,v = tree.price(need-bonus)
        if t is None:
            return j,None,None
        prices.append(t*g[j])
        score += v*g[j]
    return None,prices,score


def share(n,edges,b,anchor,p,level,g=None,skip=False):
    """For a proposed order return a violated cut or prices and twice the score."""
    rank = {v:j for j,v in enumerate(sorted(set(level)))}
    r = [rank[v] for v in level]
    h = len(rank)
    cols,free,y = [],[],[]
    for (a,v,u),x in zip(edges,anchor):
        t = x+p[a]-p[v]
        w = min(u,max(0,t))
        y.append(w)
        if r[a]==r[v]:
            continue
        l,k = sorted((r[a],r[v]))
        if skip and k-l>1:
            free.append(len(cols))
        cols.append((l,k,u-w if r[a]<r[v] else w,abs(t-w)))
    d = [0]*h
    for j,z in zip(r,residual(n,edges,y,b)):
        d[j] += z
    for j in range(1,h):
        d[j] += d[j-1]
    assert d.pop()==0
    j,lam,score = row_prices(d,cols,[1]*(h-1) if g is None else g,free)
    if j is not None:
        return {v for v in range(n) if r[v]<=j},None,None
    q = [0]*h
    for j in reversed(range(h-1)):
        q[j] = q[j+1]+lam[j]
    return None,[q[v] for v in r],score
