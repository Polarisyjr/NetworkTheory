"""Small oracle for shifted boxes. Faces x=0,L are wired separately."""
from collections import defaultdict, deque
from itertools import product
from random import Random


def vertex(p,L):
    return (p[0],0,0) if p[0] in (0,L) else p


def unit(p,i,d):
    q = list(p)
    q[i] += d
    return tuple(q)


def add(out,items,factor=1):
    for j,v in items:
        out[j] += factor*v


def clean(out):
    return {i:b for i,b in out.items() if b}


class Grid:
    def __init__(self,L,seed,missing_edges=True):
        assert L>=2 and not L&(L-1)
        self.L = L
        rng = Random(seed)
        dims = (L+1,L,L)
        self.dims = dims
        self.edges = []
        self.physical = {}
        self.occ = defaultdict(list)
        self.paths = {}
        adj = defaultdict(list)
        missing = []
        for p in product(*map(range,dims)):
            for i in range(3):
                if p[i]+1==dims[i]:
                    continue
                q = unit(p,i,1)
                if vertex(p,L)==vertex(q,L):
                    j,b = None,0
                elif missing_edges and i==0 and 0<p[0]<L-1 and rng.random()<.18 and p[1]%2==0:
                    missing.append((p,q))
                    continue
                else:
                    j = len(self.edges)
                    b = rng.choice((-1,1))
                    self.edges.append((p,q) if b==1 else (q,p))
                    self.physical[p,q] = (j,b)
                adj[p].append((q,j,b))
                adj[q].append((p,j,-b))
                self.paths[p,q] = [] if not b else [(j,b)]
        for p,q in missing:
            Q = deque([(p,[])])
            seen = {p}
            while Q:
                u,path = Q.popleft()
                if u==q:
                    self.paths[p,q] = path
                    break
                for v,j,b in adj[u]:
                    if v not in seen:
                        seen.add(v)
                        Q.append((v,path+([(j,b)] if b else [])))
            assert len(self.paths[p,q])<=3
        for edge,path in self.paths.items():
            for j,b in path:
                self.occ[j].append((edge,b))
        self.ret = len(self.edges)
        self.edges.append(((L,0,0),(0,0,0)))
        self.channels = {}
        for y,z in product(range(L),repeat=2):
            out = defaultdict(int)
            for x in range(L):
                add(out,self.paths[(x,y,z),(x+1,y,z)],-1)
            self.channels[y,z] = clean(out)


class Boxes:
    def __init__(self,grid,rng):
        self.grid = grid
        L = grid.L
        self.shift = tuple(rng.randrange(L) for _ in range(3))
        self.rng = rng
        self.rep = {}

    def origin(self,p,b):
        return tuple(i-(i-s)%b for i,s in zip(p,self.shift))

    def hub(self,o,b):
        L = self.grid.L
        if o[0]<=0:
            return 0
        if o[0]+b>L:
            return L
        return None

    def point(self,o,b):
        if (o,b) not in self.rep:
            def fold(i,n):
                r = i%(2*n)
                return min(r,2*n-1-r)
            self.rep[o,b] = tuple(fold(i+self.rng.randrange(b),n)
                                  for i,n in zip(o,self.grid.dims))
        return self.rep[o,b]

    def segment(self,o,b):
        a = self.origin(o,2*b)
        h = self.hub(a,2*b)
        p = self.point(o,b)
        return p, self.point(a,2*b) if h is None else (h,*p[1:])

    def route(self,o,b):
        p,q = self.segment(o,b)
        for i in range(3):
            d = 1 if q[i]>=p[i] else -1
            while p[i]!=q[i]:
                a = unit(p,i,d)
                for j,k in self.grid.paths[min(a,p),max(a,p)]:
                    yield j,k*d
                p = a

    def column(self,e):
        p,q = self.grid.edges[e]
        out = defaultdict(int)
        b = 1
        while b<self.grid.L:
            a,c = self.origin(p,b),self.origin(q,b)
            if a==c:
                break
            for o,k in ((a,1),(c,-1)):
                if self.hub(o,b) is None:
                    add(out,self.route(o,b),k)
            b *= 2
        return clean(out)

    def cut(self,o,b):
        # Only the physical boundary of this clipped interior box.
        grid = self.grid
        for i in range(3):
            ranges = [range(max(0,x),min(n,x+b)) for x,n in zip(o,grid.dims)]
            for k in (o[i]-1,o[i]+b-1):
                if 0<=k<grid.dims[i]-1:
                    ranges[i] = [k]
                    for p in product(*ranges):
                        q = unit(p,i,1)
                        if (p,q) in grid.physical:
                            j,s = grid.physical[p,q]
                            yield j,s*(1 if k>=o[i] else -1)

    def row(self,f):
        # Look for segments through a preimage, without scanning the path.
        grid = self.grid
        out = defaultdict(int)
        for (p,q),sign in grid.occ[f]:
            i = next(k for k in range(3) if p[k]!=q[k])
            b = 1
            while b<grid.L:
                dims = grid.dims
                # A child is within 3b of the queried edge in each coordinate.
                starts = [range(max(lo,a-3*b),min(n,a+4*b),b)
                          for lo,a,n in zip(self.origin((0,0,0),b),self.origin(p,b),dims)]
                for o in product(*starts):
                    if self.hub(o,b) is not None:
                        continue
                    u,v = self.segment(o,b)
                    if not (min(u[i],v[i])<=p[i]<max(u[i],v[i])):
                        continue
                    if p[:i]!=v[:i] or p[i+1:]!=u[i+1:]:
                        continue
                    add(out,self.cut(o,b),sign*(1 if u[i]<v[i] else -1))
                b *= 2
        return clean(out)

    def plane(self):
        L = self.grid.L
        x = self.shift[0] or L
        return {j:int(p[0]>=x)-int(q[0]>=x)
                for j,(p,q) in enumerate(self.grid.edges) if (p[0]>=x)!=(q[0]>=x)}
