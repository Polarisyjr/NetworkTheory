"""Aligned axial and transverse scales on a full wired grid."""
from collections import defaultdict
from itertools import product
from curve_boxes import Boxes,add,clean


def levels(L,A):
    b = 1
    while b<A*L:
        yield (b,min(L,b),max(1,b//A))
        b *= 2


def fold(y,L):
    i = y%(2*L)
    return min(i,2*L-1-i)


def preimages(k,L):
    # Covers all draws from an unclipped transverse child.
    return (-1-k,k,2*L-1-k)


class Aspect(Boxes):
    def __init__(self,grid,rng,ratio):
        super().__init__(grid,rng)
        assert ratio>=1 and ratio&(ratio-1)==0
        self.A = min(grid.L,ratio)

    def size(self,b):
        w = min(self.grid.L,b)
        return (max(1,b//self.A),w,w)

    def layers(self):
        return (b for b,_,_ in levels(self.grid.L,self.A))

    def origin(self,p,b):
        dims = self.size(b)
        return tuple(0 if i and d==self.grid.L else x-(x-s)%d
                     for i,(x,s,d) in enumerate(zip(p,self.shift,dims)))

    def hub(self,o,b):
        return super().hub(o,self.size(b)[0])

    def point(self,o,b):
        if (o,b) not in self.rep:
            self.rep[o,b] = tuple(fold(x+self.rng.randrange(d),n)
                                  for x,d,n in zip(o,self.size(b),self.grid.dims))
        return self.rep[o,b]

    def cut(self,o,b):
        # Brute force for the exact check of face signs.
        def contains(p):
            return int(self.origin(p,b)==o)
        for j,(p,q) in enumerate(self.grid.edges):
            s = contains(p)-contains(q)
            if s:
                yield j,s

    def pieces(self,e):
        p,q = self.grid.edges[e]
        for b in self.layers():
            i,j = self.origin(p,b),self.origin(q,b)
            if i==j:
                break
            for o,sign in ((i,1),(j,-1)):
                if self.hub(o,b) is None:
                    yield o,b,sign

    def column(self,e):
        out = defaultdict(int)
        for o,b,k in self.pieces(e):
            add(out,self.route(o,b),k)
        return clean(out)

    def candidates(self,p,b):
        w = self.size(b)
        lo = self.origin((0,0,0),b)
        starts = []
        for i,(x,n,h,r) in enumerate(zip(self.origin(p,b),self.grid.dims,w,lo)):
            if i and h==n:
                starts.append([0])
            else:
                starts.append(range(max(r,x-3*h),min(n,x+4*h),h))
        for o in product(*starts):
            if self.hub(o,b) is None:
                yield o

    def hits(self,f):
        # One term per route through the edge. A conditional query only
        # needs the segment test and the signed box, never a scan of a face.
        p,q = self.grid.edges[f]
        axis = next(i for i in range(3) if p[i]!=q[i])
        sign = 1 if p<q else -1
        p = min(p,q)
        for b in self.layers():
            for o in self.candidates(p,b):
                u,v = self.segment(o,b)
                if not (min(u[axis],v[axis])<=p[axis]<max(u[axis],v[axis])):
                    continue
                if p[:axis]!=v[:axis] or p[axis+1:]!=u[axis+1:]:
                    continue
                if not axis:
                    for i in (1,2):
                        w = self.size(b)[i]
                        assert sum(o[i]<=y<o[i]+w for y in preimages(p[i],self.grid.L))
                yield o,b,sign*(1 if u[axis]<v[axis] else -1)
