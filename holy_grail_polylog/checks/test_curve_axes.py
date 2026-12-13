"""Test the asymmetric 3-axis extension and both compensation factors."""
from collections import defaultdict
from fractions import Fraction as F
from random import Random
from curve_aspect import Aspect,fold,preimages
from curve_boxes import Grid,add,clean,vertex


class Axes(Aspect):
    def __init__(self,grid,rng,cost):
        super().__init__(grid,rng,1)
        self.cost = cost

    def layers(self):
        b = 1
        while b<self.cost[0]*self.grid.L:
            yield b
            b *= 2

    def size(self,b):
        return tuple(min(self.grid.L,max(1,b//c)) for c in self.cost)

    def forced(self,o,b,j,p):
        # Unfolded positions with the correct transverse coordinates.
        a = self.origin(o,2*b)
        if j and self.hub(a,2*b) is not None:
            return 0
        paths = 1
        for i in range(3):
            if i==j:
                continue
            start,n = (a[i],self.size(2*b)[i]) if i<j else (o[i],self.size(b)[i])
            images = preimages(p[i],self.grid.L) if i else [p[i]]
            size = self.grid.L+int(not i)
            count = sum(start<=x<start+n for x in images)
            assert count==sum(fold(y,size)==p[i] for y in range(start,start+n))
            paths *= count
        return paths


def run(L,cost):
    grid = Grid(L,14,missing_edges=False)
    rng = Random(17)
    obj = Axes(grid,rng,cost)
    layers = list(obj.layers())
    for i,c in enumerate(cost):
        prob = F(0)
        for b in layers:
            s = obj.size(b)
            if s[i]==L:
                continue
            if 2*b==cost[0]*L or (i and obj.size(2*b)[i]==L):
                after = 0
            else:
                after = F(1,obj.size(2*b)[i])
            mass = F(1,s[i])-after
            prob += mass
            assert 0<=mass*max(1,F(b,c))<=1
        assert prob==1
    for b in layers:
        s = obj.size(b)
        for j,c in enumerate(cost):
            if b<c:
                continue
            for i,d in enumerate(cost):
                if s[i]<L:
                    assert c*s[j]<=b<=d*s[i]
                    if i!=j:
                        assert F(c,d)<=s[i]
    panel = obj.plane()
    rows = [defaultdict(int) for j in range(grid.ret)]
    for i,(p,q) in enumerate(grid.edges[:-1]):
        source = next(k for k in range(3) if p[k]!=q[k])
        last = max(b for b in layers if obj.origin(p,b)!=obj.origin(q,b))
        col = obj.column(i)
        bal = defaultdict(int)
        for j,w in list(col.items())+[(grid.ret,panel.get(i,0)),(i,-1)]:
            x,y = grid.edges[j]
            bal[vertex(x,L)] += w
            bal[vertex(y,L)] -= w
        assert not clean(bal)
        for j,w in col.items():
            x,y = grid.edges[j]
            target = next(k for k in range(3) if x[k]!=y[k])
            assert cost[target]<=last
            assert abs(w)*F(cost[target],cost[source])<=2*len(layers)*max(1,F(last,cost[source]))
            rows[j][i] += w
    cuts = {}
    total = 0
    for f,row in enumerate(rows):
        p,q = grid.edges[f]
        j = next(i for i in range(3) if p[i]!=q[i])
        got = defaultdict(int)
        for o,b,sign in obj.hits(f):
            assert obj.forced(o,b,j,min(p,q))>0
            if (o,b) not in cuts:
                cuts[o,b] = list(obj.cut(o,b))
            add(got,cuts[o,b],sign)
            total += 1
        assert clean(got)==row
    print('L axis_cost levels hits',L,cost,len(layers),total)


if __name__=='__main__':
    for cost in ((1,2,4),(16,1,2),(2,16,1),(1,1<<30,2),(1<<10,2,1)):
        run(4,cost)
    run(8,(4,1,2))
