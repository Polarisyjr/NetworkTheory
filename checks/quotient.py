"""M76. Contract cold tree edges, aggregate the true current graph by rectangles."""
from bisect import bisect_right
from collections import defaultdict
from heapq import heappop,heappush,heapify
from cut_sweep import spanning


def segments(a,b,N):
    """Canonical intervals of [a,b) in a complete binary tree."""
    a += N
    b += N
    while a<b:
        if a&1:
            yield a
            a += 1
        if b&1:
            b -= 1
            yield b
        a >>= 1
        b >>= 1


def chain(i,N):
    i += N
    while i:
        yield i
        i >>= 1


def layout(C):
    end = len(C.parent)
    children = [[] for _ in range(end)]
    for v,j in enumerate(C.parent[:-1]):
        children[j].append(v)
    stack = [end-1]
    left,right = [0]*end,[0]*end
    pos = 0
    while stack:
        j = stack.pop()
        if j<0:
            right[~j] = pos
        else:
            left[j] = pos
            stack.append(~j)
            if j<C.n:
                pos += 1
            else:
                stack.extend(children[j])
    assert pos==C.n
    return left,right


class Boxes:
    def __init__(self,C,a,h,T,J):
        self.left,self.right = layout(C)
        N = self.N = 1<<(C.n-1).bit_length()
        self.n = C.n
        self.T,self.J = T,J
        self.mass = defaultdict(int)
        self.sq = defaultdict(int)
        self.clocks = defaultdict(int)
        self.heaps = defaultdict(list)
        self.degree = defaultdict(int)
        self.version = [0]*len(a)
        self.paths = []
        self.targets = defaultdict(list)
        for e,(u,v,_) in enumerate(a):
            path = [(x,y) for x in chain(self.left[u],N) for y in chain(self.left[v],N)]
            self.paths.append(path)
            for x in chain(self.left[u],N):
                self.targets[x].append(self.left[v])
            for key in path:
                self.degree[key] += 1
            self.refresh(e,0,h[e])
        for points in self.targets.values():
            points.sort()

    def refresh(self,e,before,after):
        self.version[e] += 1
        path = self.paths[e]
        unit = 128*self.J*len(path)*after
        wait = (self.T**2+unit-1)//unit
        for key in path:
            self.mass[key] += after-before
            self.sq[key] += after**2-before**2
            heap = self.heaps[key]
            heappush(heap,(self.clocks[key]+wait,e,self.version[e]))
            if len(heap)>2*self.degree[key]+1:
                heap[:] = [v for v in heap if self.version[v[1]]==v[2]]
                heapify(heap)

    def advance(self,keys,step):
        due = set()
        for key in keys:
            self.clocks[key] += step
            heap = self.heaps[key]
            while heap and heap[0][0]<=self.clocks[key]:
                _,e,v = heappop(heap)
                if self.version[e]==v:
                    due.add(e)
        return due

    def rectangle(self,a,b,c,d):
        for i in segments(a,b,self.N):
            for j in segments(c,d,self.N):
                if (i,j) in self.mass:
                    yield (i,j)

    def pairs(self,runs):
        """Nonempty ordered run pairs. Only the endpoint order is queried."""
        starts = [a for a,_,_ in runs]
        for a,b,x in runs:
            hit = set()
            for node in segments(a,b,self.N):
                points = self.targets.get(node,())
                i = 0
                while i<len(points):
                    j = bisect_right(starts,points[i])-1
                    hit.add(j)
                    i = bisect_right(points,runs[j][1]-1,lo=i+1)
            for j in sorted(hit):
                c,d,y = runs[j]
                if x!=y:
                    yield a,b,x,c,d,y

    def blocks(self,coeff):
        """Lift differences along selected tree edges to constant leaf runs."""
        events = defaultdict(int)
        events[0] = events[self.n] = 0
        for j,x in coeff.items():
            events[self.left[j]] += x
            events[self.right[j]] -= x
        points = sorted(events)
        value = 0
        for a,b in zip(points,points[1:]):
            value += events[a]
            yield a,b,value

    def boundary(self,coeff):
        runs = list(self.blocks(coeff))
        for a,b,x in runs:
            for c,d,y in runs:
                if x!=y:
                    assert abs(x-y)==1
                    yield from self.rectangle(a,b,c,d)

    def shrink(self,hot,err,mass=None):
        """One vertex per component of the tree after deleting hot rows."""
        if mass is None:
            mass = self.mass
        idx = {j:k+1 for k,j in enumerate(sorted(hot))}
        # Intervals nest. For tied endpoints higher IDs are ancestors.
        events = []
        for j in idx:
            events.extend([(self.left[j],1,-j),(self.right[j],0,j)])
        stack = [0]
        demand = [0]*(1+len(hot))
        runs = []
        links = {}
        last = 0
        for pos,start,index in sorted(events):
            if last<pos:
                runs.append((last,pos,stack[-1]))
            last = pos
            if start:
                j = -index
                u,v = idx[j],stack[-1]
                demand[u] += err[j]
                demand[v] -= err[j]
                links[j] = u,v
                stack.append(u)
            else:
                assert idx[index]==stack.pop()
        assert stack==[0]
        if last<self.n:
            runs.append((last,self.n,0))
        weights = defaultdict(int)
        for a,b,x,c,d,y in self.pairs(runs):
            val = sum(mass.get(key,0) for key in self.rectangle(a,b,c,d))
            if val:
                weights[min(x,y),max(x,y)] += val
        return runs,links,demand,[(u,v,w) for (u,v),w in weights.items()]

    def query(self,hot,err,J,builder=spanning,quality=None):
        runs,links,demand,arcs = self.shrink(hot,err)
        n = len(demand)
        C = builder(n,arcs,[w for _,_,w in arcs])
        if quality is not None and C.quality>quality:
            raise OverflowError('quotient quality')
        sums = C.targets(demand)
        width = [0]*len(sums)
        for (_,_,w),path in zip(arcs,C.inc):
            for j,_ in path:
                width[j] += w
        k = max(range(len(sums)),key=lambda j:J*abs(sums[j])-width[j])
        if J*abs(sums[k])<=width[k]:
            return None
        label = [0]*len(C.parent)
        for j in reversed(range(len(label)-1)):
            label[j] = int(j==k) or label[C.parent[j]]
        coeff = {j:label[u]-label[v] for j,(u,v) in links.items() if label[u]!=label[v]}
        assert sum(err[j]*x for j,x in coeff.items())==sums[k]
        assert coeff
        return coeff,sums[k],width[k]
