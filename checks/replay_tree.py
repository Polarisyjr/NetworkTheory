"""M78. Reuse a quotient tree across cuts without visiting every crossing pair."""
from collections import defaultdict
from heapq import heapify,heappush,heappop


class Reusable:
    def __init__(self,B,hot,err,J,builder,beta,tree_beta=None):
        self.B,self.J = B,J
        runs,self.links,b,arcs = B.shrink(hot,err)
        self.tree = C = builder(len(b),arcs,[z for _,_,z in arcs])
        if beta is not None and 4*C.quality>beta:
            raise OverflowError('quotient quality')
        self.witness = None
        if tree_beta is not None:
            from treecheck import TreeCheck
            self.witness = TreeCheck(len(b),arcs,b,J,tree_beta)
        self.initial = [z for _,_,z in arcs]
        self.current = self.initial.copy()
        self.changed = set()
        self.err = C.targets(b)
        self.dirty = {}
        self.width,self.sq,self.time,self.shift,self.length = ([0]*len(self.err) for _ in range(5))
        self.heaps = [[] for _ in self.err]
        self.owner = {}
        self.used,self.generation = {},defaultdict(int)
        index = {(a,b):e for e,(a,b,_) in enumerate(arcs)}
        self.wakeups = 0
        self.size = len(runs)
        for a,b,x,c,d,y in B.pairs(runs):
            self.size += 1
            for key in B.rectangle(a,b,c,d):
                edge = index[min(x,y),max(x,y)]
                self.owner[key] = (edge,1 if x<y else -1)
                self.used[key] = 0
                for j,_ in C.inc[edge]:
                    self.width[j] += B.mass[key]
                    self.sq[j] += B.sq[key]
                    self.length[j] += 1
                self.arm(key)
        for j in range(len(self.err)):
            self.mark(j)

    def mark(self,j):
        if self.J*abs(self.err[j])>self.width[j]:
            self.dirty[j] = None
        else:
            self.dirty.pop(j,None)

    def arm(self,key):
        B = self.B
        heap = B.heaps[key]
        while heap and heap[0][2]!=B.version[heap[0][1]]:
            heappop(heap)
        gap = heap[0][0]-B.clocks[key]
        assert gap>0
        path = self.tree.inc[self.owner[key][0]]
        interval = (gap+len(path)-1)//len(path)
        self.generation[key] += 1
        for j,_ in path:
            queue = self.heaps[j]
            heappush(queue,(self.time[j]+interval,key,self.generation[key]))
            if len(queue)>2*self.length[j]+1:
                queue[:] = [z for z in queue if z[2]==self.generation[z[1]]]
                heapify(queue)

    def sync(self,key,extra=0):
        path = self.tree.inc[self.owner[key][0]]
        now = sum(self.time[j] for j,_ in path)
        due = self.B.advance([key],now-self.used[key]+extra)
        self.used[key] = now
        return due

    def apply(self,j,amount):
        self.shift[j] += amount
        self.time[j] += abs(amount)
        queue = self.heaps[j]
        due = set()
        rearm = set()
        while queue and queue[0][0]<=self.time[j]:
            _,key,gen = heappop(queue)
            if gen==self.generation[key]:
                self.wakeups += 1
                due.update(self.sync(key))
                rearm.add(key)
        return due,rearm

    def direct(self,keys,step):
        due,rearm = set(),set()
        for key in keys:
            if key in self.owner:
                due.update(self.sync(key,step))
                rearm.add(key)
            else:
                due.update(self.B.advance([key],step))
        return due,rearm

    def value(self,e):
        for key in self.B.paths[e]:
            if key in self.owner:
                i,s = self.owner[key]
                return s*sum(self.shift[j]*a for j,a in self.tree.inc[i])
        return 0

    def replace(self,e,before,after,rearm):
        for key in self.B.paths[e]:
            if key in self.owner:
                i,s = self.owner[key]
                more = self.sync(key)
                assert not more
                rearm.add(key)
                v = self.current[i]+after-before
                self.current[i] = v
                if self.witness is not None:
                    self.witness.update(i,after-before,s*(after-before))
                if 2*v<self.initial[i] or v>2*self.initial[i]:
                    self.changed.add(i)
                else:
                    self.changed.discard(i)
                for j,a in self.tree.inc[i]:
                    self.err[j] -= a*s*(after-before)
                    self.width[j] += after-before
                    self.sq[j] += after**2-before**2
                    self.mark(j)
                break
        self.B.refresh(e,before,after)

    def close(self,shifts):
        for key in self.owner:
            remaining = self.sync(key)
            assert not remaining
        pot = self.shift+[0]
        for j in reversed(range(len(self.err))):
            pot[j] += pot[self.tree.parent[j]]
        for j,(u,v) in self.links.items():
            shifts[j] += pot[u]-pot[v]
