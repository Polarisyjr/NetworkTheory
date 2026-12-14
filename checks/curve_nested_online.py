"""Exact small-instance emulator of moving slots and the two distinct marking levels."""
from collections import Counter, deque
from random import Random
from curve_cycle_chain import adjacency, check, shortest, ends
from curve_broken_cycles import cycles
from curve_nested_cubes import Cube, ball, verify_fill


def layout(old,members):
    a = len(members)
    if not a:
        return []
    if not a<=len(old)<=4*a:
        n = 1<<(((3*a+1)//2-1).bit_length())
        return (sorted(members)*4)[:n]
    slots = [x if x in members else None for x in old]
    counts = Counter(slots)
    for x in sorted(members):
        if not counts[x]:
            i = next(i for i,y in enumerate(slots) if y is None or counts[y]>1)
            counts[slots[i]] -= 1
            slots[i] = x
            counts[x] = 1
    for i,x in enumerate(slots):
        if x is None:
            y = min(members,key=lambda v:(counts[v],v))
            slots[i] = y
            counts[y] += 1
    assert set(slots)==members and max(Counter(slots).values())<=4
    return slots


class Partition:
    def __init__(self,owner,i,large):
        self.o,self.i,self.large = owner,i,large
        self.radius = owner.h+owner.D if large else owner.h
        self.j = i+2*large
        self.blocks = [set(owner.nodes)]
        self.weights = owner.weights[i,large]

    def split(self,key,u,v):
        g = self.o.g
        edges = set(g)-self.o.S[self.j]
        block = self.blocks[key]
        adj = adjacency(g,[e for e in edges if set(g[e][:2])<=block])
        weight = lambda w:sum(self.weights[x] for x in w)
        for j in range(0,2*self.o.s,2):
            for root in (u,v):
                inner = ball(g,adj,root,j*self.radius)
                outer = ball(g,adj,root,(j+2)*self.radius)
                if 2*len(outer)>len(block) or weight(outer-inner)*self.o.div>weight(inner):
                    continue
                chunk = ball(g,adj,root,(j+1)*self.radius)
                assert (u in chunk)!=(v in chunk)
                for x in outer-inner:
                    self.weights[x] *= 2
                    self.o.stats['shell'] += 1
                self.blocks[key] = block-chunk
                self.blocks.append(chunk)
                self.sync(key)
                self.sync(len(self.blocks)-1)
                self.o.stats['splits'] += 1
                return
        raise AssertionError('no split')

    def sync(self,key):
        o = self.o
        block = self.blocks[key]
        old = o.slots.get((self,key),[])
        new = layout(old,block&o.T[self.i])
        if old==new:
            return
        o.slots[self,key] = new
        for dis,slots in enumerate((old,new)):
            dim = len(slots).bit_length()-1
            for a in range(len(slots)):
                for k in range(dim):
                    b = a^(1<<k)
                    if b<a:
                        continue
                    name = (self,key,a,b)
                    ends_pair = slots[a],slots[b]
                    if len(old)==len(new) and ends_pair==(old[a],old[b])==(new[a],new[b]):
                        continue
                    if dis==0:
                        o.active.pop(name)
                        o.walks.pop(name,None)
                    else:
                        o.active[name] = ends_pair
                        o.queue.append((name,ends_pair))
                        o.stats['issued'] += 1


class Solver:
    def __init__(self,g,h,caps=None,seed=0):
        self.g,self.h = g,h
        self.nodes = set(adjacency(g,g))
        p = self.p = (len(g)+len(self.nodes)+1).bit_length()
        self.k = 4*p if caps is None else 1
        self.s,self.div = 128*p**3,16*p*p
        self.b = 2*p+2
        L = 4*(self.s+1)*h
        self.D = (p+2)*L
        U = 4*(self.s+1)*(h+self.D)
        Q = self.Q = 32*L+8
        F = 4096*(p+2)**3
        self.caps = caps or (64*F*L,64*F*U*Q**2)
        self.stress = caps is not None
        self.S = [set(g)]+[set() for _ in range(self.b+1)]
        self.T = [self.nodes]+[set() for _ in range(self.b+1)]
        self.load,self.stats = Counter(),Counter()
        self.walks,self.active,self.slots = {},{},{}
        self.queue = deque()
        self.weights,self.parts = {},{}
        for i in range(self.b):
            for large in (False,True):
                self.weights[i,large] = {x:1 for x in self.nodes}
                self.parts[i,large] = [Partition(self,i,large) for _ in range(self.k)]
                for part in self.parts[i,large]:
                    part.sync(0)
        self.rng = Random(seed)

    def mark(self,e,j):
        assert e not in self.S[j]
        self.stats['marked'] += 1
        for r in range(1,j+1):
            if e in self.S[r]:
                continue
            self.S[r].add(e)
            for name,w in list(self.walks.items()):
                part = name[0]
                if not part.large and part.i+1==r and e in map(abs,w):
                    self.walks.pop(name)
                    self.queue.append((name,self.active[name]))
                    self.stats['repairs'] += 1
            for u in self.g[e][:2]:
                if u in self.T[r]:
                    continue
                self.T[r].add(u)
                if r<self.b:
                    for large in (False,True):
                        for part in self.parts[r,large]:
                            key = next(k for k,block in enumerate(part.blocks) if u in block)
                            part.sync(key)
        if not self.stress:
            assert all(len(s)*self.Q**i<=len(self.g) for i,s in enumerate(self.S))

    def build(self):
        while self.queue:
            if self.stress and self.rng.randrange(3)==0:
                self.queue.rotate(self.rng.randrange(len(self.queue)))
            name,pair = self.queue.popleft()
            if self.active.get(name)!=pair or name in self.walks:
                continue
            u,v = pair
            part,key,a,b = name
            adj = adjacency(self.g,set(self.g)-self.S[part.j])
            w = shortest(adj,self.g,u,v)
            if w is None or len(w)>4*(self.s+1)*part.radius:
                part.split(key,u,v)
                continue
            self.walks[name] = w
            hits = []
            for edge in map(abs,w):
                k = part.i,part.large,edge
                self.load[k] += 1
                cap = self.caps[part.large]
                if isinstance(cap,tuple):
                    cap = cap[min(part.i,len(cap)-1)]
                assert self.load[k]<=cap
                if self.load[k]==cap:
                    hits.append(edge)
            for e in hits:
                self.mark(e,part.j)
        assert self.active.keys()==self.walks.keys()
        assert all(a>=b for a,b in zip(self.S,self.S[1:]))
        if self.S[self.b]:
            raise OverflowError(len(self.S[self.b]))
        for name,w in self.walks.items():
            u,v = self.active[name]
            check(self.g,w,u,v)
            part = name[0]
            if not part.large:
                assert set(map(abs,w)).isdisjoint(self.S[part.i+1])
                if set(map(abs,w))&self.S[part.i]:
                    self.stats['old small'] += 1
            elif set(map(abs,w))&self.S[part.i+2]:
                self.stats['old large'] += 1

    def verify(self,targets):
        small,big = [],[]
        last = next(i for i,s in enumerate(self.S) if not s)
        for i in range(last):
            for large,result in ((False,small),(True,big)):
                cubes = []
                for part in self.parts[i,large]:
                    for key,block in enumerate(part.blocks):
                        slots = self.slots.get((part,key),[])
                        assert set(slots)==self.T[i]&block
                        if not slots:
                            continue
                        c = Cube(block&self.T[i])
                        c.n,c.d = len(slots),len(slots).bit_length()-1
                        c.verts,c.main = slots,{v:x for x,v in enumerate(slots)}
                        c.physical({(c,x,y):self.walks[part,key,x,y] for x in range(c.n)
                                    for y in [x^(1<<k) for k in range(c.d)] if x<y})
                        cubes.append(c)
                result.append(cubes)
                adj = adjacency(self.g,set(self.g)-self.S[part.j])
                for u in self.nodes:
                    area = ball(self.g,adj,u,part.radius)
                    assert any(area<=block for pp in self.parts[i,large] for block in pp.blocks)
        return verify_fill(self.g,self.S[:last+1],targets,self.h,small,big)


def shell_test():
    # Count actual boundary duplications using a small illustrative weight ratio.
    n = 192
    g = {x:(x-1,x,1) for x in range(1,n)}
    a = Solver(g,1,(200,200))
    a.s,a.div = 24,4
    a.parts[0,True] = [Partition(a,0,True) for _ in range(8)]
    for t in a.parts[0,True]:
        t.radius = 1
        t.sync(0)
        i = 0
        while i<len(t.blocks):
            w = t.blocks[i]
            if max(w)-min(w)>4*(a.s+1):
                t.split(i,min(w),max(w))
            else:
                i += 1
    for x in a.nodes:
        near = {y for y in a.nodes if abs(x-y)<=1}
        assert any(near<=block for t in a.parts[0,True] for block in t.blocks)
    print('path boundary checks','splits',a.stats['splits'],'shell visits',a.stats['shell'],
          'peak visits',max(a.weights[0,True].values()).bit_length()-1)


def main():
    cube = [(x,x+k) for x in range(8) for k in (1,2,4) if not x&k]
    ladder = [(i,i+2) for i in range(30)]+[(i,i+1) for i in range(0,32,2)]
    for edges,caps,seed in [(cube,None,0)]+[(ladder,((1000,6,1000),(20,8,1000)),s)
                                             for s in (0,1,2,3)]:
        g = {i:(u,v,1) for i,(u,v) in enumerate(edges,1)}
        targets = list(cycles(g))
        a = Solver(g,max(map(len,targets)),caps,seed)
        a.build()
        result = a.verify(targets)
        assert result['cycles']==len(targets)
        if caps:
            assert a.stats['repairs'] and a.stats['old large']
        print('stress' if caps else 'theorem','seed',seed,'sizes',[len(s) for s in a.S if s],
              dict(a.stats),'verified cycles',result['cycles'])
    shell_test()
    overload = Solver(g,32,(100,19),0)
    try:
        overload.build()
    except OverflowError as ex:
        print('outside theorem: uniform low caps hit last level, size',ex.args[0])
    else:
        raise AssertionError('expected bottom overflow')
    print('signed lifts, padding, live slot endpoints and physical loads checked')


if __name__=='__main__':
    main()
