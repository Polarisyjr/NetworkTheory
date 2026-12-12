"""Incremental execution of reversal.solve. No global scan between phases."""
from collections import defaultdict
from heapq import heappush, heappop
from math import inf
from blocking import block
from pull_block import pull
from deficit import div

INF = (inf, inf)


def break_cycles(batch,edges):
    """Raise the internal fee on DFS back edges only. Never split capacity."""
    adj = defaultdict(list)
    for i,sign,w in batch:
        if not w:
            u,v,_ = edges[i]
            if sign<0:
                u,v = v,u
            adj[u].append((v,i,sign))
    seen,active = set(),set()
    count = 0
    for start in list(adj):
        if start in seen:
            continue
        seen.add(start)
        active.add(start)
        stack = [start]
        while stack:
            a = stack[-1]
            if not adj[a]:
                stack.pop()
                active.remove(a)
                continue
            b,i,sign = adj[a].pop()
            if b in active:
                batch[i,sign,1] += batch.pop((i,sign,0))
                count += 1
            elif b not in seen:
                seen.add(b)
                active.add(b)
                stack.append(b)
    return count


class Labels:
    """Shortest fees, with hop count used only for choosing tree parents."""
    def __init__(self,stats):
        self.stats = stats
        self.arcs = []
        self.cap = []
        self.heap = []
        self.label = []
        self.parent = {}
        self.children = defaultdict(set)

    def vertex(self,lower):
        v = len(self.label)
        self.label.append(lower)
        self.heap.append([])
        return v

    def key(self,i):
        u,v,w,parcel = self.arcs[i]
        d,h = self.label[u]
        return (d+w,h+1),i

    def add(self,u,v,w,capacity,parcel=None):
        i = len(self.arcs)
        self.arcs.append((u,v,w,parcel))
        self.cap.append(capacity)
        heappush(self.heap[v],self.key(i))

    def attach(self,v,i):
        self.parent[v] = i
        self.children[self.arcs[i][0]].add(v)

    def boundary(self,v,lost,waiting):
        """Return the best external predecessor, waking deferred edges later."""
        row = self.heap[v]
        while row:
            key,i = row[0]
            u = self.arcs[i][0]
            if not self.cap[i]:
                heappop(row)
            elif u in lost:
                heappop(row)
                waiting[u].append(i)
                self.stats['defer'] += 1
            else:
                cand = self.key(i)
                if cand[0]==key:
                    return cand
                assert cand[0]>key
                heappop(row)
                heappush(row,cand)
                self.stats['stale'] += 1
        return INF,None

    def invalidate(self,deleted):
        """Process parent losses in old lexicographic order, before insertion."""
        suspects = []
        for i in deleted:
            v = self.arcs[i][1]
            if self.parent.get(v)==i:
                heappush(suspects,(self.label[v],v))
        lost,waiting = set(),defaultdict(list)
        while suspects:
            old,v = heappop(suspects)
            if v in lost:
                continue
            parent = self.arcs[self.parent.pop(v)][0]
            self.children[parent].remove(v)
            best,i = self.boundary(v,lost,waiting)
            if best==old:
                self.stats['saved'] += 1
                self.attach(v,i)
                continue
            assert best>old
            lost.add(v)
            for w in self.children[v]:
                heappush(suspects,(self.label[w],w))
        self.stats['changed'] += len(lost)
        for v in lost:
            assert not self.children.pop(v,None)
        return lost,waiting

    def repair(self,lost,waiting):
        queue = []
        for v in lost:
            key,i = self.boundary(v,lost,waiting)
            if key!=INF:
                heappush(queue,(key,i))
        while queue:
            key,i = heappop(queue)
            v = self.arcs[i][1]
            if v not in lost:
                continue
            lost.remove(v)
            assert key>=self.label[v]
            self.label[v] = key
            self.attach(v,i)
            for j in waiting.pop(v,()):
                b = self.arcs[j][1]
                cand = self.key(j)
                heappush(self.heap[b],cand)
                if b in lost:
                    heappush(queue,cand)
        for v in lost:
            self.label[v] = INF
        for row in waiting.values():
            for i in row:
                heappush(self.heap[self.arcs[i][1]],self.key(i))

    def pull_phase(self,s,t,limit):
        # Keep popped entries outside the heap until the blocking call ends.
        def take(v):
            row = self.heap[v]
            d = self.label[v][0]
            while row and row[0][0][0]<=d:
                old,i = heappop(row)
                if not self.cap[i]:
                    continue
                new = self.key(i)
                if new[0]!=old:
                    assert new[0]>old
                    self.stats['stale'] += 1
                assert new[0][0]>=d
                if new[0][0]==d:
                    return i,self.arcs[i][0],self.cap[i]
                heappush(row,new)
            return None

        amount,moves,dead = pull(s,t,limit,take)
        self.stats['pulled'] += len(moves)
        self.stats['dead'] += len(dead)
        for i,z in moves.items():
            u,v,w,key = self.arcs[i]
            assert z or u in dead
            heappush(self.heap[v],self.key(i))
        return amount,moves

    def tight(self,t):
        """Reverse search from t. Equal fee with larger hop count is allowed."""
        vertices = {t:0}
        stack = [t]
        arcs = []
        while stack:
            v = stack.pop()
            d = self.label[v][0]
            row = self.heap[v]
            keep = []
            while row and row[0][0][0]<=d:
                old,i = heappop(row)
                if not self.cap[i]:
                    continue
                new = self.key(i)
                if new[0]!=old:
                    assert new[0]>old
                    self.stats['stale'] += 1
                assert new[0][0]>=d
                if new[0][0]>d:
                    heappush(row,new)
                    continue
                keep.append(new)
                arcs.append(i)
                u = self.arcs[i][0]
                if u not in vertices:
                    vertices[u] = len(vertices)
                    stack.append(u)
            for item in keep:
                heappush(row,item)
        self.stats['tight'] += len(arcs)
        arcs.sort()
        return vertices,arcs


def solve(n,edges,s,t,*,target=None,budget=None,stats=None,audit=None,mode="pull",acyclic=False):
    assert mode in ("pull","full","hybrid")
    assert 0<=s<n and 0<=t<n and s!=t
    assert all(isinstance(c,int) and c>=0 for u,v,c in edges)
    upper = sum(c for u,v,c in edges if u==s)
    limit = upper+1 if target is None else target
    assert limit>=0
    if stats is None:
        stats = {}
    stats.update(raised=0,used=0,pulled=0,dead=0,tight=0,stale=0,defer=0,changed=0,saved=0)
    net = Labels(stats)
    for _ in range(n):
        net.vertex((0,0))
    first = defaultdict(int)
    for i,(u,v,c) in enumerate(edges):
        if c and u!=v and v!=s and u!=t:
            first[i,1,0] = c
    if acyclic:
        stats['raised'] += break_cycles(first,edges)
    for (i,sign,w),z in first.items():
        u,v,_ = edges[i]
        net.add(u,v,w,z,(i,sign))
    del first
    net.repair(set(range(n))-{s},defaultdict(list))
    x = [0]*len(edges)
    value,log,cut = 0,[],None
    while value<limit:
        d = net.label[t][0]
        if audit:
            audit(net,s,t,None)
        if d==inf:
            cut = {v for v in range(n) if net.label[v]!=INF}
            assert value==sum(c for u,v,c in edges if u in cut and v not in cut)
            break
        if budget is not None and len(log)>=budget:
            break
        assert d<=2*(n-1) and (not log or d>log[-1][0])
        if mode=="full" or (mode=="hybrid" and not log):
            ids,tight = net.tight(t)
            if audit:
                audit(net,s,t,tight)
            active = [(ids[net.arcs[i][0]],ids[net.arcs[i][1]],net.cap[i]) for i in tight]
            amount,y = block(len(ids),active,ids[s],ids[t],limit-value)
            moves = zip(tight,y)
        else:
            amount,got = net.pull_phase(s,t,limit-value)
            moves = got.items()
        assert not acyclic or amount>0
        value += amount
        log.append((d,amount))
        new = defaultdict(int)
        deleted = []
        for j,z in moves:
            parcel = net.arcs[j][3]
            if not z or parcel is None:
                continue
            stats["used"] += 1
            i,sign = parcel
            x[i] += z*sign
            u,v,c = edges[i]
            assert 0<=x[i]<=c
            net.cap[j] -= z
            if not net.cap[j]:
                deleted.append(j)
            if sign>0:
                u,v = v,u
            if v!=s and u!=t:
                w = max(0,net.label[v][0]-net.label[u][0])
                assert w<=1
                new[i,-sign,w] += z
        if value==limit:
            break
        lost,waiting = net.invalidate(deleted)
        if acyclic:
            stats["raised"] += break_cycles(new,edges)
        copies = {}
        for (i,sign,w),z in new.items():
            u,v,c = edges[i]
            if sign<0:
                u,v = v,u
            for a in (u,v):
                if a not in copies:
                    b = net.vertex((net.label[a][0],0))
                    copies[a] = b
                    lost.add(b)
                    net.add(a,b,1,upper+1)
                    net.add(b,a,0,upper+1)
            net.add(copies[u],copies[v],w,z,(i,sign))
        net.repair(lost,waiting)
    stats['stored'] = len(net.arcs)+len(net.label)
    assert all(0<=z<=c for (_,_,c),z in zip(edges,x))
    assert div(n,edges,x)==[value*((v==s)-(v==t)) for v in range(n)]
    return value,x,cut,log
