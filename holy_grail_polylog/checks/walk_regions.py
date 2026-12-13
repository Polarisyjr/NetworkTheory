"""Hierarchical distance updates. All labels and prices use a common scale."""
from heapq import heappop,heappush


def components(n,arcs,s,t):
    # Keep different weak components off the terminals as separate subtrees.
    adj = [[] for _ in range(n)]
    for u,v,_ in arcs:
        if u not in (s,t) and v not in (s,t) and u!=v:
            adj[u].append(v)
            adj[v].append(u)
    seen = set()
    parts = []
    for root in range(n):
        if root in seen:
            continue
        seen.add(root)
        row = [root]
        for u in row:
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    row.append(v)
        parts.append(row)
    return parts


class Regions:
    """root, component blocks and their binary subdivisions.
    Caller can substitute a partition and ordering via the parts argument.
    """
    def __init__(self,n,arcs,s,t,audit=False,parts=None):
        self.arcs = arcs
        self.rows = [[] for _ in range(n)]
        volume = [1]*n
        for i,(u,v,_) in enumerate(arcs):
            self.rows[u].append(i)
            volume[u] += 1
            volume[v] += 1
        self.members = []
        self.chain = [[] for _ in range(n)]
        self.volume = []
        self.level = []
        self.parent = []
        def add(group,parent):
            idx = len(self.members)
            self.members.append(group)
            self.volume.append(sum(volume[v] for v in group))
            self.parent.append(parent)
            self.level.append(0 if parent is None else self.level[parent]+1)
            for v in group:
                self.chain[v].append(idx)
            return idx

        def split(group,parent):
            idx = add(group,parent)
            if len(group)>1:
                mid = len(group)//2
                split(group[:mid],idx)
                split(group[mid:],idx)

        if parts is None:
            parts = components(n,arcs,s,t)
        assert sorted(v for group in parts for v in group)==list(range(n))
        root = add(list(range(n)),None)
        for group in parts:
            assert group
            if len(group)==n:
                split(group[:n//2],root)
                split(group[n//2:],root)
            else:
                split(group,root)

        self.scale = max(self.level)+1
        self.epoch = [0]*n
        self.saved = [0]*len(arcs)
        self.charges = [0]*len(self.members)
        self.resets = [0]*len(self.members)
        self.paid = self.masked = self.work = 0
        self.t = t
        self.audit = audit
        if audit:
            self.certs = [None]*len(self.members)
            self.windows = [None]*len(self.members)
            self.closed = [0]*len(self.members)
            self.periods = [0]*len(self.members)

    def charge(self,i,d,prices):
        v = self.arcs[i][1]
        if self.saved[i]!=self.epoch[v]:
            self.masked += 1
            return None
        self.paid += 1
        winner = None
        for j in self.chain[v]:
            self.charges[j] += 1
            if self.audit and self.certs[j] is not None:
                # A paid read requires a changed price or boundary.
                assert not self.stable(self.certs[j],d,prices)
            if self.charges[j]%self.volume[j]==0:
                if winner is None:
                    winner = j
        return winner

    def stable(self,snapshot,d,prices):
        old,exits,_ = snapshot
        return (all(prices[i]==p for i,p in old) and
                all(d[v]-dv<=p//self.scale for v,dv,p in exits))

    def note(self,j,d,prices):
        if not self.audit:
            return
        # Covering resets give every descendant a fresh certificate.
        for a,group in enumerate(self.members):
            if j not in self.chain[group[0]] or self.level[a]<self.level[j]:
                continue
            self.certs[a] = self.snapshot(a,d,prices)

    def snapshot(self,j,d,prices):
        group = self.members[j]
        old,exits = [],[]
        for u in group:
            for i in self.rows[u]:
                old.append((i,prices[i]))
                v = self.arcs[i][1]
                if j not in self.chain[v]:
                    exits.append((v,d[v],prices[i]))
        return old,exits,[d[v] for v in group]

    def check(self,d,prices):
        for j,c in enumerate(self.certs):
            if c and self.stable(self.certs[j],d,prices):
                assert c[2]==[d[v] for v in self.members[j]]
            # Independently delimit intervals by price and boundary motion.
            # Do not use the repair timestamps as interval endpoints.
            assert self.charges[j]-self.closed[j]<=self.volume[j]
            w = self.windows[j]
            if w is None or not self.stable(w,d,prices):
                self.windows[j] = self.snapshot(j,d,prices)
                self.closed[j] = self.charges[j]
                self.periods[j] += 1

    def repair(self,j,H,d,prices):
        """Solve the max(old, min(neighbor + length)) equations in the block."""
        group = self.members[j]
        self.resets[j] += 1
        self.work += self.volume[j]
        rev = {u:[] for u in group}
        best = {u:H for u in group}
        pq = []
        for u in group:
            if u==self.t:
                best[u] = 0
            for i in self.rows[u]:
                _,v,_ = self.arcs[i]
                length = (4*self.scale-self.level[j])*(prices[i]//self.scale)
                if v in rev:
                    rev[v].append((u,length))
                else:
                    best[u] = min(best[u],max(d[u],d[v]+length))
            if best[u]<H:
                heappush(pq,(best[u],u))
        while pq:
            a,v = heappop(pq)
            if best[v]!=a:
                continue
            for u,length in rev[v]:
                b = max(d[u],a+length)
                if b<best[u]:
                    best[u] = b
                    heappush(pq,(b,u))
        if self.audit:
            for u in group:
                cost = 0 if u==self.t else H
                for i in self.rows[u]:
                    _,v,_ = self.arcs[i]
                    length = (4*self.scale-self.level[j])*(prices[i]//self.scale)
                    cost = min(cost,best.get(v,d[v])+length)
                assert best[u]==max(d[u],cost)
        for u in group:
            self.epoch[u] += 1
        return best

    def stats(self,stale):
        assert self.paid+self.masked==stale
        assert self.masked<=self.work<=self.scale*self.paid
        if self.audit:
            # Cheapest complete covering by nodes of this hierarchy.
            cost = [p*w for p,w in zip(self.periods,self.volume)]
            below = [0]*len(cost)
            for j in range(len(cost)-1,-1,-1):
                if below[j]:
                    cost[j] = min(cost[j],below[j])
                assert self.charges[j]<=cost[j]
                if j:
                    below[self.parent[j]] += cost[j]
            assert self.paid<=cost[0]
            self.cover = cost[0]
        return (sum(self.resets),self.paid,self.masked,self.work,self.resets[0])


class Plan:
    """Optional prior on where changes of boundary labels are costly."""
    def __init__(self,parts):
        self.parts = parts

    def __call__(self,n,arcs,s,t,audit):
        return Regions(n,arcs,s,t,audit,self.parts)

    def seed(self,n,arcs,s,t,H,K,base):
        from math import isqrt
        assert sorted(v for row in self.parts for v in row)==list(range(n))
        block = [None]*n
        volume = []
        for j,row in enumerate(self.parts):
            volume.append(len(row))
            for v in row:
                block[v] = j
        groups = {}
        for i,(u,v,a) in enumerate(arcs):
            volume[block[u]] += 1
            volume[block[v]] += 1
            if (block[u]!=block[v] and v!=t
                    and not (u==s and len(self.parts[block[u]])==1)):
                groups.setdefault((block[u],v),[]).append(i)
        budgets = []
        for (j,v),edges in groups.items():
            c = sum(arcs[i][2] for i in edges)
            w = isqrt(volume[j]*c-1)+1
            budgets.append((edges,w,c,volume[j]))
        total = sum(w for _,w,_,_ in budgets)
        prices = [max(1,p//2) for p in base]
        for edges,w,c,vol in budgets:
            b = max(1,(H*K*w)//(32*total*c))
            assert b*64*total*c>=H*K*w and vol*c<=w*w
            for i in edges:
                prices[i] = max(prices[i],b)
        return prices
