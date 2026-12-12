"""Dyadic capacities and divide-and-conquer by an ordered vertex split.

A node keeps the maximum flow at its last requested bit. Children are lazy.
The first and last vertices of each local instance are its terminals.
"""
from collections import Counter, deque
from blocking import block
from deficit import div
from tight_tree import verify_transport
from port_repair import repair


def reachable(n,adj,s):
    d = [n]*n
    d[s] = 0
    q = deque([s])
    while q:
        v = q.popleft()
        for u in adj[v]:
            if d[u]==n:
                d[u] = d[v]+1
                q.append(u)
    return d


def feasible(n,g,x,F):
    return (len(g)==len(x) and all(0<=z<=c for (_,_,c),z in zip(g,x))
            and div(n,g,x)==[F]+[0]*(n-2)+[-F])


def advance(n,g,x,F,phases,stop,stats,radius=None,mutual=False):
    """In-place shortest blocking phases. Finish with a cut, or stop at budget."""
    while True:
        assert feasible(n,g,x,F)
        adj = [[] for _ in range(n)]
        rev = [[] for _ in range(n)]
        residual = []
        for i,((a,b,c),z) in enumerate(zip(g,x)):
            for u,v,w,sign in ((a,b,c-z,1),(b,a,z,-1)):
                if w and v!=0 and u!=n-1:
                    residual.append((u,v,w,i,sign))
                    adj[u].append(v)
                    rev[v].append(u)
        ds = reachable(n,adj,0)
        D = ds[-1]
        stats['scan'] += n+len(g)
        if D==n:
            cut = [i for i,(u,v,c) in enumerate(g) if ds[u]<n==ds[v]]
            assert F==sum(g[i][2] for i in cut)
            return F,cut
        if radius is not None and D>radius:
            return F,None
        if stop is not None and len(phases)>=stop:
            return F,None
        dt = reachable(n,rev,n-1)
        if mutual:
            # The first and last arcs may belong to different hop lengths.
            # Keep both distance labels tight on every interior arc.
            active = []
            for a in residual:
                u,v = a[:2]
                if v==0 or u==n-1 or ds[u]==n or dt[v]==n:
                    continue
                if radius is not None and ds[u]+1+dt[v]>radius:
                    continue
                if u!=0 and v!=n-1 and (ds[u]+1!=ds[v] or dt[u]!=1+dt[v]):
                    continue
                active.append(a)
        else:
            active = [a for a in residual if ds[a[0]]+1+dt[a[1]]==D]
        amount,flow = block(n,[a[:3] for a in active],0,n-1,
                            1+sum(a[2] for a in active if a[0]==0))
        assert amount>0 and (not phases or D>phases[-1][0])
        if mutual:
            lengths = {ds[a[0]]+1 for a,z in zip(active,flow) if a[1]==n-1 and z}
            stats['lengths'] = max(stats['lengths'],len(lengths))
        for (_,_,_,i,sign),z in zip(active,flow):
            x[i] += sign*z
        phases.append((D,amount))
        F += amount
        stats['phases'] += 1
        stats['active'] += len(active)


class Node:
    def __init__(self,n,g,bits,probe,stats,trace,bands,mutual,depth=0):
        self.n,self.g = n,g
        self.x = [0]*len(g)
        self.F = 0
        self.cut = [i for i,(u,v,c) in enumerate(g) if u==0]
        self.bits,self.bit = bits,bits
        self.probe,self.stats,self.trace,self.depth = probe,stats,trace,depth
        self.bands,self.mutual = bands,mutual
        self.children = None
        stats['nodes'] += 1
        stats['storage'] += n+len(g)

    def divide(self):
        n = self.n
        h = n//2
        left,right = [],[]
        L,R = {},{}
        for i,(u,v,c) in enumerate(self.g):
            # Direct terminal arcs are never passed on to children.
            if u==0 and v==n-1:
                continue
            if u<h and (v<h or u!=0):
                L[i] = len(left)
                left.append((u,min(v,h),c))
            if v>=h and (u>=h or v!=n-1):
                R[i] = len(right)
                right.append((max(0,u-h+1),v-h+1,c))
        params = self.bits,self.probe,self.stats,self.trace,self.bands,self.mutual,self.depth+1
        self.children = (Node(h+1,left,*params),Node(n-h+1,right,*params),L,R)

    def combine(self,g,bit):
        if self.children is None:
            self.divide()
        a,b,L,R = self.children
        a.request(bit)
        b.request(bit)
        # Boundary includes arcs leaving the source and entering the sink.
        # A terminal-to-terminal projection is automatically full.
        h = self.n//2
        P,Q = [0]*self.n,[0]*self.n
        x = [0]*len(g)
        A = B = 0
        for i,(u,v,c) in enumerate(g):
            if u<h<=v:
                p = c if u==0 else a.x[L[i]]
                q = c if v==self.n-1 else b.x[R[i]]
                z = min(p,q)
                x[i] = z
                P[u] += p-z
                Q[v] += q-z
                A += p
                B += q
            elif u<h and v<h:
                x[i] = a.x[L[i]]
            elif u>=h and v>=h:
                x[i] = b.x[R[i]]
        assert A==a.F+sum(c for u,v,c in g if u==0 and v>=h)
        assert B==b.F+sum(c for u,v,c in g if v==self.n-1 and u<h)
        return x,A,B,P,Q

    def request(self,target):
        assert target<=self.bit
        while self.bit>target:
            self.bit -= 1
            g = [(u,v,c>>self.bit) for u,v,c in self.g]
            x = [2*z for z in self.x]
            F = start = 2*self.F
            inc = sum(g[i][2]&1 for i in self.cut)
            first,extra = [],[]
            stop = self.probe if self.n>=4 else None
            F,cut = advance(self.n,g,x,F,first,stop,self.stats)
            mismatch = None
            if cut is None:
                pseudo,A,B,P,Q = self.combine(g,self.bit)
                mismatch = min(sum(P),sum(Q))
                self.stats['merges'] += 1
                x,F,extra = repair(self.n,g,pseudo,A,B,P,Q,x,F,advance,self.stats,self.bands,self.mutual)
                after = []
                F,cut = advance(self.n,g,x,F,after,0,self.stats)
                assert cut is not None and F<=min(A,B)
                assert sum(len(z) for _,_,z in extra)<=mismatch
            count = len(first)+sum(len(z) for _,_,z in extra)
            assert count<=F-start<=inc
            self.stats['requests'] += 1
            self.stats['base'] += (self.n+len(g))*(1+len(first))
            self.stats['max'] = max(self.stats['max'],count)
            if self.trace is not None:
                self.trace(self.depth,self.n,len(g),self.bit,start,inc,mismatch,first,extra,F)
            self.x,self.F,self.cut = x,F,cut


def solve(n,edges,s=0,t=None,*,order=None,probe=8,stats=None,trace=None,bands=True,mutual=True):
    if t is None:
        t = n-1
    assert 0<=s<n and 0<=t<n and s!=t and (probe is None or probe>=0)
    if stats is None:
        stats = Counter()
    for key in ("nodes","storage","phases","scan","active","merges","seeded",
                "predicted","filter","bands","pieces","kernel","max_piece",
                "requests","base","max","lengths"):
        stats.setdefault(key,0)
    if order is None:
        order = [v for v in range(n) if v!=s and v!=t]
    seq = [s,*order,t]
    assert len(seq)==n and sorted(seq)==list(range(n))
    idx = {v:i for i,v in enumerate(seq)}
    g,ids = [],[]
    for i,(u,v,c) in enumerate(edges):
        assert u in idx and v in idx and isinstance(c,int) and c>=0
        if c and u!=v and v!=s and u!=t:
            g.append((idx[u],idx[v],c))
            ids.append(i)
    bits = max((c.bit_length() for u,v,c in g),default=0)
    root = Node(n,g,bits,probe,stats,trace,bands,mutual)
    root.request(0)
    x = [0]*len(edges)
    for i,z in zip(ids,root.x):
        x[i] = z
    answer = verify_transport(n,edges,s,t,[a for z in x for a in (z,0)]+[root.F])
    assert answer is not None
    return answer
