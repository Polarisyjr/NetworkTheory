"""Proof checker for adaptive tail choices. No future head is passed to predict."""
from collections import defaultdict,Counter
from curve_chrono import split


def radii(q):
    out = [0]
    while out[-1]<q-1:
        x = out[-1]
        out.append(min(2*x+1,x+2+x//2))
    return out


def near(edges,ids,start,radius,cutoff=None):
    adj = defaultdict(list)
    for i in ids:
        if cutoff is None or i<cutoff:
            u,v = edges[i]
            adj[u].append(v)
            adj[v].append(u)
    seen = {start}
    fringe = seen
    for _ in range(radius):
        fringe = {w for v in fringe for w in adj[v]}-seen
        seen.update(fringe)
        if not fringe:
            break
    return seen


def recent(edges,tail,D):
    return {tail}|{v for pair in edges[-D:] for v in pair}


def cells(index,vertices):
    keys = {index[v] for v in vertices}
    return {v for v,c in enumerate(index) if c in keys}


def forecast(edges,live,tail,L,R,C,F,large,small):
    """Expand only necessarily predicted origins. Rows are recomputed for clarity."""
    t = len(edges)
    B,D = C//F,C//(F*F)
    assert R<=2*L+1 and 2*(R-L-2)<=L and C==D*F*F
    b = t-t%B
    risky = cells(large,{edges[j][1] for j in range(b,t)})
    back = {}
    if R-L-2>=0:
        for j in live:
            if j>=b:
                x,y = edges[j]
                for v in near(edges,live,y,R-L-2,j):
                    assert v not in back,('two earlier heads',v,back.get(v),j)
                    back[v] = x
    read = recent(edges,tail,D)
    predicted = set(read)
    longest = 0
    for i in range(R):
        read = {back[v] for v in read if v in back}-predicted
        if not read:
            break
        longest = i+1
        predicted.update(read)
    assert len(predicted)<=(2*D+1)*(R+1)
    return risky,cells(small,predicted),longest


class Monitor:
    """Timestamped cuts, permanent marks, and pre-head predictions."""
    def __init__(self,n,q,F,reserve,J=1):
        self.n = n
        self.lengths = radii(q)
        self.windows = [max(1,reserve)*F**(2*j) for j in range(len(self.lengths))][::-1]
        self.F,self.reserve,self.J = F,reserve,J
        self.edges = []
        self.live = set()
        self.marked = set()
        self.parts = {}
        self.stats = Counter()
        self.pending = None

    def predict(self,x,snapshot):
        assert self.pending is None
        t = len(self.edges)
        self.live.intersection_update(snapshot)
        assert not snapshot or max(snapshot)<t
        # No future edge can restore a missing ID to the continuous set.
        for C in self.windows[:-1]:
            for size in (C,C//self.F):
                if t%size==0:
                    A = max(1,(self.n*self.J+size-1)//size)
                    cut,index = split(self.n,self.edges,self.live,A,self.reserve)
                    self.parts[size] = index
                    self.stats['cut'] += len(cut-self.marked)
                    self.marked.update(cut)
        usable = self.live-self.marked
        hits = [('direct',recent(self.edges,x,self.windows[0]))]
        for L,R,C in zip(self.lengths,self.lengths[1:],self.windows):
            risky,possible,depth = forecast(self.edges,usable,x,L,R,C,self.F,
                                             self.parts[C],self.parts[C//self.F])
            hits.extend([('coarse',risky),('chain',possible)])
            self.stats['longest'] = max(depth,self.stats['longest'])
        self.pending = x,hits
        return set().union(*(h for tag,h in hits))

    def reveal(self,y):
        x,hits = self.pending
        self.pending = None
        t = len(self.edges)
        tags = [tag for tag,s in hits if y in s]
        if tags:
            self.marked.add(t)
            self.stats[tags[0]] += 1
        else:
            for L,C in zip(self.lengths,self.windows):
                seen = near(self.edges,self.live-self.marked,y,L)
                assert seen.isdisjoint(recent(self.edges,x,C))
        self.edges.append((x,y))
        self.live.add(t)
        return bool(tags)
