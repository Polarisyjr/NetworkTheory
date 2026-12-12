"""Deterministic Euler-tour forest. AVL concatenation, component add and marked arcs."""


class Node:
    __slots__ = ('l','r','p','ht','size','v','edge','flags','any','val','lazy')

    def __init__(self,v,e=None,flags=0):
        self.v,self.edge = v,e
        self.flags = self.any = flags
        self.l = self.r = self.p = None
        self.ht = self.size = 1
        self.val = self.lazy = 0

    def add(self,d):
        self.val += d
        self.lazy += d

    def push(self):
        if self.lazy:
            if self.l:
                self.l.add(self.lazy)
            if self.r:
                self.r.add(self.lazy)
            self.lazy = 0

    def pull(self):
        self.size = 1+size(self.l)+size(self.r)
        self.ht = 1+max(height(self.l),height(self.r))
        self.any = self.flags
        if self.l:
            self.l.p = self
            self.any |= self.l.any
        if self.r:
            self.r.p = self
            self.any |= self.r.any

    def mark(self,flags):
        self.flags = flags
        x = self
        while x:
            x.pull()
            x = x.p

    def root(self):
        x = self
        while x.p:
            x = x.p
        return x

    def value(self):
        val = self.val
        x = self.p
        while x:
            val += x.lazy
            x = x.p
        return val

    def rank(self):
        x,r = self,size(self.l)
        while x.p:
            if x is x.p.r:
                r += size(x.p.l)+1
            x = x.p
        return r

    def at(self,i):
        x = self
        while x:
            k = size(x.l)
            if k==i:
                return x
            if i<k:
                x = x.l
            else:
                i -= k+1
                x = x.r
        raise IndexError(i)

    def witness(self,flag):
        x = self
        assert x.any&flag
        while not x.flags&flag:
            x = x.l if x.l and x.l.any&flag else x.r
        return x


def size(x):
    return x.size if x else 0


def height(x):
    return x.ht if x else 0


def detach(x):
    x.push()
    l,r = x.l,x.r
    x.l = x.r = x.p = None
    if l:
        l.p = None
    if r:
        r.p = None
    x.pull()
    return l,r


def attach(l,x,r):
    assert not x.lazy and x.p is None
    x.l,x.r = l,r
    x.pull()
    return x


def balance(l,x,r):
    if height(l)>height(r)+1:
        a,b = detach(l)
        if height(a)>=height(b):
            return attach(a,l,attach(b,x,r))
        c,d = detach(b)
        return attach(attach(a,l,c),b,attach(d,x,r))
    if height(r)>height(l)+1:
        a,b = detach(r)
        if height(b)>=height(a):
            return attach(attach(l,x,a),r,b)
        c,d = detach(a)
        return attach(attach(l,x,c),a,attach(d,r,b))
    return attach(l,x,r)


def join(l,x,r):
    if height(l)>height(r)+1:
        a,b = detach(l)
        return balance(a,l,join(b,x,r))
    if height(r)>height(l)+1:
        a,b = detach(r)
        return balance(join(l,x,a),r,b)
    return attach(l,x,r)


def split(x,i):
    if not x:
        assert i==0
        return None,None
    l,r = detach(x)
    if i<=size(l):
        a,b = split(l,i)
        return a,join(b,x,r)
    a,b = split(r,i-size(l)-1)
    return join(l,x,a),b


def concat(l,r):
    if not l or not r:
        return l or r
    a,b = split(r,1)
    a.push()
    return join(l,a,b)


def rotate(x):
    l,r = split(x.root(),x.rank())
    return concat(r,l)


class Tour:
    def __init__(self,n):
        self.node = [Node(i) for i in range(n)]
        self.edges = {}

    def connected(self,u,v):
        return self.node[u].root() is self.node[v].root()

    def link(self,e,u,v,flag=0):
        assert e is not None and e not in self.edges and not self.connected(u,v)
        a,b = Node(u,e,flag),Node(v,e)
        self.edges[e] = (a,b)
        p,q = rotate(self.node[u]),rotate(self.node[v])
        concat(join(p,a,q),b)

    def cut(self,e):
        a,b = self.edges.pop(e)
        r = rotate(a)
        _,r = split(r,1)
        _,r = split(r,b.rank())
        old,_ = split(r,1)
        assert old is b

    def crossing(self,u,v,color):
        # The Euler sequence between loop records is a walk; no monotonicity needed.
        r = self.node[u].root()
        assert r is self.node[v].root()
        i,j = sorted((self.node[u].rank(),self.node[v].rank()))
        a = color(r.at(i).v)
        assert a!=color(r.at(j).v)
        while j>i+1:
            k = (i+j)//2
            if color(r.at(k).v)==a:
                i = k
            else:
                j = k
        e = r.at(i).edge
        assert e is not None
        return e


class Connectivity:
    """HDT connectivity. Bit 1 marks tree edges, bit 2 non-tree incidences."""
    def __init__(self,n):
        self.f = [Tour(n) for _ in range(n.bit_length())]
        self.off = [[{} for _ in range(n)] for _ in self.f]
        self.ends,self.level = {},{}
        self.promoted = self.swaps = 0

    def incidence(self,e,i,insert):
        for x in self.ends[e]:
            d = self.off[i][x]
            old = bool(d)
            if insert:
                d[e] = None
            else:
                del d[e]
            if old!=bool(d):
                # Higher bits can hold transient representative labels.
                node = self.f[i].node[x]
                node.mark((node.flags & ~2) | (2 if d else 0))

    def insert(self,e,u,v):
        assert u!=v and e not in self.ends
        self.ends[e] = u,v
        self.level[e] = 0
        if self.f[0].connected(u,v):
            self.incidence(e,0,True)
        else:
            self.f[0].link(e,u,v,1)

    def delete(self,e):
        i = self.level.pop(e)
        if e not in self.f[0].edges:
            self.incidence(e,i,False)
            return self.ends.pop(e)
        a,b = self.ends.pop(e)
        for j in range(i+1):
            self.f[j].cut(e)
        for j in range(i,-1,-1):
            f = self.f[j]
            r = min((f.node[a].root(),f.node[b].root()),key=size)
            while r.any&1:
                arc = r.witness(1)
                k = arc.edge
                arc.mark(0)
                self.level[k] = j+1
                self.f[j+1].link(k,*self.ends[k],1)
                self.promoted += 1
            while r.any&2:
                v = r.witness(2).v
                # popitem avoids repeatedly walking past deleted dict entries.
                k,_ = self.off[j][v].popitem()
                self.off[j][v][k] = None
                self.incidence(k,j,False)
                u,w = self.ends[k]
                if not f.connected(u,w):
                    for l in range(j+1):
                        self.f[l].link(k,u,w,int(j==l))
                    self.swaps += 1
                    return a,b
                self.level[k] = j+1
                self.incidence(k,j+1,True)
                self.promoted += 1
        return a,b
