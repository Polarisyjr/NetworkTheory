"""An ordered dynamic parent forest. Substrings cache unmatched closes
as immutable paths in a shared circuit. A None arc has zero length.
"""


def cat(net, left, right):
    if left is None:
        return right
    if right is None:
        return left
    a,b = left[1],right[1]
    gate = b if a is None else a if b is None else net.gate('sum',a,b)
    return left[0]+right[0],gate,left,right


def drop(net, seq, k):
    if not seq or seq[0] <= k:
        return None
    if k==0:
        return seq
    _,_,a,b = seq
    return cat(net,drop(net,a,k),b) if k<a[0] else drop(net,b,k-a[0])


def combine(net, a, b):
    # unmatched closes followed by unmatched opens
    x,i = a
    y,j = b
    return cat(net,x,drop(net,y,i)),j+max(0,i-(y[0] if y else 0))


class Token:
    def __init__(self,summary):
        self.size = self.height = 1
        self.up = None
        self.summary = summary


class Branch:
    def __init__(self,net,l,r):
        self.l,self.r = l,r
        self.size = l.size+r.size
        self.height = 1+max(l.height,r.height)
        self.summary = combine(net,l.summary,r.summary)
        self.up = None
        l.up = r.up = self
        assert abs(l.height-r.height)<=1


def balance(net,a,b):
    if a.height>b.height+1:
        if a.l.height>=a.r.height:
            return Branch(net,a.l,Branch(net,a.r,b))
        return Branch(net,Branch(net,a.l,a.r.l),Branch(net,a.r.r,b))
    if b.height>a.height+1:
        if b.r.height>=b.l.height:
            return Branch(net,Branch(net,a,b.l),b.r)
        return Branch(net,Branch(net,a,b.l.l),Branch(net,b.l.r,b.r))
    return Branch(net,a,b)


def join(net,a,b):
    if not a or not b:
        root = a or b
        if root:
            root.up = None
        return root
    if a.height>b.height+1:
        return balance(net,a.l,join(net,a.r,b))
    if b.height>a.height+1:
        return balance(net,join(net,a,b.l),b.r)
    return Branch(net,a,b)


def split(net,t,k):
    t.up = None
    if k==0:
        return None,t
    if k==t.size:
        return t,None
    if k<=t.l.size:
        a,b = split(net,t.l,k)
        return a,join(net,b,t.r)
    a,b = split(net,t.r,k-t.l.size)
    return join(net,t.l,a),b


def rank(t):
    k = 0
    while t.up:
        if t is t.up.r:
            k += t.up.l.size
        t = t.up
    return t,k


class Forest:
    def __init__(self,net,n):
        self.net = net
        self.begin = [Token((None,1)) for _ in range(n)]
        self.end = [Token(((1,None),0)) for _ in range(n)]
        for l,r in zip(self.begin,self.end):
            Branch(net,l,r)

    def move(self,x,parent,gate):
        # The new parent must be outside x's subtree.
        net = self.net
        t,l = rank(self.begin[x])
        _,r = rank(self.end[x])
        a,c = split(net,t,r+1)
        a,sub = split(net,a,l)
        join(net,a,c)
        t = self.end[x]
        t.summary = (1,gate),0
        while t.up:
            t = t.up
            t.summary = combine(net,t.l.summary,t.r.summary)
        assert t is sub
        if parent is not None:
            dest,k = rank(self.end[parent])
            assert dest is not sub
            a,c = split(net,dest,k)
            join(net,join(net,a,sub),c)

    def path(self,x):
        t = self.end[x]
        suffix = t.summary
        while t.up:
            if t is t.up.l:
                suffix = combine(self.net,suffix,t.up.r.summary)
            t = t.up
        return suffix[0][1]
