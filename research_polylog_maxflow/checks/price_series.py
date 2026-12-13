"""Two-terminal reduction of a bounded profit problem, including reverse arcs.
Persistent AVL sequences hold marginal costs with integer multiplicities.
"""
from collections import defaultdict, deque
from typing import NamedTuple


class Node(NamedTuple):
    left: object
    price: int
    weight: int
    right: object
    height: int
    count: int
    mass: int
    lazy: int


def height(t):
    return t.height if t else 0


def count(t):
    return t.count if t else 0


def mass(t):
    return t.mass if t else 0


def node(l,p,w,r):
    return Node(l,p,w,r,1+max(height(l),height(r)),1+count(l)+count(r),
                w+mass(l)+mass(r),0)


def plus(t,d):
    return t._replace(price=t.price+d,lazy=t.lazy+d) if d and t else t


def parts(t):
    return plus(t.left,t.lazy),t.price,t.weight,plus(t.right,t.lazy)


def balance(l,p,w,r):
    if height(l)>height(r)+1:
        a,b,c,d = parts(l)
        if height(a)>=height(d):
            return node(a,b,c,node(d,p,w,r))
        e,f,g,h = parts(d)
        return node(node(a,b,c,e),f,g,node(h,p,w,r))
    if height(r)>height(l)+1:
        a,b,c,d = parts(r)
        if height(d)>=height(a):
            return node(node(l,p,w,a),b,c,d)
        e,f,g,h = parts(a)
        return node(node(l,p,w,e),f,g,node(h,b,c,d))
    return node(l,p,w,r)


def join(l,p,w,r):
    if height(l)>height(r)+1:
        a,b,c,d = parts(l)
        return balance(a,b,c,join(d,p,w,r))
    if height(r)>height(l)+1:
        a,b,c,d = parts(r)
        return balance(join(l,p,w,a),b,c,d)
    return node(l,p,w,r)


def pop_min(t):
    l,p,w,r = parts(t)
    if not l:
        return p,w,r
    a,b,c = pop_min(l)
    return a,b,balance(c,p,w,r)


def split(t,k):
    """First k units and the rest, splitting a run if necessary."""
    if not k:
        return None,t
    if k>=mass(t):
        return t,None
    l,p,w,r = parts(t)
    i = k-mass(l)
    if i<0:
        a,b = split(l,k)
        return a,join(b,p,w,r)
    if i>w:
        a,b = split(r,i-w)
        return join(l,p,w,a),b
    return (join(l,p,i,None) if i else l,
            join(None,p,w-i,r) if i<w else r)


def add_run(t,q,z):
    if not t:
        return node(None,q,z,None)
    l,p,w,r = parts(t)
    if p==q:
        return node(l,p,w+z,r)
    if p>q:
        return balance(add_run(l,q,z),p,w,r)
    return balance(l,p,w,add_run(r,q,z))


def runs(t):
    if t:
        l,p,w,r = parts(t)
        yield from runs(l)
        yield p,w
        yield from runs(r)


def combine(a,b,series):
    if count(a)>count(b):
        a,b = b,a
    if not series:
        for p,w in runs(a):
            b = add_run(b,p,w)
        return b
    # Equal ranks add. Successive nonempty runs of a have strictly
    # increasing prices, so boundaries of shifted pieces need no coalescing.
    result = None
    for p,w in runs(a):
        if not b:
            break
        head,b = split(b,w)
        result = join(result,*pop_min(plus(head,p)))
    return result


def rank(t,price):
    """Minimum and maximum flow at the given nonnegative price gap."""
    low = 0
    while t:
        l,p,w,r = parts(t)
        if price<p:
            t = l
        elif price>p:
            low += mass(l)+w
            t = r
        else:
            low += mass(l)
            return low,low+w
    return low,low


def at(t,i,limit):
    if i<=0:
        return 0
    if i>mass(t):
        return limit
    while t:
        l,p,w,r = parts(t)
        if i<=mass(l):
            t = l
        elif i<=mass(l)+w:
            return p
        else:
            i -= mass(l)+w
            t = r
    raise AssertionError


def elimination(S,T,edges):
    """Keep S and T. Suppress degree at most two in the simple support."""
    adj = defaultdict(set)
    for u,v,_,_ in edges:
        adj[u].add(v)
        adj[v].add(u)
    pending = deque(v for v in adj if v!=S and v!=T and len(adj[v])<=2)
    order = []
    while pending:
        v = pending.popleft()
        if v not in adj:
            continue
        nbr = sorted(adj.pop(v))
        order.append((v,nbr))
        if len(nbr)==2:
            a,b = nbr
            adj[a].add(b)
            adj[b].add(a)
        for a in nbr:
            adj[a].remove(v)
            if a!=S and a!=T and len(adj[a])<=2:
                pending.append(a)
    if any(v!=S and v!=T for v in adj):
        return None
    return order


def series_block(S,T,edges,R,order):
    # One curve per direction. The two directions are never used together.
    costs = {}
    original = defaultdict(list)
    for i,(u,v,c,w) in enumerate(edges):
        original[u,v].append(i)
        costs[u,v] = add_run(costs.get((u,v)),w,c)

    history = []
    for v,nbr in order:
        info = {}
        if len(nbr)==2:
            for a,b in (nbr,nbr[::-1]):
                left,right = costs.get((a,v)),costs.get((v,b))
                direct = costs.get((a,b))
                via = combine(left,right,True)
                info[a,b] = left,right,direct,via
                costs[a,b] = combine(direct,via,False)
        history.append((v,nbr,info))

    y = {S:R,T:0}
    sent = defaultdict(int)
    sent[S,T] = rank(costs.get((S,T)),R)[0]
    for v,nbr,info in reversed(history):
        if len(nbr)<2:
            y[v] = y[nbr[0]] if nbr else 0
            continue
        a,b = nbr
        if y[a]<y[b] or (y[a]==y[b] and sent[b,a]):
            a,b = b,a
        P = y[a]-y[b]
        left,right,direct,via = info[a,b]
        total = sent[a,b]
        l,h = rank(via,P)
        u,w = rank(direct,P)
        f = max(l,total-w)
        assert l<=f<=h and u<=total-f<=w
        sent[a,b] = total-f
        sent[a,v] = sent[v,b] = f
        first = max(at(left,f,R),P-at(right,f+1,R))
        second = P-first
        assert 0<=first<=P and first<=at(left,f+1,R)
        assert at(right,f,R)<=second<=at(right,f+1,R)
        y[v] = y[a]-first

    flow = [0]*len(edges)
    for pair,indices in original.items():
        amount = sent[pair]
        for i in sorted(indices,key=lambda j:edges[j][3]):
            flow[i] = min(amount,edges[i][2])
            amount -= flow[i]
        assert amount==0
    return y,flow
