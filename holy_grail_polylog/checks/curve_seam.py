"""Pack simple cycles visible in one or two intervals of reduced walk records."""
from collections import defaultdict
from random import Random


def reverse(path):
    return tuple(-e for e in reversed(path))


class Arms:
    """Signed physical IDs start at 1. Keys are never endpoint pairs alone."""
    def __init__(self,edges,limit):
        self.edges = edges
        self.limit = limit
        self.by_pair = defaultdict(set)
        self.loops = set()

    def ends(self,e):
        x,y = self.edges[abs(e)-1]
        return (x,y) if e>0 else (y,x)

    def add(self,path):
        if not path:
            return
        x = y = self.ends(path[0])[0]
        if len(path)==1 and x==self.ends(path[0])[1]:
            self.loops.add(abs(path[0]))
            return
        seen = {x}
        for e in path:
            u,v = self.ends(e)
            if u!=y:
                raise ValueError('discontinuous seam')
            y = v
            if y in seen:
                return
            seen.add(y)
        if len(path)<self.limit:
            self.by_pair[min(x,y),max(x,y)].add(path if x<y else reverse(path))

    def seam(self,left,right):
        # New intervals meet both sides. The children supply the others.
        for i in range(1,min(len(left),self.limit-2)+1):
            for j in range(1,min(len(right),self.limit-1-i)+1):
                self.add(left[-i:]+right[:j])

    def split_cycle(self,p,q):
        # p and q are different oriented simple paths on the same endpoints.
        k = 0
        while p[k]==q[k]:
            k += 1
        at = {self.ends(e)[1]:j+1 for j,e in enumerate(p[k:],k)}
        for i,e in enumerate(q[k:],k):
            y = self.ends(e)[1]
            if y in at:
                return p[k:at[y]]+reverse(q[k:i+1])
        raise AssertionError('different endpoints')

    def pack(self,vertex=False,blocked=()):
        used = set(blocked)
        out = []

        def ids(path):
            if vertex:
                return {v for e in path for v in self.ends(e)}
            return {abs(e) for e in path}

        def collect(c):
            assert 1<=len(c)<=self.limit
            assert len({abs(e) for e in c})==len(c)
            assert len({self.ends(e)[0] for e in c})==len(c)
            assert all(self.ends(c[i-1])[1]==self.ends(e)[0] for i,e in enumerate(c))
            assert used.isdisjoint(ids(c))
            out.append(c)
            used.update(ids(c))

        for e in sorted(self.loops):
            if used.isdisjoint(ids((e,))):
                collect((e,))
        for bucket in self.by_pair.values():
            # Keep the shortest available path. After a conflict the extracted
            # cycle contains an edge of each path, so neither is available.
            held = None
            for p in sorted(bucket,key=lambda z:(len(z),z)):
                if not used.isdisjoint(ids(p)):
                    continue
                if held is None:
                    held = p
                elif len(p)+len(held)<=self.limit:
                    collect(self.split_cycle(held,p))
                    held = None
                else:
                    break
        return out


class Reduced:
    """Persistent ropes. Negative node handles reverse the walk, 0 is empty."""
    def __init__(self,edges,limit,seed=0):
        self.arms = Arms(edges,limit)
        self.limit = limit
        self.p = (1<<127)-1
        self.x = Random(seed).randrange(1,self.p)
        self.size = [0]
        self.parts = [None]
        self.forward = [0]
        self.backward = [0]
        self.atom = {}
        self.removed = 0
        self.tests = 0

    def leaf(self,e):
        if not e:
            return 0
        if abs(e) not in self.atom:
            a = abs(e)
            self.arms.add((a,))
            self.atom[a] = len(self.parts)
            self.parts.append(a)
            self.size.append(1)
            self.forward.append(2*a)
            self.backward.append(2*a+1)
        return self.atom[abs(e)]*(1 if e>0 else -1)

    def length(self,b):
        return self.size[abs(b)]

    def digest(self,b):
        return self.forward[b] if b>=0 else self.backward[-b]

    def children(self,b):
        a,c = self.parts[abs(b)]
        return (a,c) if b>0 else (-c,-a)

    def raw(self,a,b):
        if not a or not b:
            return a or b
        self.parts.append((a,b))
        self.size.append(self.length(a)+self.length(b))
        self.forward.append((self.digest(a)*pow(self.x,self.length(b),self.p)
                             +self.digest(b))%self.p)
        self.backward.append((self.digest(-b)*pow(self.x,self.length(a),self.p)
                              +self.digest(-a))%self.p)
        return len(self.parts)-1

    def prefix(self,b,k):
        if not k:
            return 0
        if k==self.length(b):
            return b
        a,c = self.children(b)
        d = self.length(a)
        if k<=d:
            return self.prefix(a,k)
        return self.raw(a,self.prefix(c,k-d))

    def fingerprint(self,b,k):
        if k==self.length(b):
            return self.digest(b)
        a,c = self.children(b)
        d = self.length(a)
        if k<=d:
            return self.fingerprint(a,k)
        return (self.digest(a)*pow(self.x,k-d,self.p)+self.fingerprint(c,k-d))%self.p

    def first(self,b,k):
        out = []
        todo = [b] if b else []
        while todo and len(out)<k:
            z = todo.pop()
            if self.length(z)==1:
                out.append(self.parts[abs(z)]*(1 if z>0 else -1))
            else:
                a,c = self.children(z)
                todo.extend((c,a))
        return tuple(out)

    def join(self,a,b):
        if not a or not b:
            return a or b
        x,y = self.length(a),self.length(b)
        lo,hi = 0,min(x,y)
        while lo<hi:
            mid = (lo+hi+1)//2
            self.tests += 1
            if self.fingerprint(-a,mid)==self.fingerprint(b,mid):
                lo = mid
            else:
                hi = mid-1
        self.removed += 2*lo
        a,b = self.prefix(a,x-lo),-self.prefix(-b,y-lo)
        if a and b:
            self.arms.seam(reverse(self.first(-a,self.limit)),self.first(b,self.limit))
        return self.raw(a,b)

    def chain(self,path):
        row = list(path)
        while len(row)>1:
            row = [self.join(row[i],row[i+1]) if i+1<len(row) else row[i]
                   for i in range(0,len(row),2)]
        return row[0] if row else 0


def fold_records(t,label,mate,limit,paths=(),reserved=(),seed=0):
    # Use oriented IDs of actual cross-box matches, not the copied slot IDs.
    edges = []
    port = {}
    for u,v in enumerate(mate):
        if u<v and label[u]!=label[v]:
            edges.append((label[u],label[v]))
            port[u],port[v] = len(edges),-len(edges)
    obj = Reduced(edges,limit,seed)
    gates = []
    for i,pair in enumerate(t.parts):
        if pair is None:
            key = t.keys[i]
            gates.append(obj.leaf(0 if key is None else port[key]))
        else:
            a,b = pair
            gates.append(obj.join(gates[a],-gates[b]))
    roots = [obj.chain(s*gates[b] for b,s in path) for path in paths]
    for k in reserved:
        obj.leaf(port[k])
    return obj,gates,roots,port


def unpack(mate,port,cycles):
    inv = {a:u for u,a in port.items()}
    out = []
    for cycle in cycles:
        c = []
        for j,e in enumerate(cycle):
            a = mate[inv[cycle[j-1]]]
            b = inv[e]
            assert a!=b
            step = 1 if a<b else -1
            c.extend(range(a,b+step,step))
        out.append(c)
    return out


class Windows:
    """Only first/last distinct physical IDs are needed, regardless of repetitions."""
    def __init__(self,edges,width):
        assert width>=1
        self.edges = edges
        self.width = width
        self.boundary = {0:()}
        self.bags = {}

    def leaf(self,e,key):
        assert key>0 and key not in self.boundary
        word = (abs(e),) if e else ()
        self.boundary[key] = self.boundary[-key] = word
        if word:
            self.bags[word] = None

    def join(self,a,b,key):
        assert key>0 and key not in self.boundary
        for left,right,z in ((a,b,key),(-b,-a,-key)):
            order = dict.fromkeys(self.boundary[left]+self.boundary[right])
            self.boundary[z] = tuple(order)[:self.width]
        bag = tuple(sorted(set(self.boundary[-a]+self.boundary[b])))
        if bag:
            self.bags[bag] = None

    def pack(self,vertex=False):
        # Clear local cycles first. Store unique paths in each remaining forest.
        arms = Arms(self.edges,2*self.width)
        used = set()
        out = []

        def clear(e):
            return (used.isdisjoint(self.edges[e-1]) if vertex else e not in used)

        for bag in self.bags:
            while True:
                adj = defaultdict(list)
                parent = {}
                for e in bag:
                    if not clear(e):
                        continue
                    x,y = self.edges[e-1]
                    u,v = x,y
                    while u in parent:
                        u = parent[u]
                    while v in parent:
                        v = parent[v]
                    if u==v:
                        path = next(p for z,p in forest_rows(adj,x) if z==y)
                        c = path+(-e,)
                        assert len(c)<=2*self.width
                        out.append(c)
                        for t in c:
                            if vertex:
                                used.update(arms.ends(t))
                            else:
                                used.add(abs(t))
                        break
                    parent[u] = v
                    adj[x].append((y,e))
                    adj[y].append((x,-e))
                else:
                    for x in adj:
                        for y,p in forest_rows(adj,x):
                            if x<y:
                                arms.add(p)
                    break
        return out+arms.pack(vertex,used)


def forest_rows(adj,x):
    stack = [(x,None,())]
    while stack:
        u,prev,p = stack.pop()
        yield u,p
        for y,e in adj.get(u,()):
            if y!=prev:
                stack.append((y,u,p+(e,)))


def independent(n,pairs,rng,width,D,replicas,warm):
    """Independent input to disjoint original cycles, retaining original edge IDs."""
    from curve_circle_walk import long_path
    from curve_fold import circle
    if len(pairs)<48*n or 2*(n//8)<2*D:
        return [],{}
    verts,path = long_path(n,pairs,32*n)
    pos = {x:i for i,x in enumerate(verts)}
    matched = {}
    for e in range(32*n,48*n):
        x,y = pairs[e]
        if x==y or x not in pos or y not in pos or x in matched or y in matched:
            continue
        matched[x] = y,e,1
        matched[y] = x,e,-1
        if len(matched)==2*(n//8):
            break
    else:
        return [],{}
    ports = [v for v in verts if v in matched]
    rank = {v:i for i,v in enumerate(ports)}
    mate = [rank[matched[v][0]] for v in ports]
    t,label,reserved = circle(mate,D,replicas,warm,rng)
    if t is None:
        return [],{}
    paths = [t.route(label[mate[x]],label[x],rng) for x in reserved]
    o,gates,roots,port = fold_records(t,label,mate,2*width,paths,reserved,
                                      rng.getrandbits(128))
    w = Windows(o.arms.edges,width)
    for i in range(1,len(o.parts)):
        p = o.parts[i]
        if type(p) is int:
            w.leaf(p,i)
        else:
            w.join(*p,i)
    bag_cycles = w.pack(True)
    arm_cycles = o.arms.pack(True)
    chosen = max((bag_cycles,arm_cycles),key=lambda cs:sum(map(len,cs)))
    tours = unpack(mate,port,chosen)
    out = []
    for c in tours:
        trail = []
        for i,v in enumerate(c):
            u = c[i-1]
            if label[u]!=label[v]:
                y,e,s = matched[ports[u]]
                assert y==ports[v]
                trail.append((e,s))
            else:
                assert abs(u-v)==1
                x,y = pos[ports[u]],pos[ports[v]]
                if x<y:
                    trail.extend(path[x:y])
                else:
                    trail.extend((j,-s) for j,s in reversed(path[y:x]))
        out.append(trail)
    return out,dict(boxes=t.n,queries=len(roots),gates=len(gates),
                    bags=len(w.bags),bag_cycles=len(bag_cycles),arm_cycles=len(arm_cycles))


def separator_paths(n,edges,forest,limit):
    """Store only paths of length <= limit to centroids of containing components."""
    adj = [[] for _ in range(n)]
    for e in forest:
        x,y = edges[e-1]
        adj[x].append((y,e))
        adj[y].append((x,e))
    removed = set()
    extra = [set() for _ in range(n)]

    def decompose(root):
        order = [root]
        prev = {root:0}
        for x in order:
            for y,e in adj[x]:
                if y in removed or e==prev[x]:
                    continue
                if y in prev:
                    raise ValueError('not a forest')
                order.append(y)
                prev[y] = e
        size = {}
        for x in reversed(order):
            subs = [size[y] for y,e in adj[x] if y not in removed and e!=prev[x]]
            size[x] = 1+sum(subs)
            if 2*max(subs+[len(order)-size[x]])<=len(order):
                center = x
        q = [(center,())]
        for x,p in q:
            extra[x].update(p)
            if len(p)<limit:
                for y,e in adj[x]:
                    if y not in removed and (not p or p[-1]!=e):
                        q.append((y,p+(e,)))
        removed.add(center)
        for y,e in adj[center]:
            if y not in removed:
                decompose(y)

    for x in range(n):
        if x not in removed:
            decompose(x)
    return extra


def shortest(adj,x,limit,skip=0):
    paths = {x:()}
    q = [x]
    for u in q:
        p = paths[u]
        if len(p)<limit:
            for v,e in adj.get(u,()):
                if v not in paths and abs(e)!=skip:
                    paths[v] = p+(e,)
                    q.append(v)
    return paths


def forest_pack(n,edges,forest,bags,limit,vertex=False):
    """Cover all short cycles with at most two consecutive runs of chord bags."""
    assert limit>=1
    forest = set(forest)
    extra = separator_paths(n,edges,forest,limit)
    arms = Arms(edges,2*limit)
    out,used = [],set()

    def ids(e):
        return set(arms.ends(e)) if vertex else {abs(e)}

    for bag in bags:
        keys = set(bag)-forest
        pool = set(keys)
        for e in keys:
            for x in arms.ends(e):
                pool.update(extra[x])
        while True:
            live = [e for e in sorted(pool) if ids(e).isdisjoint(used)]
            adj = defaultdict(list)
            for e in live:
                x,y = arms.ends(e)
                adj[x].append((y,e))
                adj[y].append((x,-e))
            for e in live:
                if e not in keys:
                    continue
                x,y = arms.ends(e)
                back = shortest(adj,y,2*limit-1,e)
                if x in back:
                    c = (e,)+back[x]
                    out.append(c)
                    for a in c:
                        used.update(ids(a))
                    break
            else:
                for x in adj:
                    for y,p in shortest(adj,x,limit).items():
                        if x<y:
                            arms.add(p)
                break
    return out+arms.pack(vertex,used)
