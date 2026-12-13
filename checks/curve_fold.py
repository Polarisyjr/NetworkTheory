"""Implicit routing by permuting incoming slots inside a random partition."""
from collections import Counter,defaultdict


def plan(a):
    # Parent groups have 2**remaining vertices. A final split keeps every child.
    remaining = a
    bits = []
    while remaining:
        i = len(bits)
        fan = 1+i//2
        if remaining<=fan+1:
            bits.append(remaining)
            break
        bits.append(fan)
        remaining -= fan+1
    return bits


def partition(groups,r,final,rng):
    bins,children = {},[]
    for group in groups:
        assert len(group)%(r if final else 2*r)==0
        order = list(group)
        rng.shuffle(order)
        size = len(order)//(r if final else 2*r)
        for j in range(r):
            child = order[j*size:(j+1)*size]
            children.append(child)
            for x in child:
                bins[x] = j
    return bins,children


class Table:
    def __init__(self,n):
        self.n = n
        self.start = []
        self.end = []
        self.parts = []  # (left, right) means left followed by reverse(right)
        self.keys = []   # base arc ID or None (a stay)
        self.levels = []
        self.moves = []
        self.stats = []

    def arc(self,x,y,key=None,parts=None):
        i = len(self.parts)
        self.parts.append(parts)
        self.start.append(x)
        self.end.append(y)
        self.keys.append(key)
        return i

    def square(self,current,bins,copies,rng):
        buckets = defaultdict(list)
        for x in bins:
            for a in current[x]:
                buckets[bins[x],self.end[a]].append(a)
        nxt = {x:[] for x in bins}
        for slot in buckets.values():
            order = list(slot)
            for _ in range(copies):
                rng.shuffle(order)
                for a,b in zip(slot,order):
                    x,y = self.start[a],self.start[b]
                    nxt[x].append(self.arc(x,y,parts=(a,b)))
        return nxt

    def build(self,rows,bits,warm,rng):
        current = {x:[self.arc(x,y,key) for y,key in row] for x,row in enumerate(rows)}
        for _ in range(warm):
            current = self.square(current,dict.fromkeys(current,0),1,rng)
        groups = [list(current)]
        for i,b in enumerate(bits):
            final = i+1==len(bits)
            r = 1<<b
            bins,children = partition(groups,r,final,rng)
            choices = {x:[[] for _ in range(r)] for x in current}
            for x,row in current.items():
                for a in row:
                    v = self.end[a]
                    if v in bins:
                        choices[x][bins[v]].append(a)
            lo = min(len(row) for bank in choices.values() for row in bank)
            if not lo:
                return False
            self.levels.append(current)
            self.moves.append(choices)
            self.stats.append((len(current),len(next(iter(current.values()))),r,lo))
            if not final:
                current = self.square(current,bins,2,rng)
            groups = children
        assert all(len(group)==1 for group in groups)
        return True

    def route(self,x,y,rng):
        left,right = [],[]
        for choices in self.moves:
            j = rng.randrange(len(choices[x]))
            a = rng.choice(choices[x][j])
            b = rng.choice(choices[y][j])
            left.append((a,1))
            right.append((b,-1))
            x,y = self.end[a],self.end[b]
        assert x==y
        return left+right[::-1]

    def expand(self,path):
        stack = list(reversed(path))
        while stack:
            a,s = stack.pop()
            if self.parts[a] is None:
                if self.keys[a] is not None:
                    yield self.keys[a],s
            else:
                x,y = self.parts[a]
                if s<0:
                    x,y = y,x
                stack.extend(((y,-1),(x,1)))

    def loads(self,paths):
        unsigned = [0]*len(self.parts)
        signed = [0]*len(self.parts)
        for path,weight in paths:
            for a,s in path:
                unsigned[a] += abs(weight)
                signed[a] += weight*s
        volume,flow = Counter(),Counter()
        for a in reversed(range(len(self.parts))):
            if self.parts[a] is None:
                if self.keys[a] is not None and unsigned[a]:
                    volume[self.keys[a]] += unsigned[a]
                    flow[self.keys[a]] += signed[a]
            else:
                x,y = self.parts[a]
                unsigned[x] += unsigned[a]
                unsigned[y] += unsigned[a]
                signed[x] += signed[a]
                signed[y] -= signed[a]
        return dict(volume),dict(flow)


def make(rows,warm,rng):
    n = len(rows)
    assert n>=2 and n&(n-1)==0
    d = len(rows[0])
    assert all(len(row)==d for row in rows)
    deg = Counter(y for row in rows for y,key in row)
    assert all(deg[x]==d for x in range(n))
    obj = Table(n)
    if obj.build(rows,plan(n.bit_length()-1),warm,rng):
        return obj
    return None


def circle(mate,D,replicas,warm,rng):
    # Match IDs are oriented physical ports. The reverse direction uses mate[x].
    n = len(mate)
    B = 1<<((n//D).bit_length()-1)
    label = [x*B//n for x in range(n)]
    reserve,adj = {},[[] for _ in range(B)]
    for x,y in enumerate(mate):
        if x>y:
            continue
        u,v = label[x],label[y]
        if u==v:
            continue
        if u not in reserve and v not in reserve:
            reserve[u] = x
            reserve[v] = y
        else:
            adj[u].append((v,x))
            adj[v].append((u,y))
    rows = [(row+[(i,None)]*(8*D-len(row)))*replicas for i,row in enumerate(adj)]
    return make(rows,warm,rng),label,[x for x in reserve.values() if x<mate[x]]


def simple(mate,table,label,reserved,path):
    # Loop erase the return on boxes. Every retained box uses two different ports.
    route = [reserved]
    start = label[mate[reserved]]
    at,stack = {start:0},[start]
    for x,s in table.expand(path):
        x = x if s>0 else mate[x]
        assert label[x]==stack[-1]
        y = label[mate[x]]
        if y in at:
            del route[at[y]+1:]
            while stack[-1]!=y:
                del at[stack.pop()]
        else:
            at[y] = len(stack)
            stack.append(y)
            route.append(x)
    assert stack[-1]==label[reserved]
    vertices = []
    for i,x in enumerate(route):
        a = mate[route[i-1]]
        assert a!=x and label[x]==label[a]
        step = 1 if a<x else -1
        vertices.extend(range(a,x+step,step))
    return vertices


def sample_cycles(mate,table,label,reserved,rng,amount):
    """Only expand a uniform subset of the compressed return paths."""
    paths = [(x,table.route(label[mate[x]],label[x],rng)) for x in reserved]
    vol,_ = table.loads((p,1) for x,p in paths)
    cap = Counter()
    for port,val in vol.items():
        cap[label[port]] += val
        cap[label[mate[port]]] += val
    for x in reserved:
        cap[label[x]] += 1
        cap[label[mate[x]]] += 1
    pool = []
    inc = Counter()
    for x,path in rng.sample(paths,min(amount,len(paths))):
        v = simple(mate,table,label,x,path)
        used = {label[z] for z in v}
        for j in used:
            inc[j] += 1
        pool.append((used,v))
    pack = []
    used = set()
    for boxes,v in pool:
        if used.isdisjoint(boxes):
            used.update(boxes)
            pack.append(v)
    assert all(inc[j]<=cap[j] for j in inc)
    return pack,pool,max(cap.values(),default=0),max(inc.values(),default=0)
