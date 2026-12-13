"""All anchors at once via signed Hessian products of a scalar path circuit."""
from collections import defaultdict
from curve_block_stream import directed


class Circuit:
    def __init__(self,graph):
        self.source = [e for d,ids,dest in graph for e in ids]
        self.k = len(graph)
        self.idx = {e:i for i,e in enumerate(self.source)}
        self.rows = [[self.idx[e] for e in ids] for d,ids,dest in graph]
        self.anchor = len(self.rows[0])
        self.gates = []
        self.output = None

    def gate(self,mul,x,y):
        if x is None or y is None:
            if mul:
                return None
            return y if x is None else x
        self.gates.append((mul,x,y))
        return len(self.source)+len(self.gates)-1

    def add(self,x):
        self.output = self.gate(False,self.output,x)

    def apply(self,z,v):
        """Return scalar and H(z)v, with exact signed integer arithmetic."""
        size = len(self.source)
        assert len(z)==len(v)==size
        if self.output is None:
            return 0,[0]*size
        val,der = list(z),list(v)
        for mul,i,j in self.gates:
            val.append(val[i]*val[j] if mul else val[i]+val[j])
            der.append(der[i]*val[j]+val[i]*der[j] if mul else der[i]+der[j])
        adj = [0]*len(val)
        dot = [0]*len(val)
        adj[self.output] = 1
        for h in range(len(val)-1,size-1,-1):
            if not (dot[h] or adj[h]):
                continue
            mul,i,j = self.gates[h-size]
            if mul:
                adj[i] += adj[h]*val[j]
                adj[j] += adj[h]*val[i]
                dot[i] += dot[h]*val[j]+adj[h]*der[j]
                dot[j] += dot[h]*val[i]+adj[h]*der[i]
            else:
                adj[i] += adj[h]
                adj[j] += adj[h]
                dot[i] += dot[h]
                dot[j] += dot[h]
        return val[self.output],dot[:size]


def half(graph,order,F,reverse):
    """Aggregate all half-path polynomials with a given pair of endpoints."""
    terms = None
    for layer in order:
        d,ids,dest = graph[layer]
        edges = defaultdict(list)
        for j,y in enumerate(dest):
            x = j//d
            if reverse:
                x,y = y,x
            edges[x].append((y,F.idx[ids[j]]))
        following = {}
        if terms is None:
            for x,group in edges.items():
                for y,e in group:
                    following[x,y] = F.gate(False,following.get((x,y)),e)
        else:
            for (s,x),g in terms.items():
                for y,e in edges.get(x,()):
                    following[s,y] = F.gate(False,following.get((s,y)),F.gate(True,g,e))
        terms = following
    return terms


def meet(graph,shifts=(0,)):
    """Trace plus optional open paths with cyclically shifted endpoints."""
    F = Circuit(graph)
    n = len(graph[0][1])//2
    h = F.k//2
    left = half(graph,range(h),F,False)
    right = half(graph,range(F.k-1,h-1,-1),F,True)
    for (s,x),g in left.items():
        for shift in shifts:
            other = right.get(((s+shift)%n,x))
            if other is not None:
                F.add(F.gate(True,g,other))
    return F


def compressed(graph,labels):
    """One forward pass per distinct label. No start or path lists."""
    F = Circuit(graph)
    for c in sorted(set(labels)):
        row = None
        for t,(d,ids,dest) in enumerate(graph):
            nxt = [None]*len(labels)
            for j,y in enumerate(dest):
                x = j//d
                if row is None:
                    g = F.idx[ids[j]] if labels[x]==c else None
                else:
                    g = F.gate(True,row[x],F.idx[ids[j]])
                nxt[y] = F.gate(False,nxt[y],g)
            row = nxt
        for x,g in enumerate(row):
            if labels[x]==c:
                F.add(g)
    return F


def code(i,bits,width):
    # Little-endian signed digits. First digit 1, then one +/-1 per bit.
    out = 1
    for j in range(bits):
        out += (1 if (i>>j)&1 else -1)<<(width*(j+1))
    return out


def unpack(x,width):
    half = 1<<(width-1)
    digit = (x+half)%(2*half)-half
    return digit,(x-digit)>>width


def candidates(F,rng,rounds,buckets):
    """Pack several Hessian products into disjoint signed integer fields."""
    m = len(F.source)
    bits = (m-1).bit_length()
    width = F.k+3*bits+6
    encoded = [code(i,bits,width) for i in range(m)]
    res = [set() for _ in range(F.anchor)]
    def sign():
        return 2*rng.getrandbits(1)-1
    for _ in range(rounds):
        z = [sign() for _ in range(m)]
        v = [0]*F.anchor
        for i in range(F.anchor,m):
            v.append(sign()*encoded[i]<<(rng.randrange(buckets)*width*(bits+1)))
        _,hv = F.apply(z,v)
        for e,row in enumerate(res):
            num = hv[e]
            for _ in range(buckets):
                if not num:
                    break
                base,num = unpack(num,width)
                if not base:
                    num = (num+(1<<(width*bits-1)))>>(width*bits)
                    continue
                j = 0
                for h in range(bits):
                    digit,num = unpack(num,width)
                    if digit*base>0:
                        j |= 1<<h
                if F.anchor<=j<m:
                    row.add(j)
            assert not num
    return res


def verify(F,pairs,lists):
    """Dynamic programming inside each list, then greedy disjoint acceptance."""
    layer = [i for i,row in enumerate(F.rows) for _ in row]
    used = set()
    examined = 0
    keep = []
    for j,opts in enumerate(lists):
        first = F.source[j]
        start,x = pairs[first]
        dp = {x:None}
        per = [[] for _ in F.rows]
        for i in sorted(opts):
            per[layer[i]].append(F.source[i])
        for row in per[1:]:
            nxt = {}
            for e in row:
                examined += 1
                u,v = pairs[e]
                if u in dp and v not in nxt:
                    nxt[v] = (dp[u],e)
            dp = nxt
            if not dp:
                break
        if start not in dp:
            continue
        ptr = dp[start]
        back = []
        while ptr is not None:
            ptr,e = ptr
            back.append(e)
        path = (first,)+tuple(reversed(back))
        if used.isdisjoint(path):
            used.update(path)
            keep.append(path)
    return keep,examined


def pack(F,pairs,rng,rounds,buckets):
    lists = candidates(F,rng,rounds,buckets)
    paths,checked = verify(F,pairs,lists)
    cycles = [cycle for path in paths for cycle in directed(pairs,path)]
    stats = (len(F.gates),rounds*len(F.gates),sum(map(len,lists)),checked,len(paths))
    return paths,cycles,stats
