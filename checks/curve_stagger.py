"""Two densities of checkpoint labels, no input list of witnesses."""
from collections import defaultdict
from dataclasses import dataclass
from curve_block_stream import TooWide,capped,directed,extend,flatten,join
from curve_palette import layers


@dataclass(frozen=True)
class Plan:
    h: int
    w: int
    v: int
    pads: tuple
    e: int

    @property
    def degrees(self):
        return tuple(d for u in self.pads for d in [2]*(self.w+self.v)+[1]*u)

    @property
    def bits(self):
        return tuple(self.v+j*self.w-(self.e if j==self.h-1 else 0)
                     for j in range(self.h))

    @property
    def exponent(self):
        return (self.h+1)*self.w+self.v+self.e


def plan(n,k,slack=None):
    """Use ceil(log2 k) slack by default. Tests can request denser candidates."""
    a = (n-1).bit_length()
    if slack is None:
        slack = (k-1).bit_length()
    A = a-slack
    if A<=0 or k<A:
        raise ValueError('need 0 < adjusted exponent <= layer count')
    h = 1
    while (A<<(h+1)) <= k*(h+2):
        h += 1
    r = 1<<h
    w = (r*A-k)//(h*r)
    v = ((h+1)*k-r*A)//(h*r)
    left = k-r*(w+v)
    assert 0<=v<=w and 0<=left<2*r
    pads = tuple(left//r+int(j<left%r) for j in range(r))
    e = A-(h+1)*w-v
    if h<3:
        e = 0
    if w<1 or e>w:
        raise ValueError('width too small for this finite instance')
    return Plan(h,w,v,pads,e)


def halves(p,graph):
    """Indices in the forward and reverse sweeps for each block."""
    start = 0
    for j,u in enumerate(p.pads):
        stop = start+p.w+p.v+u
        mid = start+(p.v if j%2 else p.w)
        yield range(start,mid),range(stop-1,mid-1,-1)
        start = stop
    assert start==len(graph)


def stacks(p,pairs,graph):
    for left,right in halves(p,graph):
        both = []
        for rev,seq in enumerate((left,right)):
            stack = []
            for layer in seq:
                adj = defaultdict(list)
                for e in graph[layer]:
                    x,y = pairs[e]
                    if rev:
                        x,y = y,x
                    adj[x].append((y,e))
                stack.append(adj)
            both.append(stack)
        yield both


def grow(n,g,width,stack,rev,limit,stats):
    # A zero-width, zero-length side contains all n trivial paths.
    mask = (1<<width)-1
    rows = [(x,x,None) for x in range(g&mask,n,1<<width)]
    for adj in stack:
        rows = capped(extend(rows,adj,rev),limit,stats)
    return rows


def group_tables(n,p,g,prepared,limit,stats):
    tables = []
    for j,(left,right) in enumerate(prepared):
        l,r = (p.v,p.w) if j%2 else (p.w,p.v)
        x = grow(n,g,l,left,False,limit,stats)
        y = grow(n,g,r,right,True,limit,stats)
        tables.append(capped(join(x,y,0),limit,stats))
    for i,c in enumerate(p.bits[1:],1):
        bound = limit<<p.e if i==p.h-1 else limit
        tables = [capped(join(x,y,c),bound,stats)
                  for x,y in zip(tables[::2],tables[1::2])]
    rows = capped(join(*tables,(n-1).bit_length()),limit,stats)
    stats['found'] += len(rows)
    for x,y,tree in rows:
        assert x==y
        yield tuple(flatten(tree))


def stream(n,pairs,graph,p,groups,stats,cap=8):
    assert 1<=groups<=1<<p.w and 0<=p.v<=p.w
    assert len(p.pads)==1<<p.h and (not p.e or p.h>=3 and p.e<=p.w)
    stats.update(peak=0,rows=0,found=0,skipped=0)
    prepared = list(stacks(p,pairs,graph))
    for g in range(groups):
        try:
            yield from group_tables(n,p,g,prepared,n*cap,stats)
        except TooWide:
            stats['skipped'] += 1


def solve(n,pairs,p,groups,cap=8):
    graph = layers(n,pairs,p.degrees)
    if graph is None:
        return [],{'short':True}
    stats = {}
    taken = set()
    cycles = []
    for path in stream(n,pairs,graph,p,groups,stats,cap):
        if taken.isdisjoint(path):
            taken.update(path)
            cycles.extend(directed(pairs,path))
    stats.update(used=len(taken),selected=len(taken)//len(graph))
    return cycles,stats
