"""Exact-integer, small-instance integration of M97–M103 and M106–M107.
Two real forest levels, one ordered compression per forest. Use scans, early
certificates and small parameters. No claim about runtime or success probability.
A separate controlled entry state exercises the rare failure-to-overflow path.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from random import Random
from butterfly import Pack
from rooted import Rooted
from shift_dual import bounds
from tight_tree import prepare, extract
from test_bfs_tree import balls
from cones import cones, loads, parameters, ranked_parameters
import sys
from test_diffusion import run as diffuse
from unit_prune import Prune

J, K, DEPTH = 8, 3, 2
USE_RANKED = False
USE_CONES = __name__ == "__main__" and "--cones" in sys.argv[1:]


def up(x):
    assert x > 0
    return 1 << (x-1).bit_length()


def family(n, edges):
    # Keep the selection rule in the cache key when comparing variants.
    return build_family(n, edges, USE_CONES or USE_RANKED, USE_RANKED)


@lru_cache(maxsize=1024)
def build_family(n, edges, use_cones, ranked):
    """M107. Compute the whole family before looking at the sampled index."""
    p = len(edges)
    if not p:
        assert n == 1
        return (((), ()),)
    E = [(a,b) for a,b,_ in edges]
    c = [w for a,b,w in edges]
    j = (p+1)//2
    # Small diagnostic parameters. Raise P if a round violates its premise.
    P = ranked_parameters(n,edges)[2] if ranked else (parameters(n,edges)[2] if use_cones else 8)
    while True:
        T = (P*p+j-1)//j
        k = up((T*(2*p-1).bit_length()+P-1)//P)
        w = [T]*p
        ans = []
        for _ in range(k):
            W = sum(w)
            h = [p*t+W for t in w]
            if use_cones:
                tree,_ = cones(n,edges,w,ranked=ranked)
                load = loads(n,edges,tree)
            else:
                lengths = [z*(max(c)//u) for z,u in zip(h,c)]
                copies = [(z+2*W-1)//(2*W) for z in h]
                tree,_ = balls(n,E,lengths,copies)
                f = Rooted(n,[E[i] for i in tree],edges)
                load = {}
                for e in tree:
                    a,b = E[e]
                    load[e] = f.cap[a if f.par[a]==b else b]
            if sum(h[e]*u*(max(c)//c[e]) for e,u in load.items())>P*W*p*max(c):
                break
            skip = [e for e,u in load.items() if u>T*c[e]]
            assert len(skip)<=j
            for e,u in load.items():
                if e not in skip:
                    w[e] += (w[e]*u+T*c[e]-1)//(T*c[e])
            ans.append((tuple(E[i] for i in tree),tuple(E[i] for i in skip)))
        if len(ans)==k:
            return tuple(ans)
        assert not ranked, "ranked row price exceeded"
        P *= 2


@lru_cache(None)
def bundle(size):
    """M106 exact early stop on the two-vertex regular input. M99 full DAG."""
    E = [(0,1)]*size
    cuts,averages = diffuse(Random(326+size),2,E,2*size,Fraction(1,2))
    assert cuts==0 and averages>0
    pack = Pack(2,E,size,1)
    assert len(pack.pairs)==1
    src, = pack.pairs
    leaves = [(pack.k+pack.t+1,i) for i in range(size)]
    links = [(u,v,int(1/c)) for u,nbr in pack.r.arcs.items() for v,c in nbr.items()]
    return src,leaves,links


@lru_cache(None)
def lose(size,removed):
    # The surviving copies all have the same two endpoints, so one canonical
    # deletion order suffices. Reuse the resulting structural decision.
    p = Prune([2*size]*2,[(0,1)]*size,8)
    for i in range(removed):
        if i in p.arcs:
            p.delete(i)
    p.audit()
    return len(p.live),len(p.arcs)


class Clock:
    """M98. Mass is scaled by T^2. Gate coefficients are inverse powers of two."""
    def __init__(self,m,T,stats):
        self.stats = stats
        self.theta = T*T//(256*J*256)
        self.m = m
        self.buf = Counter()
        self.links = {}
        self.alerts = set()
        self.acc = [0]*m
        self.owed = [0]*m
        self.loss = {}
        self.total = [0]*m

    def push(self,u,x):
        z = self.buf[u]+x
        if z < self.theta:
            self.buf[u] = z
            return
        self.buf[u] = 0
        if u[0]=='sink':
            i = u[1]
            self.acc[i] += z
            self.alerts.add(i)
        else:
            for v,q in self.links.get(u,()):
                assert z%q==0
                self.push(v,z//q)

    def install(self,levels,reset):
        new = defaultdict(list)
        loss = {}
        for i in range(self.m):
            loss['sink',i] = 256
            new[0,i].append((('sink',i),1))
        for j,L in enumerate(levels):
            for e in L.edges:
                loss[j,e] = [96,12][j]
            for name,ids in L.routes.items():
                source = (j+1,name)
                loss[source] = [12,1][j]
                if len(ids)==1:
                    new[source].append(((j,ids[0]),1))
                    continue
                src,leaves,links = bundle(len(ids))
                def node(u):
                    if u==src:
                        return source
                    if u in leaves:
                        return (j,ids[leaves.index(u)])
                    v = ('aux',j,name,u)
                    loss[v] = [16,4][j]
                    return v
                for u,v,q in links:
                    new[node(u)].append((node(v),q))
        # Replaced suffix owns the gates for its own input. The caller retains
        # the physical outlet for each original arc across failures.
        def dead(u):
            return u[0]!='sink' and (u[1] if u[0]=='aux' else u[0])>=reset
        retired = []
        for u,targets in self.links.items():
            keep = []
            for v,q in targets:
                if dead(u) or dead(v) or (v,q) not in new.get(u,()):
                    retired.append((v,self.loss[u]*self.theta//q))
                else:
                    keep.append((v,q))
            self.links[u] = keep
        for v,x in retired:
            self.push(v,x)
        self.stats['cuts'] += len(retired)
        for u in list(self.buf):
            if dead(u) or u not in loss:
                del self.buf[u]
        load = Counter()
        for u,row in new.items():
            assert sum(2//q for v,q in row)<=2
            for v,q in row:
                load[v] += 2*loss[u]//q
        assert all(t+2<=2*loss[u] for u,t in load.items())
        self.links,self.loss = new,loss

    def audit(self):
        for i in range(self.m):
            diff = self.total[i]-self.acc[i]
            assert diff-self.owed[i]<=256*self.theta
            self.owed[i] = min(self.owed[i],diff)


class Batches:
    """M99 base plus binary carries, memoized two-vertex blocks of size 2."""
    def __init__(self,stats):
        self.stats = stats
        self.prev = None
        self.bins = {}

    def build(self,labels,ids):
        groups = defaultdict(list)
        for e in ids:
            groups[labels[e]].append(e)
        blocks = []
        for key,row in groups.items():
            for i in range(0,len(row),2):
                pair = tuple(row[i:i+2])
                if len(pair)==2:
                    bundle(2)
                    self.stats['packs'] += 1
                blocks.append((key,pair))
        return blocks

    def sync(self,labels):
        if self.prev is None:
            self.prev = labels
            self.bins[-1] = self.build(labels,labels)
            return
        incoming = [e for e,a in labels.items() if self.prev.get(e)!=a]
        for level,blocks in list(self.bins.items()):
            kept = []
            for key,ids in blocks:
                same = [e for e in ids if labels.get(e)==key]
                if len(same)==len(ids):
                    kept.append((key,ids))
                elif len(ids)==2:
                    live,remaining = lose(2,2-len(same))
                    assert live<2 and not remaining
                    self.stats['prune'] += 1
                    self.stats['evict'] += len(same)
                    incoming.extend(same)
            self.bins[level] = kept
        for e in incoming:
            i,row = 0,[e]
            while i in self.bins:
                row.extend(k for _,ids in self.bins.pop(i) for k in ids)
                self.stats['carry'] += 1
                i += 1
            self.bins[i] = self.build(labels,row)
        self.prev = labels
        assert Counter(k for _,row in self.output() for k in row)==Counter(labels.keys())

    def output(self):
        for row in self.bins.values():
            yield from row


class Layer:
    def __init__(self,V,edges,y,rng,stats,identity):
        self.stats = stats
        self.V = sorted(V)
        self.idx = {v:i for i,v in enumerate(self.V)}
        self.base = edges.copy()
        g = tuple((self.idx[a],self.idx[b],w) for a,b,w in edges.values())
        choices = family(len(V),g)
        tree,skip = rng.choice(choices)
        self.f = f = Rooted(len(V),tree,g)
        stats['samples'] += 1
        for a,b in skip:
            f.mark(a)
            f.mark(b)
        # Additional root requests keep both levels live on tiny graphs.
        target = len(V) if identity else max(1,len(V)-1)
        while len(f.roots)<target:
            f.mark(rng.choice(sorted(set(f.order)-f.roots)))
        order = []
        def visit(i):
            order.append(i)
            for u in f.adj[i]:
                if f.par[u]==i:
                    visit(u)
        visit(f.order[0])
        self.order = order
        self.part = [(0,len(V))]
        self.edits = 0
        self.batch = Batches(stats)
        self.retired = set()
        self.dx = {i:y[self.V[i]]-y[self.V[f.par[i]]] for i in f.cap if i not in f.cut}
        stats['nonzero'] += sum(v!=0 for v in self.dx.values())
        self.sync(V,edges)

    def split(self,x):
        # M97, one ordinary initial segment. Preserve the longer side's ID.
        for i,(a,b) in enumerate(self.part):
            if a<x<b:
                left,right = (a,x),(x,b)
                if b-x>x-a:
                    left,right = right,left
                self.part[i] = left
                self.part.append(right)
                self.stats['split'] += 1
                break

    def sync(self,V,edges):
        f = self.f
        for e in self.base.keys()|edges.keys():
            if self.base.get(e)==edges.get(e):
                continue
            self.retired.add(e)
            for row in (self.base.get(e),edges.get(e)):
                if row:
                    for v in row[:2]:
                        if v in self.idx and self.idx[v] not in f.roots:
                            f.mark(self.idx[v])
                            self.stats['activation'] += 1
        self.edges = edges.copy()
        self.rep = {v:self.V[f.rep[self.idx[v]]] if v in self.idx else v for v in V}
        self.roots = set(self.rep.values())
        for i in f.cut:
            start = self.order.index(i)
            self.split(start)
            self.split(start+len(f.post[i]))
        self.sides = {i:{self.V[u] for u in f.side(i)} for i in f.cap.keys()-f.cut}
        pos,owner = {},{}
        for j,(a,b) in enumerate(self.part):
            for i in self.order[a:b]:
                v = self.V[i]
                pos[v] = j
                assert owner.setdefault(j,self.rep[v])==self.rep[v]
        groups = defaultdict(list)
        self.routes,self.out = {},{}
        for e,(a,b,w) in edges.items():
            u,v = self.rep[a],self.rep[b]
            if e in self.retired or self.base.get(e)!=(a,b,w):
                assert (u,v)==(a,b)
                if a!=b:
                    self.out[('post',e)] = (a,b,w)
                    self.routes[('post',e)] = (e,)
            elif pos[a]!=pos[b]:
                groups[min(pos[a],pos[b]),max(pos[a],pos[b]),w].append(e)
        labels = {e:key for key,ids in groups.items() for e in ids}
        self.batch.sync(labels)
        for (a,b,w),ids in self.batch.output():
            if owner[a]!=owner[b]:
                name = ('block',ids)
                self.out[name] = (owner[a],owner[b],len(ids)*w)
                self.routes[name] = ids
        direct = Counter()
        target = Counter()
        for a,b,w in edges.values():
            if self.rep[a]!=self.rep[b]:
                direct[tuple(sorted((self.rep[a],self.rep[b])))] += w
        for a,b,w in self.out.values():
            target[tuple(sorted((a,b)))] += w
        assert direct==target

    def expand(self,root):
        p = {}
        for v in self.rep:
            if v not in self.idx:
                p[v] = root[v]
                continue
            i = self.idx[v]
            u = self.idx[self.rep[v]]
            anc = self.f.lca(i,u)
            val = root[self.rep[v]]
            for j,sign in ((i,1),(u,-1)):
                while j!=anc:
                    assert j not in self.f.cut
                    val += sign*self.dx[j]
                    j = self.f.par[j]
            p[v] = val
        return p


class Chain:
    clock_type = Clock

    def __init__(self,d,c,rng,identity=False,limits=(40,32)):
        self.d,self.c,self.rng = d,c,rng
        self.V = set(range(len(d)))
        self.m = len(c)
        self.l = bounds(d,c)
        self.T = 1<<(48*self.l)
        self.floor = 1<<(16*self.l)
        self.y = dict.fromkeys(self.V,0)
        self.stats = Counter()
        self.identity,self.limits = identity,limits
        self.trace = []

    def f(self,i,p=None):
        if p is None:
            p = self.y
        a,b,w = self.c[i]
        return self.T**2//max(self.floor,w*self.T-p[a]+p[b])

    def init(self,stage,initial=None):
        self.scale = 1<<(48*self.l+stage)
        self.h = [self.f(i) for i in range(self.m)] if initial is None else initial.copy()
        self.edges = {i:(a,b,up(self.h[i])) for i,(a,b,_) in enumerate(self.c)}
        self.layers = []
        self.clk = self.clock_type(self.m,self.T,self.stats)
        self.cnt = [0]*DEPTH
        self.install(0)
        self.clk.install(self.layers,0)
        self.assert_state()

    def install(self,j,snapshot=None):
        if snapshot is None:
            snapshot = self.read() if self.layers else self.y.copy()
        assert snapshot==self.y
        self.layers = self.layers[:j]
        for i in range(j,DEPTH):
            V,edges = (self.layers[-1].roots,self.layers[-1].out) if i else (self.V,self.edges)
            self.layers.append(Layer(V,edges,snapshot,self.rng,self.stats,self.identity))
        self.bottom = {v:snapshot[v] for v in self.layers[-1].roots}

    def read(self):
        x = self.bottom
        for L in reversed(self.layers):
            x = L.expand(x)
        return x.copy()

    def assert_state(self):
        assert self.read()==self.y
        for i in self.edges:
            a,b,w = self.c[i]
            den = max(self.floor,w*self.T-self.y[a]+self.y[b])
            assert 16*J*abs(self.T**2-self.h[i]*den)<=self.h[i]*den
        self.clk.audit()

    def demand(self):
        g = {v:self.scale*self.d[v] for v in self.V}
        for i,(a,b,_) in self.edges.items():
            g[a] -= self.h[i]
            g[b] += self.h[i]
        return g

    def settle(self):
        seen = set()
        while self.clk.alerts:
            changed = set()
            g0 = self.demand()
            snapshot = self.read()
            assert snapshot==self.y
            for e in self.clk.alerts-seen:
                seen.add(e)
                val = self.f(e,snapshot)
                if 64*J*abs(val-self.h[e])>self.h[e]:
                    self.h[e] = val
                    a,b,w = self.edges[e]
                    if up(val)!=w:
                        self.edges[e] = (a,b,up(val))
                        changed.add(e)
                        self.stats['weight'] += 1
                        if self.identity:
                            self.trace.append(('weight',e))
            self.clk.alerts.clear()
            g1 = self.demand()
            if g1==g0 and not changed:
                continue
            V,edges = self.V,self.edges
            reset = DEPTH+1
            for j,L in enumerate(self.layers):
                z0 = Counter()
                for v,u in L.rep.items():
                    z0[u] += g0[v]
                edits = len(V-L.rep.keys())+sum(g0.get(v,0)!=g1[v] for v in V)
                edits += sum(edges.get(e)!=row for e,row in L.edges.items())
                edits += sum(L.edges.get(e)!=row for e,row in edges.items())
                L.edits += edits
                if L.edits>self.limits[j]:
                    if self.identity:
                        self.trace.append(('overflow',j))
                    self.stats['overflow'] += 1
                    self.cnt[j:] = [0]*(DEPTH-j)
                    reset = j
                    self.install(j,snapshot)
                    break
                if L.edges!=edges or V!=L.rep.keys():
                    L.sync(V,edges)
                z1 = Counter()
                for v,u in L.rep.items():
                    z1[u] += g1[v]
                V,edges,g0,g1 = L.roots,L.out,z0,z1
            if changed or reset<=DEPTH:
                if reset>DEPTH:
                    for v in self.layers[-1].roots:
                        self.bottom.setdefault(v,snapshot[v])
                self.clk.install(self.layers,reset)
        self.assert_state()

    def query(self):
        g = self.demand()
        for j,L in enumerate(self.layers):
            options = []
            for i,S in L.sides.items():
                z = sum(g[v] for v in S)
                C = 2*L.f.cap[i]
                if J*abs(z)>C:
                    options.append((j,i,S,C,z))
            if options:
                return options
            z = Counter()
            for v,r in L.rep.items():
                z[r] += g[v]
            g = z
        ids = sorted(g)
        options = []
        for mask in range(1,1<<(len(ids)-1)):
            S = {u for i,u in enumerate(ids) if mask>>i&1}
            z = sum(g[u] for u in S)
            C = sum(w for a,b,w in self.layers[-1].out.values() if (a in S)!=(b in S))
            if J*abs(z)>C:
                options.append((DEPTH,None,S,C,z))
        return options

    def move(self,option):
        j,i,S,C,z = option
        eta = self.T**2//(8*J*C)
        assert eta>0 and J*abs(z)>C>0
        sign = eta if z>0 else -eta
        self.stats['move'+str(j)] += 1
        if j<DEPTH:
            L = self.layers[j]
            L.dx[i] += sign if L.V[i] in S else -sign
            if self.clock_type is Clock:
                # Singleton canonical groups of the one or two original subtrees.
                pieces = [L.f.post[i]]
                if i in L.f.choice:
                    pieces.append(L.f.post[L.f.choice[i]])
                for e,(a,b,w) in L.base.items():
                    if e in L.retired or e not in L.edges or L.edges[e]!=L.base[e]:
                        continue
                    count = sum((L.idx[a] in X)!=(L.idx[b] in X) for X in pieces)
                    if count:
                        self.clk.push((j,e),count*w*eta)
        else:
            for v in S:
                self.bottom[v] += sign
            if self.clock_type is Clock:
                for e,(a,b,w) in self.layers[-1].out.items():
                    if (a in S)!=(b in S):
                        self.clk.push((DEPTH,e),w*eta)
        if self.clock_type is not Clock:
            self.clk.move(j,i,S,sign)
        for L in reversed(self.layers[:j]):
            S = {v for v,u in L.rep.items() if u in S}
        g = self.demand()
        assert z==sum(g[v] for v in S)
        assert sum(w for a,b,w in self.edges.values() if (a in S)!=(b in S))<=C
        for v in S:
            self.y[v] += sign
        if self.clock_type is Clock:
            for e,(a,b,w) in self.edges.items():
                if (a in S)!=(b in S):
                    self.clk.total[e] += eta*w
        else:
            self.clk.compare(self.y)
        self.settle()

    def failure(self):
        assert not self.clk.alerts and not self.query()
        for j in reversed(range(DEPTH)):
            if self.rng.randrange(1<<(K-self.cnt[j]))==0:
                self.stats['promote'] += 1
                continue
            self.stats['redraw'+str(j)] += 1
            self.cnt[j] += 1
            self.cnt[j+1:] = [0]*(DEPTH-j-1)
            held = (self.h.copy(),self.y.copy())
            self.install(j)
            self.clk.install(self.layers,j)
            assert held==(self.h,self.y)
            if self.identity:
                self.trace.extend([('failure',j),('alerts',tuple(sorted(self.clk.alerts)))])
            self.settle()
            return False
        return True


def feedback():
    # Warm, legal cache state. Just before the step, arc 0 is inside its read
    # tolerance by <1/T and its clock has just been read. Not a zero-start claim.
    E = 1<<24
    d = [E+E//J+2,-1,-E-E//J-1]
    t = Chain(d,[(0,1,1),(0,2,1)],Random(5),True,(4,50))
    T = t.T
    t.y[1] = (512*T+512)//513-T
    t.y[2] = T//E-T
    t.init(0,[T,E*T])
    assert not t.clk.alerts
    assert 64*J*abs(t.f(0)-T)<=T
    op, = [o for o in t.query() if o[2]=={0}]
    t.move(op)
    assert t.layers[0].edits==4 and t.h[0]==T and 64*J*abs(t.f(0)-T)>T
    assert not t.query()
    assert not t.failure()
    assert t.trace==[('weight',1),('failure',1),('alerts',(0,1)),('weight',0),('overflow',0)],t.trace
    assert t.edges[0][2]==2*T
    print('controlled entry',t.trace)


def solve(n,arcs,seed,chain_type=Chain):
    rng = Random(seed)
    b,d,c = prepare(n,arcs,0,n-1,rng)
    t = chain_type(d,c,rng)
    for k in range(-4*t.l,8*t.l+1):
        if sum(t.y[i]*v for i,v in enumerate(d))<0:
            t.y = dict.fromkeys(t.V,0)
        t.init(k)
        steps = 0
        while True:
            options = t.query()
            if not options:
                if t.failure():
                    break
                continue
            best = options[0]
            for o in options[1:]:
                if abs(o[4])*best[3]>abs(best[4])*o[3]:
                    best = o
            t.move(best)
            steps += 1
            assert steps<=16384*J*J*t.l*t.m
            if steps%t.m==0:
                t.init(k)
        # Early exit only with an independently valid flow/cut certificate.
        S = 1<<(16*t.l)
        assert all(t.y[u]-t.y[v]-w*t.T<=t.T//S for u,v,w in c)
        current = t.read()
        solution = extract(n,arcs,0,n-1,b,d,c,[current[i]*S for i in range(len(d))],t.T*(S+1))
        if solution:
            print('zero start, stage, certificate, counts',k,solution,sorted(t.stats.items()))
            return solution,t.stats
    raise AssertionError(('no certificate',t.stats))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    feedback()
    result,hits = solve(2,[(0,1,3)],111)
    assert result==(3,[3],{0})
    assert all(hits[k] for k in ('move0','move1','move2','redraw0','redraw1','overflow','weight',
                                 'activation','nonzero','packs','split','prune','evict','carry'))
    triangle = [(0,1,4),(1,2,2),(0,2,1)]
    result,hits = solve(3,triangle,109)
    assert result==(3,[2,2,1],{0,1})
    assert all(hits[k] for k in ('move0','move1','move2','redraw0','redraw1','overflow','weight',
                                 'activation','nonzero','packs','split','prune','evict','carry'))
