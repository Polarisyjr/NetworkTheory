"""M104: two physical forests, two live butterfly circuits and persistent edge clocks.
Rebuild the affected circuit in full. Costs here do not test the time bound."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from random import Random
from butterfly import Pack
from relay import Relay
from rooted import Rooted

N = 12
SPAN = 16
J = 8
T = 1 << 40
LOSS = [1]
for _ in range(2):
    d = LOSS[-1]
    # Pack input receives at most one predecessor from its forest's edge clock.
    LOSS.append(d+1)
    for _ in range(4):
        LOSS.append(1+LOSS[-1]+(d+2)//2)
    for _ in range(8):
        LOSS.append(1+(LOSS[-1]+1)//2)
    LOSS.append(1+2*max(LOSS))
    LOSS.append(1+LOSS[-1])
    LOSS.append(1+LOSS[-1])
assert len(LOSS)==2*SPAN+1
THETA = F(1,256*J*max(LOSS))


class Layer:
    def __init__(self,rng,edges,w,offset):
        self.inp = edges
        self.w = w
        self.offset = offset
        self.V = sorted({v for e in edges for v in e})
        ids = {v:i for i,v in enumerate(self.V)}
        local = [(ids[u],ids[v],w) for u,v in edges]
        par = list(range(len(ids)))
        tree = []
        for a,b,_ in rng.sample(local,len(local)):
            i,j = par[a],par[b]
            if i!=j:
                tree.append((a,b))
                par = [i if x==j else x for x in par]
        assert len(tree)+1==len(ids)
        self.f = Rooted(len(ids),tree,local)
        while len(self.f.roots)<min(3,len(ids)):
            self.split(rng)
        self.internal = set()

    def split(self,rng):
        free = sorted(set(self.f.order)-self.f.roots)
        if free:
            self.f.mark(rng.choice(free))

    def attach(self,r):
        self.rep = {self.V[u]:self.V[v] for u,v in self.f.rep.items()}
        roots = sorted(set(self.rep.values()))
        idx = {v:i for i,v in enumerate(roots)}
        q,src = [],[]
        for k,(u,v) in enumerate(self.inp):
            x,y = idx[self.rep[u]],idx[self.rep[v]]
            if x!=y:
                q.append((x,y))
                src.append(k)
        deg = max(Counter(u for e in q for u in e).values())
        delta = 1<<(deg-1).bit_length()
        pack = Pack(len(roots),q,delta,THETA)
        assert pack.k<=4 and pack.t<=8
        self.ow = self.w*delta
        self.out = [(roots[x],roots[y]) for x,y in pack.pairs.values()]
        def name(u):
            i = u[0]
            level = 1+i if i<=pack.k else 5+i-pack.k
            if i==pack.k+pack.t+1:
                level = 14
            return (self.offset+level,u)
        for u in pack.r.arcs:
            self.internal.add(name(u))
            r.add(name(u))
        for u,d in pack.r.arcs.items():
            for v,c in d.items():
                r.join(name(u),name(v),c)
        for k,u in enumerate(pack.pairs):
            r.add((self.offset,k))
            r.join((self.offset,k),name(u),1)
        for k,e in enumerate(src):
            r.join(name((pack.k+pack.t+1,k)),(self.offset+SPAN,e),1)
        r.audit()

    def detach(self,r,rng):
        wires = [(u,v) for u,d in r.arcs.items() for v in d
                 if u in self.internal or v in self.internal]
        rng.shuffle(wires)
        for u,v in wires:
            r.cut(u,v)
        for u in self.internal:
            assert not r.arcs.pop(u)
            del r.buf[u],r.sent[u]
        self.internal.clear()
        r.audit()

    def lift(self,S):
        return {v for v,u in self.rep.items() if u in S}

    def forest_move(self,rng):
        i = rng.choice(sorted(self.f.cap.keys()-self.f.cut))
        pieces = [self.f.post[i]]
        if i in self.f.choice:
            pieces.append(self.f.post[self.f.choice[i]])
        S = {self.V[x] for x in self.f.side(i)}
        # Full scan emulates the sources for the two original fundamental cuts.
        z = {}
        for k,(a,b,w) in self.f.initial.items():
            p = sum((a in X)!=(b in X) for X in pieces)
            if p:
                z[self.offset+SPAN,k] = p*w
        assert sum(z.values())<=2*self.f.cap[i]
        return S,z


def run(rng,hits):
    E = list(combinations(range(N),2))
    r = Relay(THETA,2,LOSS)
    sinks = [(2*SPAN,i) for i in range(len(E))]
    for u in sinks:
        r.add(u)
    y = [F(i,16) for i in range(N)]
    def true(i):
        a,b = E[i]
        s = 1+y[b]-y[a]
        assert 1<s<2
        return 1/s
    def readout(i):
        return F(int(T*true(i)),T)
    h = [readout(i) for i in range(len(E))]
    a = Layer(rng,E,1,SPAN)
    a.attach(r)
    b = None
    lag = Counter()
    baseline = Counter()
    def verify():
        for i,u in enumerate(sinks):
            # Maximum deficit over every suffix ending at the current event.
            value = lag[i]-r.sent[u]
            assert value-baseline[i]<=LOSS[-1]*THETA
            baseline[i] = min(baseline[i],value)
            if u in r.alerts:
                z = readout(i)
                if 64*J*abs(z-h[i])>h[i]:
                    h[i] = z
                    hits['changed'] += 1
                else:
                    hits['extra'] += 1
            assert abs(true(i)-h[i])*16*J<=h[i]
        r.alerts.clear()
    for t in range(120):
        if t%12==0:
            if b is not None:
                b.detach(r,rng)
                for k in range(len(b.out)):
                    r.retire((0,k))
                if t%36==0:
                    a.detach(r,rng)
                    for k in range(len(a.out)):
                        r.retire((SPAN,k))
                    a.split(rng)
                    a.attach(r)
                    b = None
            if b is None:
                b = Layer(rng,a.out,a.ow,0)
            else:
                b.split(rng)
            b.attach(r)
            verify()
        kind = rng.randrange(3)
        if kind==0 and a.f.cap.keys()-a.f.cut:
            S,z = a.forest_move(rng)
        elif kind==1 and b.f.cap.keys()-b.f.cut:
            X,z = b.forest_move(rng)
            S = a.lift(X)
        else:
            kind = 2
            X = {rng.choice(sorted(set(b.rep.values())))}
            z = {(0,i):b.ow for i,(u,v) in enumerate(b.out) if (u in X)!=(v in X)}
            S = a.lift(b.lift(X))
        hits[kind] += 1
        eta = rng.choice([THETA/128,THETA/2,THETA*3,F(1,256),F(1,512)])
        q = rng.choice([-eta,eta])
        ideal = r.exact(z)
        for v in S:
            y[v] += q
        for i,(u,v) in enumerate(E):
            if (u in S)!=(v in S):
                assert ideal[sinks[i]]>=1
                lag[i] += eta
        for u,x in z.items():
            r.feed(u,x*eta)
        if not r.alerts:
            hits['silent'] += 1
        verify()
    r.audit()
    hits['deleted'] += r.removed


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(105)
    hits = Counter()
    for _ in range(6):
        run(rng,hits)
    print('forest 1, forest 2, bottom, wires deleted, silent, cache changed, other reads',
          *(hits[k] for k in (0,1,2,'deleted','silent','changed','extra')))
    assert all(hits[k]>0 for k in (0,1,2,'deleted','silent','changed','extra'))
