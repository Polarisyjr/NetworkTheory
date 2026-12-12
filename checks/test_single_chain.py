"""M103–104 multi-level identity audit, with exact aggregated quotient graphs."""
from collections import Counter
from random import Random
from rooted import Rooted
from conflicts import maxflow


def edges(g):
    return [(u,v,w) for (u,v),w in g.items()]


def tv(g,x):
    return sum(w*abs(x[u]-x[v]) for (u,v),w in g.items())


class Level:
    def __init__(self,V,g,rng):
        self.v = sorted(V)
        self.loc = {v:i for i,v in enumerate(self.v)}
        order = list(g)
        rng.shuffle(order)
        mark = list(range(len(V)))
        tree = []
        for a,b in order:
            x,y = self.loc[a],self.loc[b]
            z,t = mark[x],mark[y]
            if z!=t:
                tree.append((x,y))
                mark = [z if i==t else i for i in mark]
        assert len(tree)==len(V)-1
        self.f = Rooted(len(V),tree,[(self.loc[u],self.loc[v],w) for (u,v),w in g.items()])
        for i in rng.sample(range(len(V)),max(1,len(V)//7)):
            self.f.mark(i)
        self.old = g.copy()
        self.frozen = None
        self.ages = Counter()
        self.roots = set()

    def sync(self,V,g,grad):
        assert set(self.v)<=V
        for e in set(g)|set(self.old):
            if self.old.get(e)!=g.get(e):
                for x in e:
                    if x in self.loc and self.loc[x] not in self.f.roots:
                        self.f.mark(self.loc[x])
        self.old = g.copy()
        self.rep = r = {v:self.v[self.f.rep[self.loc[v]]] if v in self.loc else v for v in V}
        assert self.roots<=set(r.values())
        self.roots = set(r.values())
        H = Counter()
        for (a,b),w in g.items():
            if r[a]!=r[b]:
                H[tuple(sorted((r[a],r[b])))] += w
        d = Counter()
        for i,v in grad.items():
            d[r[i]] += v
        self.local = {}
        for i,w in self.f.cap.items():
            if i not in self.f.cut:
                X = {self.v[j] for j in self.f.side(i)}
                self.local[i] = (X,2*w,self.v[i],self.v[self.f.par[i]])
                assert X.isdisjoint(self.roots)
                assert sum(u for (a,b),u in g.items() if (a in X)!=(b in X))<=2*w
        return self.roots,H,d

    def check(self,g,d,h,r,x):
        cost = sum(w*abs(x[u]-x[v]) for S,w,u,v in self.local.values())
        assert abs(tv(g,x)-tv(h,x))<=cost
        value = sum(d[u]*x[u] for u in d)-sum(r[u]*x[u] for u in r)
        actual = sum(sum(d[z] for z in S)*(x[u]-x[v])*(1 if u in S else -1)
                     for S,w,u,v in self.local.values())
        assert value==actual
        if self.frozen is None:
            self.frozen = cost
        assert cost<=self.frozen+sum(self.ages.values())
        return cost


def trial(rng,records):
    n = 32
    V = set(range(n))
    base = Counter()
    for i in range(n):
        base[tuple(sorted((i,(i+1)%n)))] += 1
    for i in range(n):
        base[tuple(sorted(rng.sample(range(n),2)))] += 1<<rng.randrange(6)
    levels = []
    y = [rng.randint(-8,8) for _ in V]
    ref = [rng.randint(-24,24) for _ in V]
    for t in range(70):
        if t and t%9==0:
            levels = levels[:rng.randrange(3)]
        if t%4==2:
            e = rng.choice(sorted(base))
            base[e] = 1<<rng.randrange(6)
        x = [v-u for u,v in zip(y,ref)]
        d = Counter({i:0 if t%11==0 else rng.randint(-4,4) for i in V})
        d[0] -= sum(d.values())
        g,live,z = base,V,d
        moves = []
        total = 0
        J = 4
        for j in range(3):
            if j>=len(levels):
                levels.append(Level(live,g,rng))
            L = levels[j]
            live,h,r = L.sync(live,g,z)
            total += L.check(g,z,h,r,x)
            for i,(S,w,a,b) in L.local.items():
                v = sum(z[u] for u in S)
                if J*abs(v)>w:
                    moves.append((j,S,w,v))
            g,z = h,r
        nodes = sorted(live)
        ids = {v:i for i,v in enumerate(nodes)}
        _,side = maxflow(len(nodes),[(ids[u],ids[v],w,w) for (u,v),w in g.items()],
                         [J*z[v] for v in nodes])
        if side is not None:
            S = {v for v,b in zip(nodes,side) if b}
            moves.append((3,S,sum(w for (u,v),w in g.items() if (u in S)!=(v in S)),sum(z[v] for v in S)))
        if not moves:
            records['stalled'] += 1
            assert J*abs(sum(d[u]*x[u] for u in V))<=total+tv(g,x)
            continue
        j,S,C,a = rng.choice(moves)
        records[j] += 1
        for L in reversed(levels[:j]):
            S = {u for u,v in L.rep.items() if v in S}
        assert J*abs(a)>C and sum(d[v] for v in S)==a
        assert sum(w for (u,v),w in base.items() if (u in S)!=(v in S))<=C
        step = rng.randrange(1,5)
        for i,L in enumerate(levels):
            weight = sum(w for X,w,u,v in L.local.values() if (u in S)!=(v in S))
            assert weight==(C if i==j else 0)
            L.ages[t] += step*weight
        for u in S:
            y[u] += step if a>0 else -step


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(104)
    hits = Counter()
    for _ in range(24):
        trial(rng,hits)
    assert all(hits[k]>0 for k in (0,1,2,3,'stalled'))
    print('1680 joint checks, forest levels 1–3, terminal, stalled',*(hits[k] for k in (0,1,2,3,'stalled')))
