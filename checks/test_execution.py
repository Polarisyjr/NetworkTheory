"""M235–248. Exact intermediate prices, repeated outcomes and cost isolation."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random

from chain_paths import install_tree
from test_prefix_work import Measured, base


class Credit:
    # Python stores the shallowest cell first.
    def __init__(self,P,W,eps):
        self.P,self.W,self.eps = P,W,eps
        self.R = 1+2*P

    def fee(self,k):
        return sum(self.R**i for i in range(k))

    def state(self,s):
        value,prob,mass = F(),F(1),F()
        for p,h in s:
            prob *= p
            value = self.R*value+prob*h
            mass += h
        return value,prob,mass

    def fill(self,k,s):
        return self.R**k*self.state(s)[0]+self.fee(k)*self.eps

    def mean(self,s):
        return self.P*(3*self.W+self.state(s)[2])

    def ask(self,k,s):
        b,q,m = self.state(s)
        debit = self.R**len(s)+6*self.P*self.W*self.fee(len(s))-m
        value = self.R**k*(b+q*debit)+self.fee(k+len(s))*self.eps
        assert value>=0
        if not s:
            assert value>=1
        return value

    def branch(self,k,s):
        p,_ = s[-1]
        a = s[:-1]
        b,q,_ = self.state(a)
        bound = self.mean(a)
        draw = self.R**k*(self.R*b+2*p*q*bound)+self.fee(k)*self.eps
        passed = self.ask(k+1,a)
        excess = self.ask(k,s)-(1-p)*draw-p*passed
        assert excess == self.R**k*2*p*p*q*bound + (1-p)*(
            self.fee(k+len(s))-self.fee(k))*self.eps >= 0
        return draw


def exhaustive():
    stats = Counter()
    price = Credit(F(3,2),F(7,5),F(1,13))
    cells = list(product((F(1,8),F(1,4),F(1,2),F(1)),(0,F(9,17),10**6)))
    for d in range(1,4):
        for s in product(cells,repeat=d):
            if price.ask(0,s) <= price.fill(0,s)+price.fee(d)*price.eps:
                stats['eligible'] += 1
            for k in range(d):
                a = s[:d-k]
                draw = price.branch(k,a)
                p,_ = a[-1]
                stats['coins'] += 1
                if p==1:
                    assert price.ask(k+1,a[:-1]) <= price.ask(k,a)
                    stats['forced'] += 1
                    continue
                # Same entry can have unrelated continuations. A complete
                # sample attains the moment bound. Every stopping mask is legal.
                u = price.mean(a[:-1])
                rows = [price.fill(k,a[:-1]+((2*p,z),)) for z in (0,0,3*u)]
                assert sum(rows) == 3*draw
                for mask in range(8):
                    assert sum(v for j,v in enumerate(rows) if mask>>j&1)<=3*draw
                    stats['masks'] += 1
                assert price.fill(k,a[:-1]+((F(1,8),8*price.eps),)) <= price.fill(k+1,a[:-1])
    assert all(stats[x] for x in ('eligible','coins','forced','masks'))
    print('intermediate state checks',sorted(stats.items()))


def isolation():
    # Supply two units. Each can take either a two-edge path or a direct
    # parallel alternative of the same unperturbed total cost.
    R = 24
    buckets = [Counter() for _ in range(3)]
    ties = rejected = work = 0
    cap,L = 256,64
    for seed in product(range(1,R+1),repeat=3):
        a,b,c = seed
        costs = [i*(a+b)+(2-i)*c for i in range(3)]
        opt = {i for i,v in enumerate(costs) if v==min(costs)}
        if len(opt)>1:
            assert opt == {0,1,2}
            ties += 1
            for j in range(3):
                buckets[j][seed[:j]+seed[j+1:]] += 1
        # Artificial continuation correlated with the entire seed.
        retry = int(len(opt)>1 or a==b==c)
        spent = min(cap,1+(seed[2] if a>b else 0)+100*retry)
        gross = max(spent,cap*(retry-int(len(opt)>1)))
        miss = int(retry or spent>L)
        assert L*(miss-int(len(opt)>1)) <= gross
        rejected += miss
        work += gross
    assert 0<ties and 8*ties<=R**3
    assert all(max(row.values())==1 for row in buckets)
    assert L*(rejected-ties)<=work
    print('seeds, ties, synthetic misses',R**3,ties,rejected)


def amount(tree,V,x):
    return sum((2*cap*abs(x[V[v]]-x[V[tree.par[v]]]) for v,cap in tree.cap.items()
                if v not in tree.cut),F())


class Audited(Measured):
    """Validate the actual paid samples, coin path and number of popped levels."""
    def install(self,j):
        super().install(j)
        self.cells = getattr(self,'cells',[])[:j]
        x = self.vector()
        for i in range(j,self.depth):
            L = self.layers[i]
            self.cells.append((F(1,1<<(base.K-self.cnt[i])),amount(L.f,L.V,x)))

    def vector(self):
        # The unit-cost bidirectional path has the exact dual potential -v.
        return {v:F(-v*self.T-self.y[v],self.T**2) for v in self.V}

    def failure(self):
        old = tuple(self.cells)
        oldcnt = list(self.cnt)
        x = self.vector()
        W = self.m+sum(self.h[i]*abs(x[u]-x[v]) for i,(u,v,_) in enumerate(self.c))
        # Diagnostic constants. The run intentionally leaves the remote regime.
        price = Credit(1<<36,W,F(1<<32,1<<base.K))
        laws = []
        for i,L in enumerate(self.layers):
            V = sorted(L.g)
            idx = {v:j for j,v in enumerate(V)}
            graph = tuple((idx[u],idx[v],w) for u,v,w in L.edges.values())
            rows = []
            for tree,skip in base.build_family(len(V),graph,True,True):
                f = install_tree(len(V),graph,tree,[L.g[v] for v in V])
                for a,b in skip:
                    f.mark(a)
                    f.mark(b)
                rows.append(amount(f,V,x))
            assert rows and sum(rows)<=len(rows)*price.mean(old[:i])
            laws.append(rows)
        escaped = super().failure()
        first = -1 if escaped else self.cutoff
        for i in reversed(range(max(0,first),self.depth)):
            k = self.depth-1-i
            bound = price.branch(k,old[:i+1])
            self.log['coins'] += 1
            if i!=first:
                self.log['pass'] += 1
                self.log['forced'] += old[i][0]==1
                continue
            assert self.cells[:i] == list(old[:i])
            assert oldcnt[i] < base.K and self.cnt[i] == oldcnt[i]+1
            p,z = self.cells[i]
            assert p==2*old[i][0] and z in laws[i]
            assert sum(price.fill(k,old[:i]+((p,v),)) for v in laws[i])<=len(laws[i])*bound
            self.log['redraw'] += 1
            for j in range(i+1,self.depth):
                q,u = self.cells[j]
                assert q*u<=price.eps and self.cnt[j]==0
                assert price.fill(self.depth-j-1,self.cells[:j+1])<=price.fill(self.depth-j,self.cells[:j])
                self.log['restored'] += 1
        if escaped:
            assert price.ask(self.depth,())>=1
            self.log['exit'] += 1
        return escaped


def path():
    n = 8
    c = [e for i in range(n-1) for e in ((i,i+1,1),(i+1,i,1))]
    q = Audited([1]+[0]*(n-2)+[-1],c,Random(187),2)
    q.log = Counter()
    q.init(0)
    while q.actions['steps']<400:
        options = q.query()
        if not options:
            if q.failure():
                break
            continue
        q.move(options[0])
        if q.period==q.m:
            q.init(0)
    assert q.log['exit']==1 and q.log['pass']==q.stats['promote']
    assert q.log['redraw']==sum(b['redraw'] for b in q.book)
    assert q.log['restored']>0 and q.actions['steps']==229
    print('actual two-level prefix',q.actions['steps'],sorted(q.log.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    exhaustive()
    isolation()
    path()
