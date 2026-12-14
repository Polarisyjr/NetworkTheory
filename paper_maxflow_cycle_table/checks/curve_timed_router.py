"""Exact conditional expectation and cumulative loads under adaptive endpoint reuse."""
from collections import Counter
from random import Random
from curve_nested_cubes import steps


class Router:
    def __init__(self,d,H):
        self.d,self.H,self.n = d,H,1<<d
        self.k,self.load,self.sums = Counter(),Counter(),Counter()
        self.peak = 0
        self.scale = 2*H+d+2
        self.potential = self.n*d<<self.scale

    def factor(self,j,k):
        r = 1<<j
        q,z = divmod(k,r)
        assert q<=2*self.H
        return (2*r-z)<<(self.scale-j-1-q)

    def terms(self,xy):
        for side,x in enumerate(xy):
            for j in range(self.d):
                yield side,j,x>>(j+1)

    def score(self,xy,z,t):
        # Increment conditional on low t bits of the midpoint, scaled by n.
        s = 0
        for g in self.terms(xy):
            side,j,_ = g
            if j<t and not (xy[side]^z)>>j&1:
                continue
            l = min(t,j)
            val = self.sums[g,l,z%(1<<l)]+(1<<(j-l))
            s += val*self.factor(j,self.k[g]+1) << (self.d-max(j+1-t,0))
        return s

    def direct(self,xy,z):
        s = 0
        for side,x in enumerate(xy):
            for u,v in steps(x,z):
                j = (u^v).bit_length()-1
                g = side,j,x>>(j+1)
                s += self.factor(j,self.k[g]+1)<<self.load[side,min(u,v),max(u,v)]
        return s

    def add(self,x,y,exhaust=False):
        xy = (x,y)
        z = 0
        costs = [self.direct(xy,i) for i in range(self.n)] if exhaust else None
        for t in range(1,self.d+1):
            scores = []
            for a in (z,z+(1<<(t-1))):
                v = self.score(xy,a,t)
                if exhaust:
                    assert v==sum(costs[a::1<<t])<<t
                scores.append((v,a))
            z = min(scores)[1]
        before = self.potential
        for g in self.terms(xy):
            _,j,_ = g
            tot = self.sums[g,0,0]+(1<<j)
            self.potential -= tot*(self.factor(j,self.k[g])-self.factor(j,self.k[g]+1))
            self.k[g] += 1
        for side,x in enumerate(xy):
            for u,v in steps(x,z):
                j = (u^v).bit_length()-1
                g = side,j,x>>(j+1)
                key = (side,min(u,v),max(u,v))
                val = 1<<self.load[key]
                self.potential += val*self.factor(j,self.k[g])
                for l in range(j+1):
                    self.sums[g,l,u%(1<<l)] += val
                self.load[key] += 1
                self.peak = max(self.peak,self.load[key])
        assert 0<self.potential<=before
        assert self.peak<=2*self.H+1+(self.n*self.d).bit_length()
        return z


def trial(d):
    rng = Random(d)
    H = 14
    R = Router(d,H)
    for i in range(H):
        s = list(range(R.n))
        rng.shuffle(s)
        for x in range(R.n//2):
            R.add(s[2*x],s[2*x+1],True)
    print('d',d,'exhaustive prefix checks',H*(R.n//2)*2*d,'peak',R.peak)


def hot():
    d = 10
    n = 1<<d
    delta = 5
    D = 1+delta
    R = Router(d,64*D+1)
    primary = list(range(n//4))
    slots = primary*4
    writes,turns = Counter(),0
    active = {}
    def attach(a,b):
        x,y = primary[a],primary[b]
        active[b] = (x,R.add(x,y),y)
        writes[x] += 1
        writes[y] += 1
    for b in range(1,delta+1):
        attach(0,b)
    for k in range(n//2):
        active.pop(delta)
        attach(0,delta)
        pending = {0,delta}
        while pending:
            a = min(pending)
            pending.remove(a)
            x = primary[a]
            if writes[x]<64*D:
                continue
            turns += 1
            y = next(i for i in range(n) if i not in primary and writes[i]<=32*D)
            slots[x],slots[y] = slots[y],slots[x]
            primary[a] = y
            for b in (list(active) if a==0 else [a]):
                attach(0,b)
                pending.update((0,b))
        assert all(slots[x]==0 and slots[y]==b and primary[0]==x and primary[b]==y
                   for b,(x,z,y) in active.items())
        assert max(writes.values())<=64*D+1
    assert turns and turns<=n//15
    print('hot updates',n,'rotations',turns,'peak endpoint uses',max(writes.values()),
          'peak directed-side load',R.peak)


if __name__=='__main__':
    for d in range(1,7):
        trial(d)
    hot()
