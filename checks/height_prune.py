"""M174-177. Expander pruning by vertex heights alone.

Every incidence is fixed at installation. No edge carries mutable flow.
The queue dictionaries and per-band membership sets are sparse.
"""
from collections import Counter


def clip(x, k):
    return max(-k, min(k, x))


def cost(x, k):
    y = clip(x, k)
    return 2*x*y-y*y


class Heights:
    def __init__(self, degrees, edges, b, outside=None, *, c=None, early=True):
        c = b if c is None else c
        assert 1 <= b <= c
        self.d = degrees
        self.g = degrees  # FrozenBlock degree interface
        self.a = edges
        self.b, self.c, self.k = b,c,16*c
        self.early = early
        self.outside = list(outside) if outside is not None else [0]*len(degrees)
        self.live = set(range(len(degrees)))
        self.arcs = set(range(len(edges)))
        self.inc = [[] for _ in degrees]
        for e,(u,v) in enumerate(edges):
            assert u != v
            self.inc[u].append((e,v,1))
            self.inc[v].append((e,u,-1))
        assert len(degrees)==len(self.outside)
        assert all(d>0 and len(row)+a<=d and a>=0
                   for row,a,d in zip(self.inc,self.outside,self.d))
        self.top = 1+self.k*sum(degrees).bit_length()
        self.H = self.k*self.top
        self.q = [16*b*t for t in self.outside]
        self.h = [0]*len(degrees)
        self.rows,self.vol = {},Counter()
        self.high,self.low = {},{}
        self.deleted = 0
        self.stats = Counter()
        for u in self.live:
            self.mark(u)
        self.initial = self.settle()

    def mark(self,u):
        q,d = self.q[u],self.d[u]
        if q>16*d:
            self.high[u] = None
        else:
            self.high.pop(u,None)
        if self.h[u] and q<14*d:
            self.low[u] = None
        else:
            self.low.pop(u,None)

    def tick(self,u,step):
        h,d,k = self.h,self.d,self.k
        old = h[u]
        new = old+step
        assert 0<=new<=self.H
        assert (step==1 and self.q[u]>16*d[u]) or (step==-1 and self.q[u]<14*d[u])
        j,i = (old+k-1)//k,(new+k-1)//k
        if j!=i:
            if j:
                self.rows[j].remove(u)
                self.vol[j] -= d[u]
                if not self.vol[j]:
                    del self.rows[j],self.vol[j]
            if i:
                self.rows.setdefault(i,set()).add(u)
                self.vol[i] += d[u]
        h[u] = new
        for e,v,_ in self.inc[u]:
            if e in self.arcs:
                diff = clip(new-h[v],k)-clip(old-h[v],k)
                if diff:
                    self.q[u] -= diff
                    self.q[v] += diff
                    self.mark(v)
        self.mark(u)
        self.stats['up' if step>0 else 'down'] += d[u]
        self.stats['peak'] = max(new,self.stats['peak'])

    def erase(self,e):
        u,v = self.a[e]
        self.arcs.remove(e)
        self.deleted += 1
        z = clip(self.h[u]-self.h[v],self.k)
        self.q[u] += 16*self.b+z
        self.q[v] += 16*self.b-z
        self.stats['negative'] += abs(z)>16*self.b
        self.mark(u)
        self.mark(v)
        return self.settle()

    def delete(self,e):
        # M136 expects only the vertex list, in chronological groups.
        return [u for part,_,_ in self.erase(e) for u in part]

    def settle(self):
        gone = []
        while self.low or self.high:
            if self.low:
                u,_ = self.low.popitem()
                self.tick(u,-1)
                continue
            u,_ = self.high.popitem()
            j = (self.h[u]+self.k-1)//self.k
            if self.early and j>=2 and (self.k-1)*self.vol[j-1]<=self.vol[j]:
                gone.append(self.trim(j-1))
            elif self.h[u]==self.H:
                size = 0
                for i in range(self.top,0,-1):
                    size += self.vol[i]
                    if self.k*self.vol[i]<=size:
                        gone.append(self.trim(i))
                        break
                else:
                    raise AssertionError('height bound')
            else:
                self.tick(u,1)
        return gone

    def trim(self,i):
        # Sparse occupied bands. Only O(H/k) band IDs exist.
        part = set()
        band = self.vol[i]
        for j in list(self.rows):
            if j>=i:
                part.update(self.rows.pop(j))
                del self.vol[j]
        volume = sum(self.d[u] for u in part)
        assert volume>0 and self.k*band<=volume
        assert not self.low
        assert all(self.q[u]>=14*self.d[u] for u in part)
        self.live.difference_update(part)
        loss = 0
        cut,inner = set(),set()
        for u in part:
            self.high.pop(u,None)
            for e,v,_ in self.inc[u]:
                if e not in self.arcs:
                    continue
                self.arcs.remove(e)
                if v not in self.live:
                    inner.add(e)
                    continue
                cut.add(e)
                z = clip(self.h[u]-self.h[v],self.k)
                loss += self.k-z
                self.q[v] += 16*self.b-z
                self.mark(v)
        assert loss<=volume
        self.stats.update(volume=volume,boundary=len(cut),trims=1,loss=loss)
        return part,inner,cut

    def energy(self):
        # Full recomputation for testing only.
        val = sum(cost(self.h[self.a[e][0]]-self.h[self.a[e][1]],self.k)
                  for e in self.arcs)
        for u in self.live:
            lost = self.outside[u]+sum(e not in self.arcs for e,_,_ in self.inc[u])
            val += 30*self.d[u]*self.h[u]+32*self.b*lost*(self.H-self.h[u])
        return val

    def audit(self):
        assert not self.low and not self.high
        h,k,q,d = self.h,self.k,self.q,self.d
        mass = 0
        for u in self.live:
            assert 0<=h[u]<=self.H
            if h[u]:
                assert u in self.rows[(h[u]+k-1)//k] and q[u]>=14*d[u]
            value = 16*self.b*self.outside[u]
            for e,v,_ in self.inc[u]:
                if e in self.arcs:
                    assert v in self.live
                    value -= clip(h[u]-h[v],k)
                else:
                    value += 16*self.b
            assert value==q[u]<=16*d[u]
            mass += value
        for j,row in self.rows.items():
            assert row and self.vol[j]==sum(d[u] for u in row)
        z = self.stats
        assert mass>=0 and z['volume']==sum(d)-sum(d[u] for u in self.live)
        ports = 2*self.deleted+sum(self.outside)
        assert mass+13*z['volume']+16*(self.c-self.b)*z['boundary']<=16*self.b*ports
        assert z['up']+z['down']+self.energy()<=32*self.b*self.H*(ports+z['boundary'])
        if self.b==self.c:
            assert not z['down'] and not z['negative']
            assert 12*z['up']<=16*self.H*self.b*ports
