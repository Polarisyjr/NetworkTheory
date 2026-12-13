"""Dynamic heaviest prefix covering the excess over a fixed row budget."""
class Prefix:
    def __init__(self,ids,h):
        self.N = 1<<max(0,(len(ids)-1).bit_length())
        self.index = {e:i+self.N for i,e in enumerate(ids)}
        self.rest = sum(h[e] for e in ids)
        self.bound = 2*self.rest
        self.light = [None]*(2*self.N)
        self.heavy = [None]*(2*self.N)
        for e in ids:
            self.light[self.index[e]] = (h[e],e)
        for j in range(self.N-1,0,-1):
            self.merge(j)

    def merge(self,j):
        for a,op in ((self.light,max),(self.heavy,min)):
            x,y = a[2*j:2*j+2]
            a[j] = op(x,y) if x and y else x or y

    def put(self,key,big):
        j = self.index[key[1]]
        self.light[j],self.heavy[j] = (None,key) if big else (key,None)
        while j>1:
            j //= 2
            self.merge(j)

    def change(self,e,h):
        changed = set()
        def move(key,big):
            self.rest += -key[0] if big else key[0]
            self.put(key,big)
            changed.symmetric_difference_update((key[1],))
        j = self.index[e]
        if self.light[j]:
            self.rest += h-self.light[j][0]
            self.put((h,e),False)
        else:
            self.put((h,e),True)
        lo,hi = self.light[1],self.heavy[1]
        if hi and lo and lo>hi:
            move(hi,False)
            move(lo,True)
        if self.rest>self.bound:
            move(self.light[1],True)
        elif self.heavy[1] and self.rest+self.heavy[1][0]<=self.bound:
            move(self.heavy[1],False)
        assert len(changed)<=2
        assert self.rest<=self.bound
        assert not self.heavy[1] or self.rest+self.heavy[1][0]>self.bound
        return [(f,bool(self.heavy[self.index[f]])) for f in sorted(changed)]


class TopRows:
    def __init__(self,C,h):
        self.C = C
        ids = [[] for _ in C.parent[:-1]]
        for e,path in enumerate(C.inc):
            for j,_ in path:
                ids[j].append(e)
        self.rows = [Prefix(l,h) for l in ids]
        self.count = [0]*len(h)

    def change(self,e,h):
        delta = {}
        for j,_ in self.C.inc[e]:
            for f,big in self.rows[j].change(e,h):
                delta[f] = delta.get(f,0)+(1 if big else -1)
        flips = set()
        for f,v in delta.items():
            old = self.count[f]
            self.count[f] += v
            assert self.count[f]>=0
            if bool(self.count[f])!=bool(old):
                flips.add(f)
        return flips
