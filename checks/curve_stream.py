"""Forward samples with clipping and one-sided readback on a scale crossing."""
from math import ceil


class Stream:
    def __init__(self,root,y,g,k,bound,ratio=2):
        self.low = list(root)
        self.high = list(root)
        self.y,self.g = list(y),list(g)
        self.ratio = ratio
        self.seen = [0]*len(root)
        self.k,self.bound = k,bound
        self.calls = self.clips = 0
        self.reads = [0,0]

    def update(self,i,F,draw,root,new_root,readback):
        """root is the pre-action scale vector. Only slot i changes.
        draw(i) samples one row of the pre-action normalized projection column.
        readback(i,channel) reads the post-action scalar for that arc.
        """
        self.seen[i] += 1
        count = ceil(self.k*self.seen[i])
        self.calls += count
        self.g[i] += F*root[i]
        dirty = {i}
        for _ in range(count):
            j,x = draw(i)
            v = -x*F/count
            if abs(v)>self.bound:
                self.clips += 1
                v = max(-self.bound,min(self.bound,v))
            self.y[j] += v/root[j]
            self.g[j] += v*root[j]
            dirty.add(j)
        self.low[i] = min(self.low[i],new_root)
        self.high[i] = max(self.high[i],new_root)
        if new_root>self.low[i]*self.ratio:
            self.y[i] = readback(i,0)
            self.low[i] = new_root
            self.reads[0] += 1
        if new_root*self.ratio<self.high[i]:
            self.g[i] = readback(i,1)
            self.high[i] = new_root
            self.reads[1] += 1
        return dirty
