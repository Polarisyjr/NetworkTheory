"""M79. Sufficient closure for lifting a correction on only a few old rows."""
from heapq import heapify,heappop,heappush


class Influence:
    def __init__(self,inc,h,old):
        self.inc = inc
        self.old = old
        self.unit = 8*max(1,len(old))
        self.joint = [{} for _ in old]
        self.heap = [[] for _ in old]
        self.serial = 0
        for e,w in enumerate(h):
            self.change(e,w)

    def change(self,e,delta):
        if not delta:
            return
        self.serial += 1
        for i,_ in self.inc[e]:
            row = self.joint[i]
            heap = self.heap[i]
            for j,_ in self.inc[e]:
                if i==j:
                    continue
                v = row[j][0]+delta if j in row else delta
                w = self.old[j]
                key = (self.unit*v+w-1)//w
                row[j] = v,key,self.serial
                heappush(heap,(-key,j,self.serial))
            if len(heap)>2*len(row)+1:
                heap[:] = [(-key,j,t) for j,(_,key,t) in row.items()]
                heapify(heap)

    def peak(self,i,U,back):
        heap = self.heap[i]
        while heap:
            neg,j,t = heap[0]
            if t!=self.joint[i][j][2]:
                heappop(heap)
            elif j in U:
                back.append((i,heappop(heap)))
            else:
                return -neg,j
        return 0,None

    def stable(self,U):
        back = []
        try:
            return sum(self.peak(i,U,back)[0] for i in U)<=2*self.unit
        finally:
            for i,item in back:
                heappush(self.heap[i],item)

    def select(self,seeds,hot,limit=None):
        """Sum of per-row maxima <= 2 ensures safe leakage on omitted rows."""
        assert len(seeds)<=len(hot)
        if limit is not None and len(seeds)>limit:
            raise OverflowError('seed count')
        U = set(seeds)
        back = []
        try:
            while len(U)<len(hot):
                vals = [self.peak(i,U,back) for i in U]
                if sum(v for v,_ in vals)<=2*self.unit:
                    return U
                if limit is not None and len(U)>=limit:
                    raise OverflowError('closure size')
                U.add(max(vals,key=lambda x:x[0])[1])
            return set(hot)
        finally:
            for i,item in back:
                heappush(self.heap[i],item)
