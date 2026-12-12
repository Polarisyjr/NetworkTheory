"""M96. Preserve local certificates with timestamps, without expanding chord flows."""
from bisect import bisect_right
from signed import Signed


class Stamped(Signed):
    def __init__(self,C,h,old,err,J,work,limit,degree):
        self.hist = [[(0,x)] for x in h]
        self.time = 0
        self.stamp = [0]*len(old)
        self.loss = [0]*len(old)
        super().__init__(C,h,old,err,J,work,limit,degree)

    def need(self,j):
        if len(self.together[j])>self.degree:
            return (-1,1)
        return tuple(s for s in (-1,1) if s*self.J*self.err[j]+2*self.total[j]>4*self.old[j])

    def expired(self,j):
        if not self.stamp[j]:
            return self.J*abs(self.err[j])>4*self.old[j]
        return self.loss[j]>2*self.old[j]

    def mark(self,j):
        if self.expired(j):
            self.pending[j] = None
            self.work.expired += 1

    def revoke(self,j):
        # The local inequality remains true on any subset until its allowance is spent.
        pass

    def contact(self,i,j,on):
        if on and self.stamp[i]!=self.stamp[j]:
            self.pending[i] = self.pending[j] = None
            self.work.joins += 1

    def refresh_group(self,U,stamp):
        for j in U:
            self.stamp[j] = stamp
            self.loss[j] = 0
            self.pending.pop(j,None)

    def trivial(self,U):
        self.work.visited += len(U)
        if all(self.J*abs(self.err[i])<=4*self.old[i] for i in U):
            self.refresh_group(U,0)
            return True
        return False

    def commit(self,U):
        self.time += 1
        self.refresh_group(U,self.time)
        self.work.saved += 1

    def price(self,e,x,stamp):
        k = bisect_right(self.hist[e],(stamp+1,))-1
        ref = self.hist[e][k][1]
        old = 2*self.initial[e]
        return max(0,max(0,ref-old)+self.J*abs(x-ref)-2*max(0,x-old))

    def change(self,B,e,old,new):
        if old==new:
            return
        self.time += 1
        self.hist[e].append((self.time,new))
        for j,_ in self.C.inc[e]:
            t = self.stamp[j]
            if t:
                self.loss[j] += self.price(e,new,t)-self.price(e,old,t)
                if not self.expired(j):
                    self.work.retained += 1
        super().change(B,e,old,new)

    def audit_valid(self):
        cost = [0]*len(self.old)
        for e,path in enumerate(self.C.inc):
            for j,_ in path:
                if self.stamp[j]:
                    cost[j] += self.price(e,self.hist[e][-1][1],self.stamp[j])
        assert cost==self.loss
        for i,neighbors in enumerate(self.adj):
            if self.expired(i):
                assert i in self.pending
            for j in neighbors:
                if self.stamp[i]!=self.stamp[j]:
                    assert i in self.pending or j in self.pending
