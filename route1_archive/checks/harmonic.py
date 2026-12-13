"""M66. Reciprocal edge response with a fixed, sparse family of cuts.

The potential survives changes of family. Timers on all incident rows are
reset when the scale of an edge is recomputed. All comparisons are integer.
"""
from dataclasses import dataclass
from heapq import heapify, heappop, heappush

from math import isqrt


@dataclass
class Log:
    steps: int = 0
    reads: int = 0
    hits: int = 0
    peak: int = 0
    lag: tuple = (0,1)
    score: int = 0


class Potential:
    def __init__(self,n,arcs,s,t,K,J):
        assert s!=t and J>=1 and K>=1 and all(1<=c<=2*K for _,_,c in arcs)
        self.n, self.arcs = n, arcs
        self.s,self.t,self.K,self.J = s,t,K,J
        self.p = [0]*n
        self.active = {i for a,b,_ in arcs for i in (a,b)} | {s,t}
        self.m = len(arcs)
        self.R = (16*(self.m+1)*(2*K+1))**4
        self.T = 1 << (1024*J*self.R).bit_length()
        self.max_steps = 256*J*J*self.m*(2*K*self.R+1).bit_length()
        self.moves = 0

    def value(self,i,delta):
        T = self.T
        u = self.arcs[i][2]
        return (u*T*T)//(T+u*max(0,-delta))

    def current(self):
        return [self.value(i,self.p[a]-self.p[b]) for i,(a,b,_) in enumerate(self.arcs)]

    def run(self,C,*,log=None,audit=False,limit=None):
        """One sweep to relative row accuracy 1/J. None = incomplete."""
        if log is None:
            log = Log()
        T,J = self.T,self.J
        d = C.width
        start = self.current()
        inc = C.inc
        b = [0]*self.n
        b[self.s],b[self.t] = self.K*T,-self.K*T
        errors = C.targets(b)
        count = len(errors)
        step_sum,clock,weight = [0]*count,[0]*count,[0]*count
        heaps = [[] for _ in range(count)]
        version = [0]*self.m
        h = start.copy()
        if any(z<256*J for z in h):
            return None

        def schedule(i):
            # numerator of 1/(64 J d h_e), rounded up
            unit = 64*J*d*h[i]
            gap = (T*T+unit-1)//unit
            for j,_ in inc[i]:
                heap = heaps[j]
                heappush(heap,(clock[j]+gap,i,version[i]))
                if len(heap)>2*degree[j]+1:
                    heap[:] = [x for x in heap if x[2]==version[x[1]]]
                    heapify(heap)

        degree = [0]*count
        for i,path in enumerate(inc):
            for j,sgn in path:
                degree[j] += 1
                errors[j] -= sgn*h[i]
                weight[j] += h[i]
            schedule(i)
        squares = [0]*count
        for i,path in enumerate(inc):
            for j,_ in path:
                squares[j] += h[i]**2
        old = weight.copy()
        dirty = []
        queued = [False]*count

        def enqueue(j):
            if not queued[j] and 2*J*abs(errors[j])>weight[j]:
                queued[j] = True
                dirty.append(j)

        def read(i):
            a,b,_ = self.arcs[i]
            delta = self.p[a]-self.p[b]+sum(z*step_sum[j] for j,z in inc[i])
            log.reads += 1
            return self.value(i,delta)

        def commit():
            # Tree prefix sum gives the potential increment at each leaf.
            delta = step_sum+[0]
            for j in reversed(range(count)):
                delta[j] += delta[C.parent[j]]
            self.p = [z+v for z,v in zip(self.p,delta)]

        for j in range(count):
            enqueue(j)
        while dirty:
            j = dirty.pop()
            queued[j] = False
            if 2*J*abs(errors[j])<=weight[j]:
                continue
            if (not weight[j] or self.moves >= self.max_steps
                    or (limit is not None and log.steps>=limit)):
                commit()
                return None
            q = squares[j]
            step = min(T*T//(4*(isqrt(q-1)+1)),T*T*abs(errors[j])//(3*q))
            assert step>0
            step_sum[j] += step if errors[j]>0 else -step
            clock[j] += step
            log.score += step*abs(errors[j])
            log.steps += 1
            self.moves += 1
            heap = heaps[j]
            while heap and heap[0][0]<=clock[j]:
                _,i,v = heappop(heap)
                if v!=version[i]:
                    continue
                log.hits += 1
                z = read(i)
                if z<256*J:
                    commit()
                    return None
                delta = z-h[i]
                h[i] = z
                version[i] += 1
                for k,sign in inc[i]:
                    squares[k] += delta*(2*z-delta)
                    errors[k] -= sign*delta
                    weight[k] += delta
                    enqueue(k)
                schedule(i)
            enqueue(j)
            if audit:
                assert len(heap)<=2*degree[j]+1
                for i,z in enumerate(h):
                    assert abs(read(i)-z)*16*J<=z
        commit()
        span = max(self.p[i] for i in self.active)-min(self.p[i] for i in self.active)
        if span>T*self.R:
            return None
        out = self.current()
        log.reads += 2*self.m
        log.peak = span
        assert log.hits*T*T <= 128*J*J*d*log.score
        for i,path in enumerate(inc):
            for j,sign in path:
                errors[j] -= sign*(out[i]-h[i])
                weight[j] += out[i]-h[i]
        assert all(J*abs(r)<=w for r,w in zip(errors,weight))
        for r,w in zip(errors,old):
            if w and abs(r)*log.lag[1]>w*log.lag[0]:
                log.lag = abs(r),w
        return out
