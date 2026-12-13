"""Numerical replay of the squared-excess contraction and its large exceptions."""
from math import sqrt
from test_barrier_chain import run
from barrier_grid import cube,simulate


class Report:
    def __init__(self):
        self.large = self.small = self.positive = self.steps = self.badsteps = 0
        self.peak = self.factor = 0.
        self.last = None

    def record(self,first,peak,energy,again):
        if first:
            self.last = None
            self.bad = False
            self.steps += 1
        if self.last is not None:
            assert energy<=self.last/3+1e-10,(energy,self.last)
            if self.last>1e-8:
                self.positive += 1
                self.factor = max(self.factor,energy/self.last)
        self.last = None
        if again:
            if peak<=.5:
                self.small += 1
                self.last = energy
            else:
                self.large += 1
                self.badsteps += int(not self.bad)
                self.bad = True
            self.peak = max(self.peak,peak)

    def chain(self,prefix,new,rows):
        radius = 1/128
        edge = sqrt(8)*radius+(1/(.5-radius)-1/(.5+radius))/sqrt(8)
        vals = [sqrt(8)*d+p/sqrt(8) for _,p,d in rows]
        self.record(prefix==0,max(vals,default=0.),
                    sum(max(x-edge,0.)**2 for x in vals),new>prefix)

    def grid(self,count,rounds,a,x,free,add):
        import numpy as np
        scale = np.hypot(1/a,1/(1-a))
        width = np.minimum(a,1-a)/64
        boundary = a+np.sign(x-a)*width
        grad = 1/(1-boundary)-1/boundary
        outside = np.maximum(0,np.abs(x-a)-width)
        slope = np.hypot(1/boundary,1/(1-boundary))**2
        excess = outside*(scale+slope/scale)
        edge = width*scale+np.abs(grad-1/(1-a)+1/a)/scale
        self.record(rounds==1,np.max((edge+excess)[add],initial=0.),
                    np.dot(excess[~free],excess[~free]),np.any(add))

    def data(self):
        return self.steps,self.small,self.large,self.badsteps,self.positive,round(self.peak,6),round(self.factor,8)


if __name__=='__main__':
    print('family size faces delta value steps mild severe steps_with_severe nonzero max_w max_mild_ratio')
    for h in (32,128,512):
        r = Report()
        run(h,visit=r.chain)
        print('chain',h,'- 1/4096 -',*r.data(),flush=True)
    for L in (3,4,5):
        for face in (False,True):
            n,g = cube(L,123+L,face)
            for delta in (1/32,1/8):
                r = Report()
                data = simulate(n,g,delta,visit_trial=r.grid)
                print('grid',L,int(face),delta,data[2],*r.data(),flush=True)
