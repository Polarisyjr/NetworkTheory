"""Three periodic impulse tables. Reflect a box and sample without scanning rows."""
from itertools import product
from random import Random
from bisect import bisect_right
from curve_packets import estimate
import numpy as np


class Box:
    def __init__(self,L):
        self.L = L
        n = 2*L
        symbol = sum((2-2*np.cos(2*np.pi*t/n)) for t in np.ogrid[:n,:n,:n])
        symbol[0,0,0] = 1.
        self.table = []
        self.cdf = []
        for d in range(3):
            b = np.zeros((n,)*3)
            b[0,0,0] = 1.
            b[tuple(int(j==d) for j in range(3))] = -1.
            u = np.fft.ifftn(np.fft.fftn(b)/symbol).real
            col = np.stack([u-np.roll(u,-1,j) for j in range(3)],axis=-1)
            self.table.append(col)
            self.cdf.append(np.abs(col).ravel().cumsum().tolist())

    def copies(self,e):
        v,d = e
        for signs in product((1,-1),repeat=3):
            w = tuple(a if s==1 else 2*self.L-1-a-int(i==d)
                      for i,(a,s) in enumerate(zip(v,signs)))
            yield (w,d),signs[d]

    def draw(self,e,rng):
        (v,d),sign = e
        C = self.cdf[d]
        key = bisect_right(C,rng.random()*C[-1])
        j = key%3
        n = self.L*2
        a = key//3
        diff = (a//n**2,a//n%n,a%n)
        w = tuple((u+t)%n for u,t in zip(v,diff))
        mult = 1 if self.table[d][diff+(j,)]>0 else -1
        return (w,j),mult*sign*C[-1]

    def query(self,x,rng):
        lifts = {(f,s):val for e,val in x.items() for f,s in self.copies(e)}
        y,count = estimate(self.draw,lifts,1024,9,rng)
        return {e:w for e,w in y.items() if max(e[0])<self.L
                and e[0][e[1]]<self.L-1 and abs(w)>.08},count


def test(L):
    B = Box(L)
    x = {((0,0,0),0):1.,((L-1,L-1,L-2),2):-.5,((1,0,1),1):.25}
    y,count = B.query(x,Random(L))
    # Only the audit constructs the dense box potential system.
    edges = [(v,j) for v in product(range(L),repeat=3)
             for j in range(3) if v[j]+1<L]
    D = np.zeros((L**3,len(edges)))
    def index(v):
        return (v[0]*L+v[1])*L+v[2]
    for e,(v,j) in enumerate(edges):
        D[index(v),e] = 1
        D[index(v)+L**(2-j),e] = -1
    h = D@np.array([x.get(e,0) for e in edges])
    p = np.linalg.solve((D@D.T)[:-1,:-1],h[:-1])
    truth = D[:-1].T@p
    folded = np.zeros((2*L,)*3+(3,))
    for e,w in x.items():
        for (v,d),s in B.copies(e):
            folded += w*s*np.roll(B.table[d],v,(0,1,2))
    assert max(abs(t-folded[v+(d,)]) for (v,d),t in zip(edges,truth))<1.e-10
    error = max(abs(t-y.get(e,0)) for e,t in zip(edges,truth))
    assert error<.16
    print(L,len(edges),round(B.cdf[0][-1],4),count,len(y),round(error,4))


if __name__ == '__main__':
    print('side edges column_mass samples reports max_error')
    for L in (4,6,8,10):
        test(L)
