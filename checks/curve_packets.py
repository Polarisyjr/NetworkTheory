"""Column samples for the normalized cut projection. Sparse query, no row scan."""
from bisect import bisect_right
from math import ceil, sqrt
from statistics import median


class Walk:
    """Integer conductances. Static adjacency lists in this reference version."""
    def __init__(self,n,edges,length):
        self.edges = edges
        self.length = length
        self.arc = [[] for _ in range(n)]
        self.ends = [[] for _ in range(n)]
        for i,(a,b,w) in enumerate(edges):
            assert a!=b and type(w) is int and w>=1
            for v,u,sign in ((a,b,1),(b,a,-1)):
                row = self.ends[v]
                self.arc[v].append((i,u,sign))
                row.append((row[-1] if row else 0)+w)

    def incident(self,v,rng):
        row = self.ends[v]
        return self.arc[v][bisect_right(row,rng.randrange(row[-1]))]

    def draw(self,e,rng):
        a,b,w = self.edges[e]
        v,sign = (a,1) if rng.getrandbits(1) else (b,-1)
        for _ in range(rng.randrange(self.length)):
            if rng.getrandbits(1):
                v = self.incident(v,rng)[1]
        f,_,s = self.incident(v,rng)
        return f, self.length*sign*s*sqrt(w/self.edges[f][2])


def estimate(draw,x,budget,repetitions,rng):
    """'budget' multiplies squared input amplitude. Medians count missing zeros."""
    assert repetitions%2
    seen = {}
    samples = 0
    for r in range(repetitions):
        for e,a in x.items():
            count = ceil(budget*a*a)
            if not count:
                continue
            samples += count
            for _ in range(count):
                f,w = draw(e,rng)
                if f not in seen:
                    seen[f] = [0.]*repetitions
                seen[f][r] += a*w/count
    return {f:median(vals) for f,vals in seen.items()},samples
