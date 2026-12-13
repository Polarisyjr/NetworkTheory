"""Check the trace charge and directed return paths with exact arithmetic."""
from collections import Counter
from fractions import Fraction as F
from random import Random
from curve_bridge import draw,pack,lift
from curve_bridge_reverse import extract
from curve_grid import cube


def check(edges,cols,h):
    output = extract(edges,cols,h)
    used = set()
    for cycle in output:
        assert 1<=len(cycle)<=h
        deg = Counter()
        for i in cycle:
            assert i not in used
            used.add(i)
            a,b,_ = edges[i]
            deg.update((a,b))
        assert all(w==2 for w in deg.values())
        if len(cycle)>2:
            for i,j in zip(cycle,cycle[1:]+cycle[:1]):
                assert len(set(edges[i][:2]) & set(edges[j][:2]))==1
    charge = Counter()
    trace = 0
    for c in cols:
        a = sum(map(abs,c.values()))
        b = sum(abs(w) for i,w in c.items() if i in used)
        assert h*(max(map(abs,c.values()),default=0)-b)<=a
        trace += sum(w*w for w in c.values())
        for i,w in c.items():
            charge[i] += abs(w)*a
    # For b_k=c_k, charge=G1 and trace=tr(H).
    unpaid = max(0,h*trace-sum(charge.values()))
    assert unpaid**2<=h*h*len(used)*sum(w*w for w in charge.values())
    return len(used)


def grid(L,seed,T):
    n,edges = cube(L,seed,True)
    m = len(edges)
    rng = Random(seed)
    cols = []
    for _ in range(5):
        pairs,paths = draw(n,edges,6*m,T,rng)
        cols.extend(lift(edges,paths,pack(2*m,pairs,12)))
    sizes = [check(edges,cols,h) for h in (3,8,32,256)]
    assert sizes[-1]>0
    print('side edges packed_at_3_8_32_256',L,m,*sizes)


def overlap():
    # The top edge can only return via the lighter branch after the first cycle.
    edges = [(0,1,1),(1,0,1),(1,2,1),(2,0,1),(1,3,1),(3,0,1)]
    cols = [{1:1,4:-1,5:-1},{0:F(5,7),1:F(1,7),2:F(4,7),3:F(4,7)}]
    assert extract(edges,cols,4)==[[1,5,4],[0,2,3]]
    assert check(edges,cols,4)==6
    assert check(edges,cols,3)==2
    assert check(edges,cols,2)==0
    assert check([(0,1,1),(0,1,1)],[{0:-1,1:1}],3)==2
    print('fractional reroute and sharp length threshold ok')


if __name__=='__main__':
    grid(3,126,21)
    grid(4,127,40)
    overlap()
