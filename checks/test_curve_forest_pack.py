"""Validate simple cycles, layer incidence, edge IDs, and grid lifts."""
from random import Random
from curve_forest_pack import pack
from curve_grid import cube
from curve_bridge import draw,lift


def check(n,pairs,d,shape=None):
    cycles,stats = pack(n,pairs,d,shape)
    a,b,k,_ = stats
    used = set()
    for c in cycles:
        assert sum(e>=len(pairs)//2 for e,s in c)==2
        assert len(c)<=2+4*b.bit_length()
        walk = []
        for e,s in c:
            assert e not in used and s in (-1,1)
            used.add(e)
            u,v = pairs[e][::s]
            if not walk:
                walk.append(u)
            assert walk[-1]==u
            walk.append(v)
        assert walk[-1]==walk[0] and len(set(walk))==len(c)
    assert len(cycles)<=k*a//2
    return cycles,len(used)


if __name__=='__main__':
    for L in (3,4,6):
        n,edges = cube(L,L+123)
        N = 2*len(edges)
        d = (N+1).bit_length()**2
        pairs,paths = draw(n,edges,N*d,12,Random(127+L))
        cycles,total = check(N,pairs,d)
        columns = lift(edges,paths,cycles)
        assert cycles and any(columns)
        print('grid',L,N,len(cycles),total,sum(map(bool,columns)))
    for n,d,shape in [(512,64,None),(2048,64,(4,4)),(8192,64,(4,7)),
                      (16384,64,None)]:
        rng = Random(128+n)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*d)]
        cycles,total = check(n,pairs,d,shape)
        assert cycles
        print('iid',n,d,shape,len(cycles),total,max(map(len,cycles)))
