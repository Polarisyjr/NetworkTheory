"""Check the single threshold reduction against independent cut enumeration."""
from random import Random
from walk_gap import threshold
from test_walk_pack import cut,check_flow

if __name__=='__main__':
    rng = Random(9412)
    total = calls = 0
    for n in range(2,9):
        for ratio in (1,2,7):
            for _ in range(4):
                arcs = [(u,v,1 << rng.randrange(9)) for u in range(n)
                        for v in range(n) if u!=v and rng.random()<.33]
                opt = cut(n,arcs)
                y,f,z,r = threshold(n,arcs,0,n-1,ratio,True)
                check_flow(n,arcs,y,f,z)
                assert f<=z*opt and 8*ratio*f>=opt
                total += 1
                calls += r
    print('single threshold vs all cuts',total,'oracle calls',calls)
