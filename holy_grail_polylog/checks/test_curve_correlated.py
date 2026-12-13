"""Two-join coordination on identical inputs, including original-edge checks."""
from collections import Counter
from itertools import product
from random import Random
from curve_correlated import choose,prepare,finish,repeat,shape
from curve_bridge import draw,lift
from curve_grid import cube
from test_curve_prefix_pack import verify


def exact():
    K,f,r = 4,2,1
    S = K//(f*r)
    hit = Counter()
    for z in product(range(K),repeat=8):
        layers = [[(z[0]//S,z[1],0)],[(z[2],z[3],1)],
                  [(z[4],z[5],2)],[(z[6],z[7]//S,3)]]
        paths,_ = choose(layers,r,S,Random(1))
        ok = z[1]==z[2] and z[3]==z[4] and z[5]==z[6] and (
            z[0]//S==z[7]//S and z[0]//(r*S)==z[3]//(r*S))
        assert bool(paths)==ok
        if paths:
            hit[z[0]%S,z[7]%S] += 1
    assert sum(hit.values())*K**3*f*f*r==K**8
    assert len(hit)==S*S and len(set(hit.values()))==1
    for i in (12,128,256):
        n = 1<<(i+100)
        d = (i+101)**2
        u,f,r,S = shape(n,d,2,13)
        assert n//4<=u*f*r*S<=n//2
    print('wedge joins, outer suffix law and large integer layouts OK')


def compare(n,pairs,layout,rng,grid=None):
    u,f,r,S = layout
    data = prepare(n,pairs,layout)
    for blind in (True,False):
        paths,counts = choose(data[-1],r,S,rng,blind)
        assert len({e for row in paths for e in row})==4*len(paths)
        for a,b,c,d in paths:
            labels = data[1]
            assert labels[a][1]==labels[b][0] and labels[b][1]==labels[c][0]
            assert labels[c][1]==labels[d][0]
            assert labels[a][0]//S==labels[d][1]//S
            assert labels[a][0]//(r*S)==labels[b][1]//(r*S)
        cycles,stats = finish(pairs,data,paths,rng)
        used = verify(pairs,cycles,8*(1+2*u.bit_length()))
        assert sum(i>=len(pairs)//2 for i in used)==stats[1]*8
        if not blind:
            assert cycles
        print(n,u,'blind' if blind else 'joint',*counts,*stats,len(used))
        if grid:
            edges,walks = grid
            cols = lift(edges,walks,cycles)
            assert any(cols)
            print('grid nonempty',sum(map(bool,cols)))


if __name__=='__main__':
    exact()
    print('labels size mode wedges candidates paths buckets kept covered')
    for L in (3,4,6):
        n,edges = cube(L,L+123)
        N = 2*len(edges)
        rng = Random(123+L)
        pairs,walks = draw(n,edges,N*(N+1).bit_length()**2,12,rng)
        f,r = {3:(2,7),4:(2,2),6:(3,31)}[L]
        compare(N,pairs,(1,f,r,N//(f*r)),rng,(edges,walks))
    for n,d,u,f,r in [(2048,32,1,2,32),(8192,64,1,2,128),(8192,64,4,2,64)]:
        rng = Random(n)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*d)]
        S = n//((2 if u>1 else 1)*u*f*r)
        compare(n,pairs,(u,f,r,S),rng)
        del pairs
    for n,d,sc in [(512,64,[(14,32),(2,2),(1,1)]),(2048,64,[(12,256),(1,1)])]:
        rng = Random(n)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*d)]
        for blind in (True,False):
            out,trace,leaves,cnt = repeat(n,pairs,sc,Random(n),blind)
            q = 2*4**(len(sc)-1)
            assert len(verify(pairs,out,q))==q*cnt
            if not blind:
                assert cnt and all(row[0] for row in trace)
            print('blocks',n,'blind' if blind else 'joint',trace,leaves,cnt,q*cnt)
