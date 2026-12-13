"""Paired searches with two price copies and exact distance repairs."""
from random import Random
from deficit import round_deficit
from test_walk_pack import cut,check_flow
from test_walk_waves import network
from walk_height import batch
from walk_meet import copies,exact,fraction,gates_before_tails
from walk_regions import Regions


def small():
    rng = Random(475245)
    bypass = 0
    for j in range(300):
        n = rng.randrange(2,10)
        a = [(rng.randrange(n),rng.randrange(n),rng.randint(1,24))
             for _ in range(rng.randrange(5*n+1))]
        opt = cut(n,a)
        pivots = [i for i in range(n-1) if rng.randrange(2)]
        if (n-1,0) in copies(n,a,0,n-1,pivots)[2]:
            bypass += 1
        for rule in (None,Regions):
            y,x,z,r = fraction(n,a,0,n-1,pivots,True,regions=rule)
            check_flow(n,a,y,x,z)
            assert x*16>=opt
            val,f,side,runs = exact(n,a,0,n-1,pivots,True,dynamic=rule is None,
                                    forward_first=bool(j%2))
            assert val==opt and 0 in side and n-1 not in side
            check_flow(n,a,f,val)
    print('all cuts with both trackers, bypasses',300,bypass)


def overlap():
    a = [(0,1,1),(1,2,1),(2,3,1),(3,1,1),(2,4,1)]
    arms,refs,starts = copies(5,a,0,4,[3])
    assert starts==[(3,8),(4,0)]
    y,x,z,stats,d,p = batch(10,arms,9,0,1,True,starts=starts,distances=True)
    both = [f for f,i in zip(y,refs) if i==1]
    assert len(both)==2 and min(both)>0 and sum(both)>x
    assert exact(5,a,0,4,[3],True)[0]==1
    print('shared original edge, cumulative flow and two loads',x,*both)


def reverse():
    a = [(0,1,1),(1,2,1),(2,3,1)]
    for u,v,start in ((0,2,4),(1,3,20)):
        path = [u]+list(range(start,start+16))+[v]
        a.extend((i,j,1) for i,j in zip(path,path[1:]))
    y,x,z,r = fraction(36,a,0,3,[1,2],True,regions=None)
    assert 0<x<=z
    f = round_deficit(36,a,y,z,[1,0,0,-1]+[0]*32)
    assert f[:3]==[1,1,1]
    value,final,side,runs = exact(36,a,0,3,[1,2],True)
    assert value==2 and final[1]==0 and len(runs)==2
    print('reverse repair, initial and final middle arc, max flow',f[1],final[1],value)


def report(tag,args,n,a,s,t,gates,opt):
    value,f,side,runs = exact(n,a,s,t,gates)
    assert s in side and t not in side
    if opt is not None:
        assert value==opt
    print(tag,*args,len(a),value,len(runs),
          *(sum(b[i] for row in runs for b in row) for i in (-2,-1)))


def grid(h,seed):
    n = h**3
    rng = Random(seed)
    a = [(i,i+d,1) for d in (1,h,h*h) for i in range(n)
         if (i//d)%h<h-1 and (not seed or rng.randrange(4))]
    a += [(n,i,1) for i in range(h*h)]+[(i,n+1,1) for i in range(n-h*h,n)]
    first = (h//2)*h*h
    report('middle face',(h,seed),n+2,a,n,n+1,range(first,first+h*h),None if seed else h*h)


if __name__=='__main__':
    overlap()
    reverse()
    small()
    for h in (3,4,6,8,10):
        for seed in (0,3):
            grid(h,seed)
    for k in (2,4,8):
        n,a,_,_,exits,_,_ = network(k,16*k)
        assert set(gates_before_tails(n,a,0,1))==set(exits)
        report('auto gates',(k,),n,a,0,1,None,k)
