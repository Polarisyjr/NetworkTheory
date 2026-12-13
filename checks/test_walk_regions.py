"""Overlapping time intervals, nested block repairs, exact residual tests."""
from random import Random
from test_walk_pack import cut,check_flow
from test_walk_height import instance
from walk_height import run,batch,exact
from walk_regions import Regions,Plan


def small():
    rng = Random(5833)
    totals = [0]*5
    for j in range(320):
        n = rng.randrange(2,9)
        arcs = [(rng.randrange(n),rng.randrange(n),rng.randrange(1,16))
                for _ in range(rng.randrange(5*n+1))]
        if j%40==0:
            arcs.extend([(0,1,2**60),(1,n-1,2**51)])
        opt = cut(n,arcs)
        order = list(range(n))
        rng.shuffle(order)
        def arbitrary(n,arcs,s,t,audit):
            return Regions(n,arcs,s,t,audit,[order])
        method = arbitrary if j%2 else Regions
        val,x,side,runs = exact(n,arcs,0,n-1,True,regions=method)
        assert val==opt and 0 in side and n-1 not in side
        check_flow(n,arcs,x,val)
        for row in runs:
            for record in row:
                for z,entry in enumerate(record[7:]):
                    totals[z] += entry
        if opt:
            y,x,z,stats,d,p = batch(n,arcs,0,n-1,opt,True,regions=method)
            assert 8*x>=opt and d[0]*opt<=4*sum(c*w for (_,_,c),w in zip(arcs,p))
            check_flow(n,arcs,y,x,z)
    print('enumerated cuts, local repairs, paid, masked, work, root',320,*totals)


def grouping():
    rng = Random(580301)
    trials = 0
    for n in range(4,10):
        for _ in range(28):
            group = list(range(1,n-1))
            rng.shuffle(group)
            split = rng.randrange(1,n-2)
            rule = Plan([[0],group[:split],group[split:],[n-1]])
            a = [(rng.randrange(n),rng.randrange(n),rng.randrange(1,300))
                 for _ in range(3*n)]
            # Distinct tails, one shared head and a parallel arc.
            a += [(v,group[split],rng.randrange(1,1000))
                  for v in group[:split]+group[:1]]
            a.extend([(0,group[0],7),(group[split],n-1,6)])
            v,x,side,runs = exact(n,a,0,n-1,True,regions=rule)
            assert v==cut(n,a) and 0 in side and n-1 not in side
            check_flow(n,a,x,v)
            trials += 1
    print('seeded partitions vs all cuts',trials)


def cycles():
    rng = Random(1467)
    cost = paid = masked = roots = resets = 0
    for j in range(24):
        n = 10
        a = [(i,i+1,1) for i in range(n-1)]
        a += [(i+1,i,1) for i in range(1,n-2)]
        a += [(rng.randrange(n),rng.randrange(n),rng.randrange(1,5)) for _ in range(8)]
        prices = [rng.choice((1,1,2,4,8)) for _ in a]
        ledger = []
        def track(n,arcs,s,t,audit):
            layout = list(range(n))
            rng.shuffle(layout)
            r = Regions(n,arcs,s,t,audit,[layout])
            ledger.append(r)
            return r
        y,x,z,stats,d,p = run(n,a,0,n-1,2048,prices,True,regions=track)
        check_flow(n,a,y,x,z)
        assert d[0]==2048 and d[-1]==0
        assert all(d[u]<=d[v]+4*w for (u,v,_),w in zip(a,p))
        cost += ledger[0].cover
        paid += stats[6]
        masked += stats[7]
        roots += stats[9]
        resets += stats[5]
    assert cost>=paid>0 and masked and resets>roots>0
    print('random trees, paid, masked, greedy cover, repairs, root',24,paid,masked,cost,resets,roots)


def branches(k):
    n,a,p,expected = instance(k)
    y,x,z,stats,d,final = run(n,a,0,1,32*p[0],p,regions=Regions)
    assert x==sum(expected[i] for i,(_,v,_) in enumerate(a) if v==1)
    assert all(0<=f<=c*z for f,(_,_,c) in zip(y,a))
    assert stats[5] and stats[7] and stats[9]==0
    print('branches, arcs, stale, paid, masked, work, root',
          k,len(a),stats[2],*stats[6:])


def grid(h,seed):
    n = h**3
    rng = Random(seed)
    a = [(i,i+d,1) for d in (1,h,h*h) for i in range(n)
         if (i//d)%h<h-1 and (not seed or rng.randrange(4))]
    a += [(n,i,1) for i in range(h*h)]+[(i,n+1,1) for i in range(n-h*h,n)]
    val,x,side,runs = exact(n+2,a,n,n+1,regions=Regions)
    if not seed:
        assert val==h*h
    assert n in side and n+1 not in side
    print('face grid',h,seed,val,len(runs),
          *(sum(b[i] for row in runs for b in row) for i in (4,10,11)))


if __name__=='__main__':
    small()
    grouping()
    cycles()
    for k in (2,4,8,16,32,64):
        branches(k)
    for h in (3,4,6,8,10):
        for seed in (0,3):
            grid(h,seed)
