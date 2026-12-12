"""Check the bypass identity, contracted imbalances and repair budgets."""
from random import Random
import hall_split as hs
from pivot import solve
from test_cut_factors import cuts
from test_scale_merge import fan


def random_graphs():
    rng = Random(71415)
    batches = imbalance = partial = rejected = gains = 0
    for i in range(4200):
        n = rng.randint(2,9)
        g = [(rng.randrange(n),rng.randrange(n),rng.randrange(12))
             for _ in range(rng.randrange(n*7))]
        s,t = rng.sample(range(n),2)
        if i%70==0:
            g = [(u,v,c<<90) for u,v,c in g]
        opt = cuts(n,g,s,t)
        d = {}
        opts = dict(probe=i%4,trials=i%3,batches=(2,3,4,5,6),power=i%5,
                    reuse=i%7!=0,depth=i%9,shell=i%2==1)
        assert solve(n,g,s,t,stats=d,**opts)[0]==opt
        batches += d['batches']
        imbalance += int(d['imbalance']>0)
        partial += int(d['imbalance']>d['correction']>0)
        rejected += d['overlap']
        if i<1200:
            h = {}
            assert hs.solve(n,g,s,t,junction=opts,prior=i%2,stats=h,
                            probe=i%3,broad=i%5!=0)[0]==opt
            gains += int(h['pivot_gain']>0)
    assert min(batches,imbalance,partial,rejected,gains)>0
    print('direct, batched nodes, imbalance cases, partial, over budget',
          4200,batches,imbalance,partial,rejected)
    print('Hall integration, positive gains',1200,gains)


def seven(k):
    # Source last. The second chain to w shares its first vertex across groups.
    g = []
    n = 2
    for j in range(k):
        x,a,y,b,v,w,u,r = range(n,n+8)
        n += 8
        g.extend((-1,i,1) for i in (x,a,y,b))
        g.extend((i,0,1) for i in (v,w,u,r))
        for i,(left,right) in enumerate(zip([x,y,b,a,y,x,a],[v,v,v,w,w,u,r])):
            common = i==4
            p = [left]+([1] if common else [])+list(range(n,n+7*k+2*j-int(common)))+[right]
            n += len(p)-2-int(common)
            g.extend((p1,p2,1) for p1,p2 in zip(p,p[1:]))
    p = [-1,*range(n,n+6*k-1),0]
    n += len(p)-2
    g.extend((u,w,1) for u,w in zip(p,p[1:]))
    return n+1,[(n if u<0 else u,w,c) for u,w,c in g]


def junctions():
    for k in (3,5,8):
        n,g = seven(k)
        traces = []
        for option in (None,{}):
            d,log = {},[]
            assert hs.solve(n,g,n-1,0,stats=d,prior=True,junction=option,
                            trace=lambda *r:log.append(r))[0]==4*k+1
            assert d['prior_hits']==len(log)==1 and d['broad_gain']==k
            assert log[0][2]*2==n and log[0][3]==3*k
            traces.append(log[0])
        assert traces[0][:-1]==traces[1][:-1] and traces[0][-1]==k
        p = d['pivot']
        assert d['pivot_gain']==k and p['splits']==3 and p['tail']==2*k
        assert p['weighted']<=4*(n+len(g))
        print('seven chains, root phases, splits, local work',
              k,traces[0][-1],p['splits'],p['weighted'])


def bank(k,many=True):
    g = []
    n = 4
    def path(u,v,w,d):
        nonlocal n
        p = [u,*range(n,n+d),v]
        n += d
        g.extend((a,b,w) for a,b in zip(p,p[1:]))
    for i in range(k):
        for v in [1,2]:
            path(0,v,2,k+i)
    g += [(1,3,k),(2,3,3*k)]
    if many:
        for i in range(k):
            path(1,2,1,k+i)
    else:
        g.append((1,2,k//2))
    return n,g


def clash(k):
    n=4
    g = [(1,3,k//2),(2,3,k)]
    for j in range(k):
        x=n
        n+=1
        g.append((0,x,1))
        for v in (1,2):
            path = [x,*range(n,n+k+j+v),v]
            n+=len(path)-2
            g.extend((u,w,1) for u,w in zip(path,path[1:]))
    return n,g


def examples():
    for k in (8,16,32):
        n,g = bank(k)
        a,b,c = {},{},{}
        for d,opts in [(a,{}),(b,dict(batches=(2,),reuse=False)),(c,dict(batches=(2,)))]:
            assert solve(n,g,0,3,stats=d,**opts)[0]==4*k
        assert a['tail']>=k-2 and b['correction_phases']==k
        assert c['correction']==k and c['reused']==1 and not c['correction_phases']
        print('two hubs, fallback, flat correction, recursive correction',
              k,a['tail'],b['correction_phases'],c['correction_phases'])
        n,g = bank(k,False)
        d = {}
        assert solve(n,g,0,3,batches=(2,),stats=d)[0]==3*k+k//2
        assert d['imbalance']==k and d['correction']==k//2
        n,g = clash(k)
        a,b = {},{}
        for d,p in [(a,0),(b,4)]:
            assert solve(n,g,0,3,stats=d,batches=(2,),power=p)[0]==k
            assert d['imbalance']==d['correction']==k//2
        assert a['overlap']==b['reused']==1 and a['correction_phases']==k
        assert not b['correction_phases'] and b['weighted']<=5*(n+len(g))
        print('overlap, unweighted phases, weighted fallback work',
              k,a['correction_phases'],b['weighted'])
        n,g,_,_ = fan(k)
        d = {}
        assert solve(n,g,0,n-1,batches=(2,4),stats=d)[0]==k
        assert d['tail']>=k-2 and d['splits']==0
        Random(726+k).shuffle(g)
        e = {}
        assert solve(n,g,0,n-1,batches=(2,4),shell=True,stats=e)[0]==k
        assert e['shells']==2 and e['correction_phases']==0 and e['weighted']<=4*(n+len(g))
        print('fan, rejections, tail, layers, early corrections',k,d['rejected'],
              d['tail'],e['shells'],e['early'])


if __name__=='__main__':
    random_graphs()
    junctions()
    examples()
