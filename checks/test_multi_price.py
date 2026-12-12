"""Compare bounded shifts with exhaustive search and final flows with cuts."""
from collections import Counter
from itertools import product
from random import Random
from multi_price import augment, bounded, certify, lift, prepare, tree_block
from price_repair import repair, minimum_defect
from deficit import div, mass
from recursive_price import run
from test_price_guards import build
from test_price_repair import small


def trees(rng,stats):
    for n in list(range(1,18))*100+[4000]:
        R = rng.randint(1,100)
        g = []
        for v in range(n):
            if v:
                u = v-1 if n>100 else rng.randrange(v)
                a,b = (u,v) if rng.randrange(2) else (v,u)
                g.append((a,b,1+rng.getrandbits(110),rng.randrange(121)))
            for _ in range(rng.randrange(1,5)):
                a,b = (n,v) if rng.randrange(2) else (v,n+1)
                g.append((a,b,1+rng.getrandbits(110),rng.randrange(121)))
        y,f = tree_block(n,n+1,g,R)
        certify(n,g,R,[y[i] for i in range(n+2)],f)
        stats['trees'] += 1


def boxes(rng,stats):
    for n in (3,4,5):
        for _ in range(70):
            b = [rng.randrange(1,4),rng.randrange(1,4),-1]+[0]*(n-3)
            b[-1] -= sum(b)
            rng.shuffle(b)
            res = [(*rng.sample(range(n),2),rng.randrange(1,6),rng.randrange(5))
                   for i in range(3*n)]
            g,_ = augment(n,res,b,False)
            limit = rng.randint(1,3)
            prep = prepare(n,g,limit,1)
            R = prep[-1]
            stats['restricted'] += int(R<limit)
            assert bounded(n,g,R,1,prep) is not None
            def value(y):
                return sum(z*t for z,t in zip(b,y))-sum(
                    c*max(0,y[u]-y[v]-w) for u,v,c,w in res)
            def box(center,radius):
                return product(*(range(z,z+radius+1) for z in center))
            base = [0]*n
            opt = max(map(value,box(base,limit)))
            y,f = bounded(n,g,limit,sum(abs(z) for z in b))
            assert value(y[:n])==opt
            F,penalty = certify(n,g,limit,y,f)
            d = sum(max(0,z) for z in b)
            assert opt==limit*d-penalty
            future = max(map(value,box(base,limit+1)))
            assert future==max(map(value,box(y[:n],1)))
            assert future-opt<=d-F
            doubled = [(u,v,c,2*w) for u,v,c,w in g]
            z,h = bounded(n,doubled,2*limit+1,sum(abs(z) for z in b))
            F,_ = certify(n,doubled,2*limit+1,z,h)
            assert value([t//2 for t in z[:n]])==opt and d-F==future-opt
            stats['boxes'] += 1
            pin,info = augment(n,res,b,True)
            lifted = lift(n,res,info,*bounded(n,pin,limit,sum(c for _,_,c,_ in res)))
            if lifted is None:
                stats['rejected'] += 1
            else:
                z,h = lifted
                certify(n,g,limit,z,h)
                assert value(z[:n])==opt
                stats['lifted'] += 1
    # Total sent equals d but the first source is overdrawn.
    b = [1,2,-3]
    res = [(0,2,3,1),(1,2,2,5)]
    pin,info = augment(3,res,b,True)
    assert lift(3,res,info,*bounded(3,pin,3,1)) is None
    # A shortest augmentation must be partially undone on the second path.
    g = [(4,0,1,0),(4,1,1,0),(0,2,1,1),(0,3,1,2),(1,2,1,2),
         (1,3,1,9),(2,5,1,0),(3,5,1,0)]
    assert bounded(4,g,10,1) is None
    assert bounded(4,g,10,2)[1]==[1,1,0,1,1,0,1,1]


def integrated(rng,stats):
    for n in range(2,10):
        for _ in range(100):
            a = [(rng.randrange(n),rng.randrange(n),rng.randrange(9))
                 for i in range(rng.randrange(1,5*n))]
            opt = min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                      for i in range(1,1<<(n-1),2))
            g = a+[(n-1,0,sum(w for _,_,w in a))]
            c = [rng.randint(1,32) for _ in g]
            c[-1]-=64*len(g)
            y = [-c[-1]]+[0]*(n-1)
            def audit(p,x,b):
                prices = [w-y[u]+y[v]-p[u]+p[v] for (u,v,_),w in zip(g,c)]
                free = [e for e,w in zip(g,prices) if not w]
                fixed = [cap if w<0 else 0 for (_,_,cap),w in zip(g,prices)]
                rem = [-z for z in div(n,g,fixed)]
                sol,_ = minimum_defect(rem,free,small)
                assert mass(b)==mass([z-a for z,a in zip(rem,div(n,free,sol))])
                stats['defects'] += 1
            x,log = repair(n,g,c,1,y,1,small,batch=True,hard='series',multi=2,audit=audit)
            assert x[-1]==opt
            stats['cuts'] += 1
            if n<=5:
                result = run(n,a,rng,8,2,multi=2)
                assert result is not None and result[0]==opt
                stats['self'] += 1
    for k in (4,8,16):
        for seed in (301,302):
            n,g,c,_,hub,_,_,h = build(k,seed)
            trace = []
            def audit(p,x,b):
                trace.append(p[hub])
            x,log = repair(n,g,c,1,[-c[-1]]+[0]*(n-1),1,small,batch=True,
                           hard='series',multi=1,audit=audit)
            assert x[-1]==2*k and trace[1]>=k*h
            stats['guards'] += 1
            stats['guard_max_steps'] = max(stats['guard_max_steps'],len(log)-1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    stats = Counter()
    rng = Random(304)
    trees(rng,stats)
    boxes(rng,stats)
    integrated(rng,stats)
    print('multi price',sorted(stats.items()))
