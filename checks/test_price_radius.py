"""Enumerate all bounded shifts and compare directional repair on small graphs."""
from itertools import product
from random import Random
from collections import Counter
from price_repair import radius_step,repair
from test_price_repair import small
from recursive_price import run


def run_checks():
    rng = Random(303)
    stats = Counter()
    for n in range(3,7):
        for _ in range(150):
            # Independent directed paths with a unit entrance or exit.
            d = rng.randrange(1,7)
            b = [d]+[0]*(n-2)+[-d]
            R = rng.randrange(2,7)
            arcs,price = [],[]
            for u in range(1,n-1):
                a,c = rng.randrange(1,6),rng.randrange(1,6)
                if rng.randrange(2):
                    c = 1
                else:
                    a = 1
                arcs.extend(((0,u,a),(u,n-1,c)))
                price.extend((rng.randrange(R+1),rng.randrange(1,R+1)))
            arcs.append((0,n-1,d))
            price.append(R+1)
            shortest = min(a+c for a,c in zip(price[::2],price[1::2]))
            shortest = min(shortest,R+1)
            step = radius_step(n,arcs,[0]*len(arcs),b,price,R,shortest)
            if step is not None:
                y,gain,count = step
                def value(z):
                    return d*z[0]-sum(c*max(0,z[u]-z[v]-w)
                                      for (u,v,c),w in zip(arcs,price))
                assert gain==value(y)
                assert gain==max(value(z+(0,)) for z in product(range(R+1),repeat=n-1))
                assert 0<count<=d
                stats['all_shifts'] += 1

    for n in range(2,9):
        for _ in range(100):
            a = [(rng.randrange(n),rng.randrange(n),rng.randrange(7))
                 for i in range(rng.randrange(1,4*n))]
            opt = min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                      for i in range(1,1<<(n-1),2))
            g = a+[(n-1,0,sum(w for _,_,w in a))]
            c = [rng.randint(1,128) for _ in g]
            c[-1]-=256*len(g)
            y = [-c[-1]]+[0]*(n-1)
            x,log = repair(n,g,c,1,y,1,small,batch=True,hard='series',radius=True)
            assert x[-1]==opt
            stats['cuts']+=1
            if n<=5:
                answer = run(n,a,rng,6,2,radius=True)
                assert answer is not None and answer[0]==opt
                stats['self']+=1
    print('price radius',sorted(stats.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run_checks()
