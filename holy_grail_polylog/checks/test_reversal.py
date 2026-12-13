"""Full residual and early stopping checks for batch reversal."""
from random import Random
from reversal import solve
from test_cut_factors import cuts
from test_reference import comb,normalized
from test_scale_merge import fan
from reference import solve as per_arc


def snakes(heights,w=8):
    # One source, one sink, several disjoint arrays of gates.
    g = []
    cur = 2
    for h in heights:
        end = cur+2*w*h
        g.extend((0,cur+2*i) for i in range(w))
        for u in range(cur,end,2):
            g.append((u,u+1))
            if u+2<end:
                g.append((u+1,u+2))
            g.append((u+1,u+2*w if u+2*w<end else 1))
        cur = end
    K = normalized(cur,len(g))
    q,r = divmod(2*K,w*len(heights))
    assert r==0
    return cur,[(a,b,q) for a,b in g],K,q


def stress(k):
    n,g,K,q = snakes(range(1,k+1))
    value,x,cut,log = solve(n,g,0,1,target=K//2)
    assert value==K//2 and log[0]==(0,k*q)
    assert (len(log)-1)*7>=k
    return k,len(g),len(log)


def compare(k):
    n,g,K,h = comb(k)
    old = per_arc(n,g,0,1,K,[c for _,_,c in g])
    val,x,cut,log = solve(n,g,0,1,target=K//2)
    assert val==old.value==K//2
    assert [d for d,z in log]==[0,1]
    return k,len(old.phases),len(log)


def check(rng):
    paid = reverse = cases = 0
    for n in range(2,11):
        for _ in range(120):
            g = [(rng.randrange(n),rng.randrange(n),rng.randrange(8))
                 for _ in range(rng.randrange(6*n))]
            s,t = rng.sample(range(n),2)
            opt = cuts(n,g,s,t)
            stats = {}
            val,x,cut,log = solve(n,g,s,t,stats=stats)
            assert val==opt and s in cut and t not in cut
            paid += stats['paid']
            reverse += stats['restored']
            target = rng.randrange(opt+2)
            assert solve(n,g,s,t,target=target)[0]==min(opt,target)
            r = rng.randint(0,len(log))
            assert solve(n,g,s,t,budget=r)[3]==log[:r]
            cases += 1
    return cases,reverse,paid


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('cuts, reversals, surcharges',check(Random(310)))
    for h in range(1,37):
        n,g,K,q = snakes([h])
        log = solve(n,g,0,1,budget=2)[3]
        assert log[0]==(0,q) and log[1][0]==(8*h-1)//7
    n,g,_,_ = fan(16)
    assert solve(n,g,0,n-1)[3]==[(0,16)]
    print('comb k, per arc, per batch',[compare(k) for k in (8,16,32,64)])
    print('snakes k, arcs, phases',[stress(k) for k in (8,16,32,64)])
