"""M183-184. Check witnesses and compare against all small cuts."""
from itertools import combinations, product
from random import Random
from terminal import demand_cut, verify


def trial(g,edges,J,num,den,small=True):
    ans = demand_cut(g,edges,J,num,den,audit=True)
    verify(g,edges,J,ans,num,den)
    if small:
        slack = max(J*den*sum(g[u] for u in S) -
                    num*sum(w for u,v,w in edges.values() if (u in S)!=(v in S))
                    for k in range(len(g)+1) for S in combinations(g,k))
        assert (ans[0] is None)==(slack<=0)
    return ans


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    count = [0,0]
    for weights in product(range(3),repeat=4):
        E = {i:(u,v,w) for i,((u,v),w) in enumerate(zip(
            [(0,1),(1,2),(2,0),(1,0)],weights))}
        E[4] = 2,2,100
        for x,y in product(range(-2,3),repeat=2):
            for J,a,b in [(1,1,1),(2,3,2)]:
                side,_,_ = trial({0:x,1:y,2:-x-y},E,J,a,b)
                count[side is not None] += 1
    # The second path must undo the central arc of the first path.
    E = dict(enumerate([(0,1,1),(0,2,1),(1,3,1),(1,4,1),(2,3,1),(3,5,1),(4,5,1)]))
    large = 1<<100
    ans = trial({0:2,1:0,2:0,3:0,4:0,5:-2},E,large,large,1)
    assert ans[0] is None and ans[1][2]==0 and ans[2]==2
    rng = Random(183)
    totals = [0,0]
    for k in range(32):
        n = 64
        E = {i:(rng.randrange(n),rng.randrange(n),rng.randrange(128)) for i in range(384)}
        g = {u:rng.randrange(-32,33) for u in range(n-1)}
        g[n-1] = -sum(g.values())
        s,_,r = trial(g,E,1 if k%2 else 16,3,2,False)
        totals[s is not None] += r
    assert all(count) and all(totals)
    print('small feasible, violated; large augmentations by outcome',count,totals)
