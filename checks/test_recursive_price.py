"""Checks on the actual recursive interface. Never use a reference oracle to solve a child."""
from collections import Counter
from random import Random
from recursive_price import run
from test_price_repair import trap_data


def random_trials():
    rng = Random(294)
    stats = Counter()
    for n in range(2,11):
        for _ in range(40):
            a = [(rng.randrange(n),rng.randrange(n),rng.randrange(16))
                 for _ in range(rng.randint(n,4*n))]
            ans = run(n,a,rng,8,2,stats)
            if ans is None:
                stats['undecided']+=1
                continue
            opt = min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                      for i in range(1,1<<(n-1),2))
            assert ans[0]==opt
            stats['checked']+=1
    print('recursive random',sorted(stats.items()))


def controls():
    # The first draw forces a tie, subsequent (child) randomness is genuine
    # pseudorandom test data. No padding => reject the same child.
    class Tied:
        def __init__(self,n):
            self.left = n
            self.rng = Random(295)
        def getrandbits(self,k):
            self.left-=1
            return 0 if self.left>=0 else self.rng.getrandbits(k)
    base = [(0,1,3)]+[(1,2,1)]*3
    a = base+[(2,0,1)]*640
    stats = Counter()
    ans = run(3,a,Tied(len(a)+1),4,1,stats)
    assert ans and ans[0]==3 and stats['child']>0
    assert run(3,base,Tied(len(base)+1),4,1,stats) is None
    assert stats['oversize']>0
    print('recursive ties',sorted(stats.items()))
    rng = Random(296)
    data = []
    for k in (2,4,8,16):
        n,g,_,_,_ = trap_data(k,split='lanes')
        stats = Counter()
        ans = run(n,g[:-1],rng,2,1,stats)
        assert ans and ans[0]==2*k
        data.append((k,len(g),stats['max']))
    print('recursive lanes',data)
    from price_stress import matching
    n,g = matching(8,4,Random(297))
    stats = Counter()
    assert run(n,g,Random(299),1,1,stats) is None and stats['timeout']==1
    answer = run(n,g,Random(299),4,1,stats)
    assert answer is not None and stats['max']==4
    print('recursive budget guards',sorted(stats.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    random_trials()
    controls()
