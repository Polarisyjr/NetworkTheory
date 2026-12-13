"""A single chord defeats both threshold sweeps but costs less than one unit."""
from collections import Counter
from random import Random
from test_cut_factors import cuts
from budget_fill import solve
from budget_shore import thresholds,solve as strict


def chord(k,count):
    n = 2*k+2
    g = [(0,2+i,1) for i in range(k)]
    g += [(2+i,2+k+(i+j)%k,1) for i in range(k) for j in range(2)]
    g += [(2+3*i,2+k+(3*i+2)%k,1) for i in range(count)]
    g += [(2+k+i,1,1) for i in range(k)]
    if count==1:
        for e,s,t in [(g,0,1),([(v,u,c) for u,v,c in g],1,0)]:
            assert set(thresholds(n,e,s,t,k)[0][2:])=={2}
        info = {}
        assert strict(n,g,0,1,stats=info)[0]==k and not info['stages']
    info = {}
    assert solve(n,g,0,1,stats=info,repair=count)[0]==k
    assert info['initial']>=k-count//3 and not info['fallback']
    if count==1:
        num,Q = info['dyadic']
        assert (k-1)*Q<num<k*Q and info['initial']==k
    return k,count,info['initial'],info['patch']


def random_cases():
    rng = Random(321)
    total = Counter()
    for i in range(1200):
        n = rng.randint(2,10)
        s,t = rng.sample(range(n),2)
        g = [(rng.randrange(n),rng.randrange(n),rng.randrange(10))
             for _ in range(rng.randrange(7*n))]
        info = {}
        val,x,S = solve(n,g,s,t,stats=info,repair=i%10)
        assert val==cuts(n,g,s,t)
        if info['fallback']:
            total['fallback'] += 1
        elif info['patch']:
            total['augmented'] += 1
        else:
            total['no augmentation'] += 1
    return sorted(total.items())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('1200 cut checks',random_cases())
    print('width, chords, rounded initial, extra phases',
          [chord(k,j) for k,j in ((4,1),(15,1),(512,1),(512,8),(512,31))])
