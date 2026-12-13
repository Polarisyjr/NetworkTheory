"""Cross-check table contents, entire conflict masks, widths and grid lifts."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from curve_grid import cube
from curve_bridge import draw,lift
from curve_sieve import plan,parameters,solve
from test_curve_prefix_pack import verify
from test_curve_layered import candidate_list


def masks():
    for a,h,b in ((4,2,1),(5,3,1),(7,3,1),(9,4,1)):
        width,cuts = plan(a,h,b)
        N,k,p = 1<<a,1<<h,1<<b
        digits = [1 << (y-x) for x,y in zip(cuts,cuts[1:])]
        total = F(0)
        weight = [F(1,1 << sum(w for i,w in enumerate(width) if s>>i & 1))
                  for s in range(k)]
        assert sum(weight)==prod(1+F(1,1<<w) for w in width)
        for mask in range(1,(1<<k)-1):
            starts = [j for j in range(k) if mask>>j&1 and not mask>>((j-1)%k)&1]
            lengths = []
            fixed = set()
            for j in starts:
                t = 0
                while mask >> ((j+t)%k) & 1:
                    fixed.update(((j+t)%k,(j+t+1)%k))
                    t += 1
                lengths.append(t)
            # Count free vertex digits directly given a fixed shared subset.
            choices = 1
            gain = 1
            for i,r in enumerate(digits,1):
                aligned = set(range(0,k,1<<i))
                choices *= r**(len(set(range(k))-fixed-aligned)+int(not aligned&fixed))
                gain *= r**max(0,len(aligned&fixed)-1)
            choices *= (N>>cuts[-1])**(k-len(fixed))
            s,t = sum(lengths),len(starts)
            exact = F(choices*(N*p-1)**(k-s),N**(2*(k-s)))
            estimate = F(N*gain,N**t*p**s)
            bound = prod(weight[x] for x in lengths)*F(1,1<<(2*width[-1]*(t-1)))
            assert exact <= estimate <= bound
            total += exact
        print('masks',a,k,(1<<k)-2,'conflict mean',round(float(total),6))


def schedules():
    for h in range(2,10):
        for b in (1,2,3):
            for a in range((h+1)*b,(1<<h)*b+1):
                w,c = plan(a,h,b)
                assert c[-1]+2*w[-1]==a and w==sorted(w)
                assert b+sum(min(w[-1]-1,b<<i) for i in range(h))<a
    for a in list(range(12,4096))+[2**i for i in (12,16,20,32,64,128)]:
        h,b,(w,c) = parameters(a)
        assert 2**(h+b)<=a*a
        assert w[0]==b and w==sorted(w) and c==sorted(c)
        assert sum(w)+b==a and c[-1]+2*w[-1]==a
    print('integer schedules and minimal maximum widths OK')


def check(n,pairs,p,cuts,brute=False):
    k = 1<<len(cuts)
    found = []
    C,P,stats = solve(n,pairs,(p,cuts),found.append if brute else None)
    assert verify(pairs,C,k)=={e for path in P for e in path}
    assert stats[-1]==k*len(P)
    def good(path):
        return all(pairs[path[j-1]][1]==pairs[e][0] for j,e in enumerate(path)) and all(
            len({pairs[e][0]%(1<<c) for e in path[::1<<i]})==1
            for i,c in enumerate(cuts))
    assert all(good(path) for path in P)
    if brute:
        paths = [z for z in candidate_list(n,pairs,[p]*k) if good(z)]
        assert sorted(paths)==sorted(found)
        use = Counter(e for z in paths for e in z)
        assert {z for z in paths if all(use[e]==1 for e in z)}<=set(P)<=set(paths)
    return C,stats


if __name__=='__main__':
    for L in (3,4,6):
        n,edges = cube(L,L+123)
        N = 2*len(edges)
        pairs,walks = draw(n,edges,N*48,12,Random(123+L))
        C,stats = check(N,pairs,2,[0,1,2])
        cols = lift(edges,walks,C)
        assert any(cols)
        print('grid',N,*stats,'nonempty',sum(map(bool,cols)))
    assert solve(7,[(0,0),(2,3),(6,6)])[1] == [(0,),(2,)]
    assert solve(4096,[])[0]==[]
    schedules()
    masks()
    for seed in range(60):
        n = 1 << (2+seed%3)
        rng = Random(seed)
        cuts = [0,1,2] if seed%2 else [0,0,1]
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(16*n)]
        check(n,pairs,2,cuts,True)
    print('all witnesses agree on 60 small graphs')
    for a,h,b in ((6,3,1),(9,4,1),(12,4,2),(15,4,2)):
        n,k,p = 1<<a,1<<h,1<<b
        row,cuts = plan(a,h,b)
        rng = Random(555+a)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*p*k)]
        C,stats = check(n,pairs,p,cuts)
        print('iid',n,'width bits',row,'cuts',cuts,*stats)
