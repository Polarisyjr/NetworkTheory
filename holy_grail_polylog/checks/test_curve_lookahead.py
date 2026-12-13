"""Window bookkeeping with overlapping alternatives and an exact leakage test."""
from collections import Counter
from fractions import Fraction as F
from itertools import product,permutations


def budgets():
    for h in range(1,40):
        for L in range(1,h+1):
            paid = []
            P = 0
            for a in range(1,L+1):
                j = 0
                for i in range(a,h+1,L):
                    assert j==max(0,i-L)
                    paid.append(i)
                    P += (1<<(i-j))-1
                    j = i
                P += (1<<(h-j))-1
            assert sorted(paid)==list(range(1,h+1))
            assert h<=P<=h*((1<<L)-1)
            if L==1:
                assert P==h
            if L==2:
                assert P==3*h-1
    print("residue windows and terminal boundary OK")


def joint():
    # A two-step join has opened both internal ports and both coarse
    # prefixes. Correlate the remaining digits with unequal probabilities.
    # They have uniform marginals, but maximum conditional probability 3/4.
    total = Counter()
    for x,y in product(range(4),repeat=2):
        if x//2!=y//2:
            continue
        total[x,y] = 3 if x==y else 1
    assert all(sum(total[x,y] for y in range(4))==4 for x in range(4))
    lookup = max(F(total[x,y],sum(total[a,y] for a in range(4)))
                 for x,y in total)
    hit = F(sum(total[x,x] for x in range(4)),sum(total.values()))
    assert hit==lookup==F(3,4)>F(1,2)
    print('conditional hit',hit)


def copies():
    # Records here are represented by lists of primitive endpoint pairs.
    # Two records share the first edge. No accepted chain may reuse it.
    rows = [((0,1),),((0,1),(2,3)),((4,5),),((6,7),)]
    valid = rejected = 0
    for k in range(1,4):
        for ids in permutations(range(len(rows)),k):
            seq = sum((rows[i] for i in ids),())
            if len(set(seq))<len(seq):
                rejected += 1
                continue
            x,y = seq[0][0],seq[-1][1]
            assert x!=y
            # Condition on every other primitive variable. Test all
            # capacity cutoffs and the extra unit of slack in (2).
            for z in product(range(2),repeat=8):
                if z[x] or any(z[v]!=z[w] for (_,v),(w,_) in zip(seq,seq[1:])):
                    continue
                for b in range(3,9):
                    hit = denom = 0
                    for digit in range(2):
                        t = list(z)
                        t[x] = digit
                        peak = max(sum(t),8-sum(t))
                        hit += int(peak<=b and digit==t[y])
                        denom += int(peak<=b+1)
                    assert 2*hit<=denom
                    valid += 1
    assert valid and rejected
    print('conditional cutoff comparisons',valid,'excluded shared chains',rejected)


if __name__=='__main__':
    budgets()
    joint()
    copies()
