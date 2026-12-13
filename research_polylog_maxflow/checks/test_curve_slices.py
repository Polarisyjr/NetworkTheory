"""Exact checks on each slice, including weighted proposal bounds."""
from fractions import Fraction as F
from curve_slices import Axis,add,identity,intervals,mul,transpose,diag
from random import Random


def integral(row,D,d):
    terms = intervals(row)
    assert [sum(a for a,l,r in terms if l<=k<=r) for k in range(len(row))]==row
    jumps = mul([row],D)[0]
    for j,delta in enumerate(jumps):
        assert abs(delta)==sum(abs(a*sum(x[j] for x in D[l:r+1])) for a,l,r in terms)
    return sum(abs(a) for a,l,r in terms),sum(abs(x)/y for x,y in zip(jumps,d))


def check(weights,wired):
    ax = Axis(weights,wired)
    d,D = ax.d,ax.D
    I = identity(len(ax.live))
    n = len(d)
    top = 1<<(int(max(d))*n).bit_length()
    steps = [0,1,2,8,top]+([None] if wired else [])
    total = count = 0
    for b in steps:
        k = ax.kernel(b)
        r = top if b is None else max(1,b)
        assert k.S==transpose(k.S)
        assert add(I,k.S,-1)==mul(D,k.R)
        norm = mul(diag(d),mul(k.J,diag([1/t for t in d])))
        assert norm==transpose(norm)
        assert min(map(min,norm))>=0
        for j,row in enumerate(k.R):
            mass,tv = integral(row,D,d)
            assert mass*d[j]<=2*r
            assert tv*d[j]==sum(abs(x) for x in add(identity(n),norm,-1)[j])
        for row in k.S:
            mass,tv = integral(row,D,d)
            assert mass==max(row)<=1
        for v,u in enumerate(ax.live):
            raw = [(p,max(d[min(u,j):max(u,j)],default=0))
                   for j,p in enumerate(transpose(k.P)[u]) if p]
            for j in range(n):
                assert abs(k.R[j][v])==sum(p for x,p in enumerate(transpose(k.P)[u])
                                              if min(u,x)<=j<max(u,x))
            for val in set(d):
                assert sum(p for p,m in raw if m>=val)*val<=2*r
        for i,events in enumerate(k.couplings):
            count += len(events)
            total += 1
            assert sum(a for a,u,v in events)==1
            for j in ax.vertices:
                assert sum(a for a,u,v in events if u==j)==k.P[j][i]
                assert sum(a for a,u,v in events if v==j)==k.P[j][i+1]
            for j in range(n):
                assert sum(a for a,u,v in events if u<=j<v)==k.J[j][i]
            for j in ax.live:
                assert sum(a for a,u,v in events if u!=v and j in (u,v))==abs(k.P[j][i]-k.P[j][i+1])
    return total,count


if __name__=='__main__':
    rng = Random(71)
    for n in (3,5,9):
        for wired in (False,True):
            tests = [[1]*n,[1<<16 if j==n//2 else 1 for j in range(n)],
                     [1<<rng.randrange(9) for j in range(n)]]
            sums = [check(d,wired) for d in tests]
            print('edges wired laws atoms',n,int(wired),*map(sum,zip(*sums)))
