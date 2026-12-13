"""Exact path moments and an adaptive sparse simulation on a weighted cycle."""
from fractions import Fraction as F
from random import Random
from curve_duplex import estimate


def test(n):
    # Cycle projection with one high resistance. V has nonuniform column sums.
    u = [1]*(n-1)+[n]
    s = sum(x*x for x in u)
    v = [F(x*x,s) for x in u]
    weights = [1+n*x for x in v]
    assert sum(weights)==2*n
    assert all(2*w>=sum(weights)*p for w,p in zip(weights,v))
    def sample(i,rng):
        q = rng.randrange(s)
        j = min(n-1,q)
        return j,u[i]/u[j]
    J = 7
    def solve(e,b):
        gain = sum(a*x for a,x in zip(u,b))/(s+sum(a*a*d for a,d in zip(u,e)))
        return [gain*x for x in u]

    def moments(e):
        # For degree j, Q(-EQ)^j is Q times the signed scalar to power j.
        # Summing squared amplitudes over intermediate states gives V times
        # (sum_i v_i e_i^2)^j. Divide by degree selection probabilities.
        mean = -sum(p*d for p,d in zip(v,e))
        sq = sum(p*d*d for p,d in zip(v,e))
        f = sum(mean**j for j in range(J))
        z = sum(sq**j*2**(j+1)*(1-F(1,2**J)) for j in range(J))
        assert z<=4 and all(n*q*z<=8*w for q,w in zip(v,weights))
        return f,z

    rng = Random(123)
    h = [F((-1)**i,4) for i in range(n)]
    b = [F(1,3)]*n
    left = [F(0)]*n
    previous = 0
    path_sum = rev_sum = 0
    for turn in range(8):
        index = (turn+previous)%n
        right = left[:]
        right[index] = F((-1)**turn,8)
        dt = F(1,16)
        patch = {index:F((-1)**turn,4), (index+1)%n:F(1,32)}
        br = [a+dt*d+patch.get(i,0) for i,(a,d) in enumerate(zip(b,h))]
        y = solve(left,b)
        t = solve(right,br)
        true = [x-z for x,z in zip(t,y)]
        exact_load = [patch.get(i,0)-(right[i]-left[i])*y[i]+dt*h[i] for i in range(n)]
        assert solve(right,exact_load)==true
        ml,sl = moments(left)
        mr,sr = moments(right)
        means = [a*ml*sum(j*q for j,q in zip(u,b))/s for a in u]
        expected = [F(0)]*n
        second = [F(0)]*n
        for i,j in patch.items():
            d = right[i]-left[i]
            force = j-d*means[i]
            square = j*j-2*j*d*means[i]+d*d*sl*v[i]*sum(x*x for x in b)
            assert force**2<=square<=2*j*j+16*d*d*weights[i]
            for k in range(n):
                expected[k] += mr*u[k]*u[i]*force/s
                second[k] += square*sr*v[i]/(j*j+d*d*weights[i])
        for k in range(n):
            expected[k] += mr*u[k]*dt*sum(j*q for j,q in zip(u,h))/s
            assert second[k]<=64
            assert abs(expected[k]-true[k])<F(1,10**5)
        approx,a,c = estimate(sample,n,left,right,b.__getitem__,patch,h.__getitem__,
                              dt,weights,J,2048,7,rng)
        assert max(abs(approx.get(i,0)-q) for i,q in enumerate(true))<.1
        previous = max(approx,key=lambda i:abs(approx[i]))
        path_sum += a
        rev_sum += c
        left,b = right,br
    print('arcs windows forward reverse',n,8,path_sum,rev_sum)


if __name__=='__main__':
    for n in (4,11):
        test(n)
