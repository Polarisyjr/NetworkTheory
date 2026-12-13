"""M102. Exact-grid outer algorithm with exhaustive cut oracle for tiny graphs."""
from tight_tree import rounding
from deficit import mass


def bounds(d,c):
    assert sum(d)==0 and all(w>=1 for _,_,w in c)
    z = max(16,len(c),len(d),mass(d),max(w for _,_,w in c))
    return (z-1).bit_length()


def exhaustive(d,c,J=8,raw_gap=None):
    b = bounds(d,c)
    B = 1<<b
    T = B**48
    floor = T//(B**32)
    n,m = len(d),len(c)
    y = [0]*n
    cuts = []
    for mask in range(1,1<<(n-1)):
        side = [i for i in range(n) if mask>>i&1]
        sign = [(e,((mask>>x)&1)-((mask>>v)&1)) for e,(x,v,_) in enumerate(c) if ((mask>>x)^(mask>>v))&1]
        cuts.append((side,sign,sum(d[i] for i in side)))
    # Full rereads after each step. No use of M98 or the random hierarchy.
    f = [0]*m
    w = [0]*m
    count = 0
    first,last = -4*b,8*b
    if raw_gap is not None:
        assert raw_gap >= 1 and raw_gap & (raw_gap-1) == 0
        first = -(max(w for _,_,w in c)*mass(d)).bit_length()
        last = (512*b*m-1).bit_length()-(raw_gap.bit_length()-1)
        assert -4*b <= first <= last <= 8*b
    for k in range(first,last+1):
        if sum(v*z for v,z in zip(d,y))<0:
            y = [0]*n
        scale = 1<<(48*b+k)
        for i in range(16384*J*J*b*m):
            for e,(v,u,z) in enumerate(c):
                slack = max(floor,z*T-y[v]+y[u])
                f[e] = T*T//slack
                assert f[e]>0
                w[e] = 1<<(f[e]-1).bit_length()
            best = None
            for side,sign,r in cuts:
                z = scale*r-sum(a*f[e] for e,a in sign)
                W = sum(w[e] for e,a in sign)
                if J*abs(z)>W and (best is None or abs(z)*best[0]>W*abs(best[1])):
                    best = W,z,side
            if best is None:
                break
            W,z,side = best
            amount = T*T//(8*J*W)
            assert amount>0
            for v in side:
                y[v] += amount if z>0 else -amount
            count += 1
        else:
            raise AssertionError('step limit')
    assert max(y[x]-y[v]-z*T for x,v,z in c)<=T//B**16
    if raw_gap is not None:
        return y,T,count,first,last
    # Multiply by 1/(1+B^-16). All costs are at least one.
    den = T*(B**16+1)
    z = rounding(d,[q*B**16 for q in y],den)
    assert all(z[x]-z[v]<=w for x,v,w in c)
    return z,count
