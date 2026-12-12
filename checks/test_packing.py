"""Boundary arithmetic and adaptive weight histories. Bounds, not RAM timings."""
from fractions import Fraction
from random import Random
from targets import inverse
from packing import parameters, up


def run():
    sizes = sorted(set(range(4,129))|{2**i+j for i in range(4,21) for j in (-1,0,1)})
    cases = nontrivial = 0
    for b in sizes:
        t = parameters(b)
        C = up(b)
        q = t['q']
        assert 4*(C.bit_length()-1)*(q-1)**2 < 23*b <= 4*(C.bit_length()-1)*q**2
        k = C**q
        D = t['depth']
        assert (D-1)*t['log_k']<b<=D*t['log_k']
        phi = Fraction(3,16*t['rounds'])
        assert (t['prune']-1)*phi<4<=t['prune']*phi
        eps,delta = Fraction(1,t['eps_inv']),Fraction(1,t['delta_inv'])
        assert eps<=Fraction(1,16*D)<2*eps
        assert delta<=3*eps*phi/16<2*delta
        P,T = t['P0'],t['target']
        assert t['W']==(34*b+6)*(b+1)
        assert 546*T*t['W']<=P<2*546*T*t['W']
        # Check the last incomplete window and both sides of rounding.
        for n in (2*k*P+1,3*k*P-1,3*k*P,3*k*P+1,9*k*P+1):
            j = n//(k*P)
            child = (n+k-1)//k
            B = child//3
            assert n<=4*k*B and P*j<=child
            v = 1+12*j
            assert 14*T*t['W']*v<=B and v<=B
            assert v+2*B<=child
            cases += 1
        if b<=4096:
            for degree in (1,T//2-1,T//2,T-1,T,T+1,4*T,1<<b):
                if degree>1<<(8*b):
                    continue
                inv = inverse(1<<(8*b),degree,t['prune'],delta)
                assert degree<=inv*T and inv&(inv-1)==0
                nontrivial += inv>1
    rng = Random(280)
    passes = 0
    for b in range(4,42):
        S = 2**b
        for _ in range(100):
            # One key, possibly a stale sample. Skip powers above the
            # current singleton bound, then multiply by a legal power.
            z = rng.randint(-b-2,32*b+1)
            weight = Fraction(2)**z
            assert weight>=Fraction(1,5*S)
            common = Fraction(1)
            for i in range(8):
                idx = 8*S*weight
                assert idx.denominator==1 and idx.numerator&(idx.numerator-1)==0
                assert 0<=idx.numerator.bit_length()-1<34*b+6
                passes += 1
                step = rng.randrange(7)
                if weight*2**step*common*128>4*S**33*127:
                    break
                common *= Fraction(128,127)
                weight *= 2**step
    print('packing sizes, rounding, sparse probabilities, band indices',
          len(sizes),cases,nontrivial,passes)
    print('log2 S, depth cap, log2 k, log2 P0',
          [(b,parameters(b)['depth'],parameters(b)['log_k'],parameters(b)['P0'].bit_length()-1)
           for b in (64,1024,16384,262144)])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
