"""Parameter bounds for M73. Never construct M parallel arcs or an M-bit integer."""
from fractions import Fraction as F
from random import Random


def exponents(N):
    assert N>=1<<30
    L = 4*(N+6)
    J = 4096*L*L
    d = N-(L*L-1).bit_length()
    b = d-18
    D = 1<<(N-d)
    assert 0<b<d<L and L*L<=D<2*L*L
    assert D<<19>=128*J and D<<18<128*J
    assert F(128,L*L)+F(4*L,J)<1
    assert 2*L<=1<<(L.bit_length()+1)
    upper = 20+2*L.bit_length()
    anchor = F(1)
    assert N//2>=16 and L-10>=L.bit_length()
    assert 3*65536<J
    for i in range(b,d+1):
        upper = 17+2*L.bit_length()+2*upper
        # covers f' + 3/J + delta
        assert upper<N//2
        anchor = anchor/2+F(4*(1<<(N-i)),J)+F(1,16384)
    assert anchor< F(1,20)
    assert F(16,15)*(F(1,20)+F(1,1024))<F(1,16)
    return L,upper,anchor


def local_steps(rng):
    # Test the barrier with the most adverse allowed perturbation.
    for _ in range(5000):
        S = rng.randint(1,10000)
        gap = F(rng.randint(0,100000),100)
        err = rng.randint(1,100)
        R = gap*S+2*err
        if R>4*err:
            assert R/(2*S)<gap
        A = rng.randint(1,100)
        c = rng.randint(0,100)
        x = rng.randint(-100,A+c)
        z = rng.randint(-200,min(A,x))
        assert z+(A-x)<=A and x-c<=A and z+c<=A+c


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for k in range(30,121):
        for n in [1<<k,(1<<(k+1))-1]:
            L,upper,anchor = exponents(n)
            if n==1<<30:
                print('N, L, final log bound, anchor upper',n,L,upper,float(anchor))
    local_steps(Random(73))
    print('OK: 182 grouped parameter checks, 5000 local barriers (no full run)')
