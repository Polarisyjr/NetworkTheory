"""Integer boundaries for the alternative M196 schedule. No floating point."""
from math import isqrt


def installed(n, k, p, cap):
    child = (n+k-1)//k
    j = n//(k*p)
    buffer = child//3
    assert 2 <= j and n <= 2*k*p*j and p*j <= child
    assert 2*(cap+2)*child <= n and 6 <= child
    assert 3*buffer <= child and buffer <= n <= 4*k*buffer
    return child


def run(n, k, p, cap):
    assert p >= 3 and k >= 4*(cap+2)
    start, power, d = n, 1, 0
    while n > 2*k*p:
        n = installed(n, k, p, cap)
        power *= k
        d += 1
        assert (n-1)*power < start <= n*power
    assert d == 0 or 2*p < n <= 2*k*p
    return d


def schedule(b):
    # S=2**b, C=2**c. Check the exact minimum q without building S**23.
    c = (b-1).bit_length()
    C = 1 << c
    q = 1+isqrt((23*b-1)//(4*c))
    assert 4*c*(q-1)**2 < 23*b <= 4*c*q*q
    k, p = C**q, C**14
    assert k >= 2*p
    d = run(1 << b, k, p, 128*b)
    assert d <= (b+c*q-1)//(c*q)
    D, base = 4*(36*C+8), C+3
    P = 16*(48*D+256*D*base.bit_length()*(D+base-1))+8
    raw = 24*(1+2*P)**d
    J = 1 << (raw-1).bit_length()
    assert J//2 < raw <= J <= (1 << b)
    return q, d, J.bit_length()-1


if __name__ == '__main__':
    cases = 0
    for cap in [0, 1, 2, 7, 128]:
        for k in range(4*(cap+2), 4*(cap+2)+5):
            for p in range(3, 12):
                for n in range(2*k*p-1, 5*k*p+2):
                    assert (run(n, k, p, cap) > 0) == (n > 2*k*p)
                    cases += 1
    print('room cases', cases)
    for j in range(14, 20):
        print('log2 S around', 1 << j, [schedule((1 << j)+a) for a in [-1, 0, 1]])
