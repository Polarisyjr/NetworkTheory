"""M165–169. Inverse sampling probability for the frozen block."""
from fractions import Fraction


def inverse(N, degree, b, delta):
    assert 16 <= N and 0 < degree <= N and b >= 1 and 0 < delta <= 1
    h = (2*N-1).bit_length()
    need = 65536*h*b/Fraction(delta)**2
    return 1 << max(0, (degree//need).bit_length()-1)
