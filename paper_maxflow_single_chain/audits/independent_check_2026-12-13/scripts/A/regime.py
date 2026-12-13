from fractions import Fraction as Fr
import math
def pow2_floor(x):  # largest power of two <= x (x rational >0)
    e = math.floor(math.log2(x))
    while Fr(2)**e > x: e -= 1
    while Fr(2)**(e+1) <= x: e += 1
    return Fr(2)**e
for logC in range(3, 14):
    C = 2**logC
    for b in (C//2+1, C):
        h = 8*b+1                      # h_* = ceil(log2(2 N_*)), N_* = S^8 = 2^(8b)
        t = 17*h*49152*(512*h)**2
        l = 1
        eps = pow2_floor(Fr(1, 16*max(1, l)))
        delta = pow2_floor(9*eps/(256*t))
        Tp = 131072*h*math.ceil(Fr(64*t, 3))/delta**2
        need = 14*Tp*13*(34*b+6)*(b+1)*3       # must be <= P0 = C^32 (using v_i<=13 j_i, B_i>=j_i P0/3)
        print(f"C=2^{logC} b={b}: log2(need)={math.log2(need):.1f}  log2(P0)={32*logC}  fits={need <= C**32}  1/phi_max=16t/3~2^{math.log2(16*t/3):.1f}")
