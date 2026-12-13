import math
def params(b, Pexp=4):
    C = 1
    while C < b: C *= 2
    lc = int(math.log2(C))
    a = 1
    while a * a * lc < b: a += 1          # C^{a^2} >= S=2^b
    logk = a * lc
    # levels: n_1 <= S, build while n_i > k^2, n_{i+1}=ceil(n_i/k)
    l = 0; logn = b
    while logn > 2 * logk: l += 1; logn -= logk
    K = 128 * b
    logJ = math.ceil(math.log2(24) + l * math.log2(1 + 2 * 2.0 ** (Pexp * lc)))
    ok = (logJ <= b) and (logk >= 1 + 32 * lc) and (2 ** min(logk, 60) >= 4 * (K + 2) or logk > 60)
    return dict(b=b, C=C, a=a, l=l, logk=logk, logJ=logJ, runs_randomized=ok,
                ratio_k=logk / math.sqrt(b * math.log2(b)), ratio_J=logJ / math.sqrt(b * math.log2(b)))
for b in (64, 1024, 14336, 14337, 20000, 10**5, 10**6, 10**8, 10**10):
    print(params(b))
# first b passing all three tests
lo = None
for b in range(16, 40000):
    if params(b)['runs_randomized']: lo = b; break
print("first b with J<=S, k>=2P0, k>=4(K+2):", lo)
