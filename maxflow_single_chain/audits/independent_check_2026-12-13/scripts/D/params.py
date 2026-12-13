import math
def up(x):
    p=1
    while p<x: p*=2
    return p
def params(b):
    C=up(b); a=1
    while a*a*math.log2(C) < b: a+=1
    k_log=a*math.log2(C)
    # number of levels l <= a ; use l=a (worst case)
    l=a
    h=8*b+1
    t=17*h*49152*(512*h)**2
    bpr=-(-64*t//3)
    eps_inv=up(16*max(1,l))
    delta_inv=up(-(-256*t*eps_inv//9))
    T=131072*h*bpr*delta_inv**2
    W=(34*b+6)*(b+1)
    need=546*T*W
    P0=C**32
    L=8*bpr*delta_inv
    return dict(b=b,C=C,a=a,log2k=k_log,log2T=math.log2(T),log2need=math.log2(need),log2P0=32*math.log2(C),
                fits=P0>=need,k_ge_2P0=k_log>=1+32*math.log2(C),log2L=math.log2(L),
                T_over_C11=T/C**11)
for b in [64,256,1024,2048,4096,2**13,2**14,2**15,2**16,2**20]:
    r=params(b); print({k:(round(v,2) if isinstance(v,float) else v) for k,v in r.items()})
# tail bound arithmetic of targets.md sec 2
for N in [16,2**20,2**64]:
    h=math.ceil(math.log2(2*N))
    assert 3*N <= math.exp(2*h)
    assert math.log(N) - 254*h <= -253*h and -253*h <= -100*math.log(N)
print('tail arithmetic ok')
# eviction algebra: heights (13P+M<=32bDpr) and unit-prune (4M+3P<=8bDpr) both give delta*Delta*R<=8bD
for delta in [1.0, 0.5, 1e-3, 1e-9]:
    # 26 R <= 32b(D' + 2D'/delta) + 2R  with D'=D/Delta  -> delta*R <= (32/24) b D'(delta+2)
    assert (32/24)*(delta+2) <= 8
    # 6R <= 8b(D'+2D'/delta)+R/2 -> delta R <= (8/5.5) b D' (delta+2)
    assert (8/5.5)*(delta+2) <= 8
print('eviction algebra ok')
