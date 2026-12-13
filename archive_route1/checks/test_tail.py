"""A static point with high excess. No assertion of reachability by a sweep."""
from fractions import Fraction as F
from math import isqrt
from contract import horizon


def check(k):
    m = k+2
    K = 1 << (32*(m+3)-1).bit_length()
    L = horizon(m)
    J = 64*L*(64*L)
    # In order: st, anchor, k copies of sv, vt. Group equal edges.
    p_s,p_v,p_t = -F(1,8*K),F(1,16),F(0)
    rows = [(1,2*K,p_s-p_t),(1,K,p_t-p_s),(k,2*K,p_s-p_v),(1,1,p_v-p_t)]
    r = 16*L*(isqrt(m-1)+1)  # Only affects the already capped anchor.
    x = []
    dual = 0
    for i,(count,h,z) in enumerate(rows):
        w = F(h,r) if i==1 else h
        v = min(h,max(F(h,2),h+w*w*z))
        dual += count*((F(h,2)-v)*z+F((v-h)**2,2*w*w))
        x.append(v)
    assert x==[F(3*K,2),K,K,1] and dual>0
    assert J<=2*K
    excess = k*((p_v-p_s)*2*K-F(1,2))
    assert excess > 1700*L*m
    return K,L,excess


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('k, K, L, excess',1<<26,*check(1<<26))
