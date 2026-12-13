"""M279–280. Exact finite table parameters from log2 S, before choosing depth."""
from math import isqrt


def ceil_ratio(x,y):
    return (x+y-1)//y


def up(x):
    return 1 << (x-1).bit_length()


def parameters(b):
    """M196 k and a sufficient P0. No giant S-vertex allocation."""
    assert isinstance(b,int) and b>=4
    c = up(b).bit_length()-1  # log2 C
    q = isqrt((23*b-1)//(4*c))+1
    log_k = c*q
    depth = ceil_ratio(b,log_k)
    h = 8*b+1
    rounds = 17*h*49152*(512*h)**2
    # Worst accepted phi=3/(16 rounds); gamma=3 phi/4.
    prune = ceil_ratio(64*rounds,3)
    eps_inv = up(16*depth)
    delta_inv = up(ceil_ratio(256*rounds*eps_inv,9))
    target = 131072*h*prune*delta_inv**2
    W = (34*b+6)*(b+1)
    P0 = up(546*target*W)
    return dict(q=q,log_k=log_k,depth=depth,h=h,rounds=rounds,prune=prune,
                eps_inv=eps_inv,delta_inv=delta_inv,target=target,W=W,P0=P0)
