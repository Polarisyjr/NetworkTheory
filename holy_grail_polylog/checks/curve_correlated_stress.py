"""Optional large joins. Never enumerate the four-record candidates."""
from curve_correlated import repeat
from random import Random
from test_curve_prefix_pack import verify


if __name__=='__main__':
    for n,d,sc in [(4096,48,[(10,16),(1,1)]),(8192,64,[(14,16),(2,8),(1,1)]),
                   (4096,128,[(30,16),(5,8),(1,1)])]:
        rng = Random(n)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*d)]
        for flag in (True,False):
            out,trace,leaves,cnt = repeat(n,pairs,sc,Random(n),flag)
            q = 2*4**(len(sc)-1)
            assert len(verify(pairs,out,q))==q*cnt
            print(n,d,'blind' if flag else 'joint',trace,leaves,cnt,q*cnt,flush=True)
