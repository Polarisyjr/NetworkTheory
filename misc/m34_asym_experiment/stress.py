"""End-to-end scale attempts. No optimal value is passed to solve."""
from random import Random
from m34 import check, solve, reference
from center import center_oracle
from ladder import double, unpaired
from chains import chain_oracle, compress, expand


def paired(k,wide=False):
    if not wide:
        n, ed = double(k)
    else:
        # Each positive i uses two lanes per intermediate layer,
        # a single port at each end, and a unit entrance to the corridor.
        nxt = k+1
        ed = [(0,1,1)]
        for i in range(1,k):
            prev = [0]
            for width in [1]+[2]*(4*i-2)+[1]:
                layer = list(range(nxt,nxt+width))
                nxt += width
                ed.extend((u,v,1) for u in prev for v in layer)
                prev = layer
            ed.append((prev[0],i+1,1))
        ed.extend((i+1,i+2,k+1) for i in range(k-1))
        ed.extend((i+1,nxt,1) for i in range(k))
        t = 2*nxt
        ed += [(t-v,t-u,c) for u,v,c in ed]
        n = t+1
    pairs = {(u,v) for u,v,_ in ed}
    return n, ed+[(v,u,c) for u,v,c in ed if (v,u) not in pairs]


def validate():
    from test_m34 import cut
    rng = Random(340029)
    for trial in range(500):
        n = rng.randrange(2,9)
        edges = [(rng.randrange(n),rng.randrange(n),rng.randint(0,9))
                 for _ in range(rng.randrange(20))]
        nn,small,back = compress(n,edges)
        F = cut(n,edges)
        assert F == cut(nn,small)
        if F:
            solution = reference(nn,small+[(nn-1,0,F)],F)
            assert check(n,edges,expand(edges,back,solution[:-1])) == F
        result,_ = solve(n,edges,center_oracle)
        if result:
            assert result[0] == F
    print('500 compressed graphs compared to all original cuts')


def run(k,wide):
    n,ed=paired(k,wide)
    nn,_,_ = compress(n,ed)
    if wide:
        assert nn == n
    ans,st = solve(n,ed,unpaired)
    assert ans and ans[0]==st['steps']==k
    alt,sa = solve(n,ed,chain_oracle)
    assert alt and alt[0]==k and sa['steps']==(k if wide else 1)
    fixed,sf = solve(n,ed,center_oracle)
    assert fixed and fixed[0]==k and sf["steps"] == 1
    print('wide' if wide else 'paired',k,'m',len(ed),'vertices',n,'after compression',nn,
          'steps',st['steps'],sa['steps'],sf['steps'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    validate()
    for wide in (False,True):
        for k in (4,8,16):
            run(k,wide)
