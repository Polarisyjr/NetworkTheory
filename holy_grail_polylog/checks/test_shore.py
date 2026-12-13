"""Terminal certificates and a family with large common distance changes."""
from random import Random
from test_reversal import snakes
from test_cut_factors import cuts
from local_reversal import solve as local
from shore import solve

def outlet(k):
    # Stretch every alternative to make the initial tour shortest in hops.
    n,g,K,q = snakes(range(1,k+1))
    w = 8*k
    Y = list(range(n,n+w))
    W = list(range(n+w,n+2*w))
    Z = list(range(n+2*w,n+3*w))
    n += 3*w
    out = []
    def path(a,b,d):
        nonlocal n
        for _ in range(d-1):
            out.append((a,n,1))
            a,n = n,n+1
        out.append((a,b,1))
    ins = exits = 0
    for u,v,c in g:
        if u==0:
            path(0,v,1 if ins%8==0 else 17)
            ins += 1
        elif v==1:
            path(u,Y[exits],1 if exits%8==7 else 17)
            exits += 1
        else:
            path(u,v,17 if v-u==15 else 1)
    for y in Y:
        for a in W:
            path(y,a,1)
    for a in W:
        for z in Z:
            path(a,z,2)
    for z in Z:
        path(z,1,1)
    return n,out


def bench(k):
    n,g = outlet(k)
    a,b = {},{}
    val,x,cut,log = local(n,g,0,1,stats=a,acyclic=True)
    assert val==8*k and log[0]==(0,k) and len(log)>=k+1
    assert a['changed']>=k*(8*k)**2
    assert solve(n,g,0,1,stats=b)[0]==val
    assert b['edges']<=len(g)-3*(8*k)**2
    return k,len(g),len(log),a['changed'],b['edges'],b['phases'],b['changed']


def random_cases():
    rng = Random(316)
    passes = 0
    sides = set()
    for n in range(2,11):
        for _ in range(150):
            s,t = rng.sample(range(n),2)
            g = [(rng.randrange(n),rng.randrange(n),rng.randrange(10))
                 for i in range(rng.randrange(7*n))]
            info = {}
            result = solve(n,g,s,t,stats=info,rounds=3)
            assert result[0]==cuts(n,g,s,t)
            passes += len(info['stages'])
            sides.update(a for a,_,_ in info['stages'])
    assert sides=={0,1}
    return passes


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('1350 cut checks, contractions',random_cases())
    print('blocks, arcs, phases, label changes, reduced arcs, phases, changes')
    for k in (2,4,8,16):
        print(bench(k))
