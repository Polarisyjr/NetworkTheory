"""Dual and primal certificates, label repairs and the cost of two-cycles."""
from random import Random
from test_walk_pack import cut,check_flow
from test_walk_slots import snake
from walk_height import run,batch,fraction,exact,power


def small():
    rng = Random(49543)
    for i in range(500):
        n = rng.randrange(2,10)
        a = [(rng.randrange(n),rng.randrange(n),rng.randrange(1,15))
             for _ in range(rng.randrange(2,5*n))]
        if i%25==0:
            a += [(0,1,2**80),(1,n-1,2**62)]
        opt = cut(n,a)
        y,x,z,record = fraction(n,a,0,n-1,True)
        check_flow(n,a,y,x,z)
        assert x*16>=opt and (not x)==(not opt)
        if opt:
            for guess,amount,*_ in record[:-1]:
                assert guess>opt and 8*amount<guess
            for refresh in (False,True):
                y,x,z,stats,d,p = batch(n,a,0,n-1,opt,True,refresh=refresh)
                check_flow(n,a,y,x,z)
                assert x*8>=opt and d[-1]==0
                assert d[0]*opt<=4*sum(c*b for (_,_,c),b in zip(a,p))
        val,f,side,_ = exact(n,a,0,n-1,True)
        assert val==opt and 0 in side and n-1 not in side
        check_flow(n,a,f,val)
    print('all cuts, both update rules and integer flow',500)


def traps(k):
    s = 2*k
    w,t = s+1,s+2
    a = [(u,v,1) for i in range(k)
         for u,v in [(s,i),(i,k+i),(k+i,i),(i,w)]]+[(w,t,1)]
    m = len(a)
    H = power(16*m)
    guess = power(16*H.bit_length())
    p = H*guess//(16*m)
    assert guess<=power(m)
    old = batch(t+1,a,s,t,guess,refresh=False)
    new = batch(t+1,a,s,t,guess)
    assert max(old[1],new[1])*8<guess
    assert old[3][2]*8*p >= (k-old[1])*(H-16*p)
    assert new[3][5]<=new[1]
    print('two-cycles, guess, stale before/after, rebuilds',
          k,guess,old[3][2],new[3][2],new[3][5])


def instance(k):
    ell = k.bit_length()-1
    r,h = ell+12,ell+11
    D = 1<<h
    leaves = 2*r+2*h
    width = 1+r+h+leaves
    n = 2+k*width
    a,prices = [],[]
    expected = []
    for i in range(k):
        v = 2+i*width
        for u in range(v+1,v+r+1):
            a.extend([(0,u,1),(u,v,1)])
            prices.extend([D,D])
            expected.extend([int(u<v+r)]*2)
        for w in range(v+r+1,v+r+h+1):
            a.extend([(v,w,1),(w,1,1)])
            prices.extend([2*D,2*D])
            expected.extend([1,1])
        for b in range(v+r+h+1,v+width):
            a.extend([(v,b,1),(b,v,1)])
            prices.extend([1,1])
            expected.extend([0,0])
    return n,a,prices,expected


def resets(k):
    # Check the constants on the full family without allocating all its leaves.
    ell = k.bit_length()-1
    assert k==1<<ell
    r,h = ell+12,ell+11
    leaves = (1<<26)*k*(1+ell)**2
    m = k*2*(r+h+leaves)
    H = power(16*m)
    K = power(16*k*h*H.bit_length())
    P = H*K//(16*m)
    D = 1<<h
    assert K<=power(m) and H>24*P*D and P>=1
    assert 8*(leaves+2*m)<64*k*leaves and 4*h>=3*r

    # Only the high-price segment. Here the leaf count and H are smaller.
    n,a,prices,expected = instance(k)
    y,x,z,stats,d,p = run(n,a,0,1,32*D,prices)
    assert x==k*h and stats[-1]==k and stats[2]>=k*len(a)
    assert y==expected
    print('priced snapshot, branches, arcs, stale, rebuilds',k,len(a),stats[2],stats[-1])
    if k<=4:
        y,x,z,stats,d,p = run(n,a,0,1,32*D,[1]*len(a))
        assert x>=k*h*(r+1) and stats[-1]>=k
        print('uniform price, branches, pushes, stale, rebuilds',k,x,stats[2],stats[-1])


def grid(h,seed):
    n = h**3
    rng = Random(seed)
    arcs = [(i,i+d,1) for d in (1,h,h*h) for i in range(n)
            if (i//d)%h<h-1 and (not seed or rng.randrange(4))]
    arcs += [(n,i,1) for i in range(h*h)]+[(i,n+1,1) for i in range(n-h*h,n)]
    v,_,_,records = exact(n+2,arcs,n,n+1)
    if not seed:
        assert v==h*h
    steps = [b for row in records for b in row]
    print('face grid',h,seed,v,len(records),sum(b[4] for b in steps),
          max(b[6] for b in steps),sum(b[7] for b in steps))


if __name__=='__main__':
    small()
    for k in (64,128,256,512):
        traps(k)
    for k in (2,4,8,16):
        resets(k)
    for k in (8,16,32):
        n,a = snake(k,False)
        v,_,_,runs = exact(n,a,0,n-1)
        assert v==k
        print('chains',k,v,len(runs),sum(b[7] for row in runs for b in row))
    for h in (3,4,6,8,10):
        for seed in (0,3):
            grid(h,seed)
