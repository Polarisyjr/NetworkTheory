"""M68-M69. Independent checks on the halving algorithm."""
from fractions import Fraction as Rat
from random import Random

from contract import horizon, path_certificate, run
from cut_sweep import leaves, spanning
from deficit import div, mass, residual


def replay(n,a,t,K,builder,*,audit=False,rounds=None):
    history,logs = [],[]
    status,x = run(n,a,0,t,K,trace=history,logs=logs,builder=builder,
                   audit=audit,rounds=rounds,early=False)
    m = len(a)
    count = 1 << (m-1).bit_length()
    ext = a+[(t,0,K//count)]*count
    L = rounds or horizon(m)
    cap = history[0].before
    Q = cap[0]//a[0][2]
    J = 64*L
    grid = 1 << max(L,(32*J*sum(cap)).bit_length())
    assert len(history)==L
    for row in history:
        C = builder(n,ext,row.before)
        target = div(n,ext,row.before)
        err = C.targets(residual(n,ext,[2*y for y in row.after],target))
        widths = [0]*len(err)
        for path,w in zip(C.inc,row.before):
            for j,_ in path:
                widths[j] += w
        assert all(J*abs(e)<=4*w for e,w in zip(err,widths))
        assert all(2*f>=w and f<=min(c,2*w) for w,f,c in zip(row.before,row.after,cap))
        assert sum(row.step[-count:])==count*row.step[-1]
        assert sum(w*max(0,z) for w,z in zip(row.before,row.step))<=grid*len(ext)
        assert all(Rat(1,f)<=Rat(1,w)-Rat(z,grid)+p
                   for w,f,z,p in zip(row.before,row.after,row.step,row.overflow))
        assert sum(c*p for c,w,p in zip(cap,row.before,row.overflow) if c<=2*w)<=2*len(ext)
    lower = path_certificate(n,a,0,t,K,history)
    anchor = Rat(sum(history[-1].after[m:]),Q)
    assert 0<=lower<=anchor
    if status=='weak':
        rho = 16*(L+1)
        d = [K*((v==0)-(v==t)) for v in range(n)]
        assert all(0<=z<=u for z,(_,_,u) in zip(x,a))
        assert mass(residual(n,a,x,d))*rho<=(rho-1)*K
    else:
        assert status=='open'
    return status,lower/K,anchor/K,sum(row.stats.moves for row in history)


def random_checks(rng,count):
    for _ in range(count):
        n = rng.randint(2,5)
        a = [(i,i+1,1024) for i in range(n-1)]
        a += [(rng.randrange(n),rng.randrange(n),rng.randint(1,1024))
              for _ in range(rng.randrange(4))]
        replay(n,a,n-1,512,rng.choice((leaves,spanning)),audit=True,rounds=2)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    examples = [
        ([(0,1,1024)],1),
        ([(0,1,1024),(1,2,1024)],2),
        ([(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16,2)]
    for a,t in examples:
        status,lower,anchor,moves = replay(t+1,a,t,512,leaves)
        assert status=='weak' and lower>=Rat(1,8*(horizon(len(a))+1))
        print('m, normalized path bound, anchor, updates',len(a),
              round(float(lower),6),round(float(anchor),6),moves)
    random_checks(Random(68),30)
    print('OK: 3 full histories, 30 two-step diagnostics')
