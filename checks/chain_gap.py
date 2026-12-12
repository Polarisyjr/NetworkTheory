"""Two-layer zero start with M257 raw slack. Small parameters, slow audits.
No common shift, no early exit before the M143 unit-gap scale.
"""
from random import Random
from chain_terminal import Terminal, base
from deficit import mass
from tight_tree import prepare, from_slack, tree_flow
from test_tight_tree import slow


def run():
    n, arcs = 2, [(0,1,3)]
    rng = Random(111)
    p,d,old = prepare(n,arcs,0,1,rng,False)
    N,m,D = len(d),len(old),mass(d)
    R = 8*(1 << (m-1).bit_length())
    A = 1+R*(N-1)*D
    assert A>R*(m+1)
    c = [(u,v,A*(w//(1+8*m*(N-1)*D))+rng.randint(1,R)) for u,v,w in old]
    t = Terminal(d,c,rng)
    S,T = 1<<t.l,t.T
    for k in range(-4*t.l,8*t.l+1):
        if sum(t.y[i]*v for i,v in enumerate(d))<0:
            t.y = dict.fromkeys(t.V,0)
        t.init(k)
        steps = 0
        while True:
            options = t.query()
            if not options:
                if t.failure():
                    break
                continue
            op, = options
            t.move(op)
            steps += 1
            assert steps<16384*base.J**2*t.l*m
            if steps%m==0:
                t.init(k)
        assert all(t.y[u]-t.y[v]-w*T<=T//S**16 for u,v,w in c)
        if k<0 or 1<<k < 512*t.l*m:
            continue
        actual = t.read()
        y = [actual[i] for i in range(N)]
        ans = from_slack(n,arcs,0,1,p,c,y,T)
        if ans is None:
            continue
        # The independent reference is consulted only after acceptance.
        z = slow(d,c)
        tree = [j for j,(u,v,w) in enumerate(c) if z[u]-z[v]==w]
        flow = tree_flow(d,c,tree)
        assert flow is not None and all(1<=flow[j]<=S for j in tree)
        sl = [T*w-y[u]+y[v] for u,v,w in c]
        gap = sum((T*zi-yi)*di for zi,yi,di in zip(z,y,d))
        assert gap==sum(f*s for f,s in zip(flow,sl))
        assert (1<<k)*gap<=50*t.l*m*T
        assert 8*sum(abs(sl[j]) for j in tree)<=T
        assert all(8*s>=7*T for j,s in enumerate(sl) if j not in tree)
        assert tree==[j for j,s in enumerate(sl) if 2*s<T]
        assert ans==(3,[3],{0})
        assert all(t.stats[j] for j in ('move0','move1','move2','redraw0','redraw1',
                                         'augmentations','routed','overflow','weight'))
        print('zero start, stage, certificate, counts',k,ans,sorted(t.stats.items()))
        return
    raise AssertionError('No accepted certificate')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
