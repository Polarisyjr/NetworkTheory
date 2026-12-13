"""Full multiplier range with M257 decoding. Tiny diagnostic J,K and windows.
The slow checks do not feed the solver. No early exit and no parallel refinement.
"""
from random import Random
from chain_scalar import Scalar
from chain_terminal import base
from deficit import mass
from tight_tree import prepare, from_slack, tree_flow
from test_tight_tree import slow


def prices(n, arcs, rng):
    p,d,old = prepare(n,arcs,0,n-1,rng,False)
    N,m,D = len(d),len(old),mass(d)
    R = 8*base.up(m)
    unit = 1+8*m*(N-1)*D
    A = 1+R*(N-1)*D
    assert all(w%unit==0 for _,_,w in old)
    S = base.up(max(16,N+m,D,max(A*(w//unit)+R for _,_,w in old)))
    c = [(u,v,A*(w//unit)+rng.randint(1,R)) for u,v,w in old]
    return p,d,c,S


def score(d,y):
    return sum(y[i]*v for i,v in enumerate(d))


def run(n, arcs, seed):
    rng = Random(seed)
    p,d,c,S = prices(n,arcs,rng)
    t = Scalar(d,c,rng)
    # Select the exact branch of the diagnostic solver at every installation.
    t.stats['refinements'] = 1
    b = t.l = S.bit_length()-1
    T = t.T = S**48
    t.floor = S**16
    m = len(c)
    end = []
    resets = 0
    for k in range(-4*b,8*b+1):
        if score(d,t.y)<0:
            t.y = dict.fromkeys(t.V,0)
            resets += 1
        t.init(k)
        steps = 0
        while True:
            options = t.query()
            if not options:
                if t.failure():
                    break
                continue
            op, = options
            before = t.y.copy()
            t.move(op)
            # For concave L, L(s')-L(s) >= (s'-s)/max(s',tau).
            # Round this lower bound down separately per arc in units T^-2.
            gain = t.scale*(score(d,t.y)-score(d,before))
            for u,v,w in c:
                s = T*w-before[u]+before[v]
                new = T*w-t.y[u]+t.y[v]
                assert new>=-S**32
                gain += (new-s)*T*T//max(t.floor,new)
            assert 32*base.J**2*gain>=T*T
            steps += 1
            assert steps<16384*base.J**2*b*m
            if steps%m==0:
                t.init(k)
        assert t.read()==t.y
        end.append((t.scale,score(d,t.y),min(w*T-t.y[u]+t.y[v] for u,v,w in c)))
    assert t.scale==S**8*T
    y = [t.y[i] for i in range(len(d))]
    ans = from_slack(n,arcs,0,n-1,p,c,y,T)
    assert ans is not None
    # Consult the independent optimum only after decoding. All slacks in
    # these runs are >= tau, so -sum L <= 32*b*m at every stage exit.
    z = slow(d,c)
    tree = [j for j,(u,v,w) in enumerate(c) if z[u]-z[v]==w]
    f = tree_flow(d,c,tree)
    assert f is not None and all(f[j]>0 for j in tree)
    opt = score(d,z)
    assert all(low>=t.floor and scale*(T*opt-value)<=16*b*m*T*T
               for scale,value,low in end)
    sl = [w*T-y[u]+y[v] for u,v,w in c]
    assert tree==[j for j,s in enumerate(sl) if 2*s<T]
    assert sum(f[j]*s for j,s in enumerate(sl))==opt*T-score(d,y)
    assert 8*sum(abs(sl[j]) for j in tree)<=T
    F,x,side = ans
    cuts = [sum(w for u,v,w in arcs if mask>>u&1 and not mask>>v&1)
            for mask in range(1,1<<(n-1),2)]
    assert F==min(cuts)
    s = t.stats
    assert s['probes']==s['marks']+2*s['reported']
    assert s['pieces']==s['blocks']+s['boundary']
    print('n, arcs, seed, b, stages, resets',n,arcs,seed,b,len(end),resets)
    print('value, flow, side',F,x,sorted(side))
    print('audited steps',sum(s['move'+str(i)] for i in range(t.depth+1)))
    print([(key,s[key]) for key in ('move0','move1','move2','redraw0','redraw1',
        'promote','overflow','weight','blocks','reported','augmentations','routed',
        '0_checks','1_checks','0_refresh','1_refresh')])


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Assertions required')
    if sys.argv[1:]==['--triangle']:
        run(3,[(0,1,4),(1,2,2),(0,2,1)],109)
    else:
        assert not sys.argv[1:]
        run(2,[(0,1,3)],111)
