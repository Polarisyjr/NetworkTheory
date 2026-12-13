"""Regression tests for cut projections and unobserved-edge updates."""
from collections import Counter
from itertools import product
from random import Random

from deficit import div
from project import project
from test_reference import comb, tower


def bundles(k, r, L, gate=None):
    if gate is None:
        gate = L
    edges, tags, n = [], [], 2+2*k

    def extend(a,b,length,tag):
        nonlocal n
        path = [a]+list(range(n,n+length-1))+[b]
        n += length-1
        edges.extend(zip(path,path[1:]))
        tags.extend([tag]*length)

    for i in range(k):
        a = 2+2*i
        b = a+1
        if i+1<k:
            for j in range(r):
                extend(b,b+1,L,'b'+str(j))
        extend(0,a,1,'src')
        extend(a,b,gate,'g')
        extend(b,1,1,'sink')
    K = 1 << (8*(n+len(edges))-1).bit_length()
    q = 2*K//k
    arcs = [(a,b,q) for a,b in edges]
    g = [q*int(not tag.startswith('b')) for tag in tags]
    return n,arcs,K,g,tags


def check_case(n,a,s,t,K,prior,g,rng,totals):
    trace = []
    mode = rng.choice(('layers','smooth','best'))
    st,x = project(n,a,s,t,K,rng.randrange(4),initial=prior,trace=trace,witness=g,
                   mode=mode,carry=bool(rng.randrange(2)),extend=bool(rng.randrange(2)),
                   power=rng.randrange(3))
    totals[st] += 1
    totals['steps'] += len(trace)
    if st=='cut':
        assert s in x and t not in x and g is None
        assert sum(u for v,w,u in a if v in x and w not in x)<2*K
    elif st=='flow':
        d = div(n,a,x)
        assert K//2<=d[s]<=K and d[t]==-d[s] and sum(abs(j) for j in d)==2*d[s]
        assert all(0<=f<=u for f,(_,_,u) in zip(x,a))
    else:
        assert st=='open'


def trials(rng,count):
    totals = Counter()
    for _ in range(count):
        n = rng.randint(2,18)
        K = 4096
        a = [(rng.randrange(n),rng.randrange(n),rng.randrange(2*K+1))
             for _ in range(rng.randrange(36))]
        g = [0]*len(a)
        if rng.randrange(2):
            g = None
        else:
            p = 2**rng.randrange(5)
            for _ in range(p):
                path = [0,*rng.sample(range(1,n-1),rng.randrange(n-1)),n-1]
                for u,v in zip(path,path[1:]):
                    a.append((u,v,rng.randrange(2*K//p,2*K+1)))
                    g.append(2*K//p)
        prior = rng.choice([None,[0]*len(a),[u for _,_,u in a],
                            [rng.randint(0,u) for _,_,u in a]])
        check_case(n,a,0,n-1,K,prior,g,rng,totals)
    return totals


def named_cases():
    n, arcs, K, g, _ = bundles(16,8,5,gate=1)
    for mode in ('layers','smooth','best'):
        rounds = []
        for extend in (False,True):
            tr = []
            status, ans = project(n,arcs,0,1,K,initial=[u for _,_,u in arcs],
                       witness=g,mode=mode,trace=tr,carry=True,extend=extend)
            assert status == 'flow'
            rounds.append(len(tr))
        print('parallel alternatives,',mode,'active/all:',rounds)
        if mode == 'layers':
            assert rounds == [9,2]
    # A cold start requires no input structure.
    n,arcs,K,g = comb(32)
    for mode in ('smooth','best'):
        tr = []
        status,x = project(n,arcs,0,1,K,3,initial=[0]*len(arcs),trace=tr,
                           witness=g,mode=mode)
        print('comb k=32,',mode,'from zero:',status,len(tr))
        assert status == 'flow'
    for make in (comb,tower):
        for k in (8,16):
            n,a,K,*w = make(k)
            g = w[0] if w else [c for _,_,c in a]
            for power, mode, carry, extend in product((0,1,2),('layers','smooth','best'),
                                                      (False,True),(False,True)):
                status,x = project(n,a,0,1,K,2,initial=[0]*len(a),max_rounds=4,
                    witness=g,mode=mode,carry=carry,extend=extend,power=power)
                assert status in ('open','flow')
    # The weak static problem permits a cut below 2K even when K/2 can be sent.
    n = 10
    K = 256
    a = [(i,i+1,K) for i in range(n-1)]
    st,x = project(n,a,0,n-1,K,0,initial=[0]*len(a))
    assert st == 'cut' and 0 in x and n-1 not in x
    assert sum(u for v,w,u in a if v in x and w not in x) < 2*K


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    named_cases()
    print('random graph checks:', trials(Random(56),5000))
