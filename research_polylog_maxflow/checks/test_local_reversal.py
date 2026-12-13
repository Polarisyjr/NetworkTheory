"""Recompute every label and compare the two incremental blocking modes."""
from local_reversal import solve, INF
from reversal import solve as replay
from test_cut_factors import cuts
from heapq import heappop, heappush
from random import Random
from collections import Counter
from test_reversal import snakes


def verify(net,s,t,tight):
    arcs,cap = net.arcs,net.cap
    n = len(net.label)
    def full(root,back):
        adj = [[] for _ in range(n)]
        for i,(u,v,w,_) in enumerate(arcs):
            if cap[i]:
                if back:
                    u,v = v,u
                adj[u].append((v,w))
        best = [INF]*n
        best[root] = (0,0)
        queue = [((0,0),root)]
        while queue:
            key,u = heappop(queue)
            if key!=best[u]:
                continue
            for v,w in adj[u]:
                cand = key[0]+w,key[1]+1
                if cand<best[v]:
                    best[v] = cand
                    heappush(queue,(cand,v))
        return best
    if tight is None:
        assert net.label==full(s,False)
        ids = set()
        for v,row in enumerate(net.heap):
            for old,i in row:
                assert arcs[i][1]==v and old<=net.key(i)[0] and i not in ids
                ids.add(i)
            if v!=s and net.label[v]<INF:
                i = net.parent[v]
                assert cap[i] and net.key(i)[0]==net.label[v]
                assert v in net.children[arcs[i][0]]
            else:
                assert v not in net.parent
        assert all(i in ids for i,z in enumerate(cap) if z)
    else:
        a,b = net.label,full(t,True)
        assert tight==[i for i,(u,v,w,_) in enumerate(arcs)
                       if cap[i] and a[u][0]+w+b[v][0]==a[t][0]]


def random_check(seed,count,mode,acyclic=False):
    rng = Random(seed)
    totals = Counter()
    for r in range(count):
        n = rng.randrange(2,14)
        s,t = rng.sample(range(n),2)
        g = [(rng.randrange(n),rng.randrange(n),rng.randrange(8))
             for i in range(rng.randrange(10*n))]
        stats,options = {},{}
        if r%4==1:
            options['target'] = rng.randrange(30)
        elif r%4==2:
            options['budget'] = rng.randrange(4)
        z = solve(n,g,s,t,audit=verify,stats=stats,mode=mode,acyclic=acyclic,**options)
        other = replay(n,g,s,t,**options)
        if mode=='full':
            assert z==other
        if 'budget' not in options:
            assert z[0]==other[0]
            if n<=9:
                opt = cuts(n,g,s,t)
                assert z[0]==min(opt,options.get('target',opt))
                totals['cuts'] += 1
        else:
            assert len(z[-1])<=options['budget']
        totals['phases'] += len(z[3])
        totals['saved'] += stats['saved']
        totals['raised'] += stats['raised']
        totals['cases'] += 1
    return sorted(totals.items())


def mixed(k):
    n,g,K,q = snakes(range(1,k+1))
    A = range(n,n+8*k)
    P = range(n+8*k,n+16*k)
    B = range(n+16*k,n+24*k)
    out = [(0,v,1) for v in A]+[(a,p,1) for a in A for p in P]
    out += [(p,b,1) for p in P for b in B]
    nxt = iter(B)
    out += [(next(nxt) if not u else u,v,1) for u,v,c in g]
    return n+24*k,out


def compare(k):
    n,g = mixed(k)
    a,b = {},{}
    full = solve(n,g,0,1,stats=a,mode='full',acyclic=True)
    local = solve(n,g,0,1,stats=b,mode='hybrid',acyclic=True)
    assert full[0]==local[0]==8*k
    assert full[-1][0]==local[-1][0]==(0,k)
    assert len(local[-1])>=k+1 and len(full[-1])>=k+1
    assert a['tight']>=sum(8*k*(7*k-8*j) for j in range(k//2))
    assert b['tight']==len(g)
    assert b['tight']+b['pulled']<2*len(g)
    return (k,len(g),len(local[-1]),a['tight'],b['tight']+b['pulled'],
            b['changed'],b['stale'],b['defer'],b['stored'])


def pull_check():
    from pull_block import pull
    from deficit import div
    rng = Random(315)
    for step in range(2500):
        n = rng.randrange(2,22)
        s,t = 0,n-1
        g = [(rng.randrange(t),rng.randrange(1,n),rng.randint(1,9))
             for i in range(rng.randrange(6*n))]
        rows = [[] for i in range(n)]
        for i,(u,v,c) in enumerate(g):
            rows[v].append((i,u,c))
        def take(v):
            return rows[v].pop() if rows[v] else None
        limit = rng.randint(1,35)
        value,x,dead = pull(s,t,limit,take)
        assert 0<=value<=limit and (value==limit or t in dead)
        assert div(n,g,[x.get(i,0) for i in range(len(g))])==[value]+[0]*(n-2)+[-value]
        assert s not in dead
        for i,(u,v,c) in enumerate(g):
            z = x.get(i,0)
            assert 0<=z<=c
            if i in x and not z:
                assert u in dead
            if u not in dead and v in dead:
                assert z==c


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    pull_check()
    for seed,mode in enumerate(('full','hybrid','pull','pull'),311):
        print('incremental',mode,seed,random_check(seed,1200,mode,seed==314))
    print('blocks, arcs, phases, full vs hybrid, changed, stale, deferred, stored')
    for k in (4,8,16,32):
        print(compare(k))
