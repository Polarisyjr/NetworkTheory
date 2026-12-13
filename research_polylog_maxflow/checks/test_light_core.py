from light_core import reduce_core
from random import Random
from collections import Counter
from itertools import product


def verify(d,edges,stats):
    n = len(d)
    f,cut,k = reduce_core(d,edges)
    stats['trials'] += 1
    stats['largest_kernel'] = max(k,stats['largest_kernel'])
    if cut is not None:
        assert sum(d[v] for v in cut)>0
        assert all(u not in cut or v in cut for u,v in edges)
        stats['closed' if not k else 'lifted'] += 1
    else:
        par = list(range(n))
        def root(i):
            while par[i]!=i:
                i = par[i]
            return i
        assert min(f,default=0)>=0
        net = [0]*n
        for (u,v),x in zip(edges,f):
            if x:
                a,b = root(u),root(v)
                assert a!=b
                par[a] = b
                net[u] += x
                net[v] -= x
        assert net==list(d)
        stats['basic' if k else 'tree'] += 1


def run():
    stats = Counter()
    # Every orientation and multiplicity on three vertices up to four arcs.
    for m in range(5):
        for g in product([(i,j) for i in range(3) for j in range(3) if i!=j],repeat=m):
            for a,b in product(range(-2,3),repeat=2):
                verify((a,b,-a-b),g,stats)
    rng = Random(283)
    for n in range(2,30):
        for _ in range(220):
            d = [rng.randint(-10,10) for _ in range(n-1)]
            d.append(-sum(d))
            arcs = [(rng.randrange(n),rng.randrange(n)) for _ in range(rng.randrange(5*n))]
            verify(d,arcs,stats)
    print(sorted(stats.items()))


def shifted():
    from chain_last import prices
    from light_core import query
    from tight_tree import tree_flow
    from deficit import mass
    from test_tight_tree import slow
    rng = Random(284)
    stats = Counter()
    for n in range(2,8):
        for _ in range(16):
            arcs = [(rng.randrange(n),rng.randrange(n),rng.randrange(9))
                    for j in range(2*n)]
            p,d,c,S = prices(n,arcs,rng)
            z = slow(d,c)
            N,m = len(d),len(c)
            r = 8 << (m-1).bit_length()
            A = 1+r*(N-1)*mass(d)
            T = S**48
            opt = min(sum(w for u,v,w in arcs if mask>>u&1 and not mask>>v&1)
                      for mask in range(1,1<<(n-1),2))
            for tick in (0,T//2,T-T//S,T-1,T):
                y = [a*tick for a in z]
                sl = [T*w-y[u]+y[v] for u,v,w in c]
                assert min(sl)>=0
                h = [T*T//max(S**16,s) for s in sl]
                w = [1<<(x-1).bit_length() for x in h]
                for lam in (T//S**4,T//S,T,T*S**8):
                    kind,reply,k = query(n,arcs,p,d,c,h,w,T,lam,A,r,0)
                    stats[kind] += 1
                    stats['nontrivial_'+kind] += k>0
                    if kind=='flow':
                        assert reply[0]==opt
                    elif kind=='early':
                        assert tree_flow(d,c,reply) is not None
                    else:
                        X,price = reply
                        g = lam*sum(d[u] for u in X)
                        g -= sum(val*((u in X)-(v in X)) for val,(u,v,_) in zip(h,c))
                        width = sum(val for val,(u,v,_) in zip(w,c) if (u in X)!=(v in X))
                        assert 2*g>price>=width>0
    assert all(stats[key]>0 for key in ('cut','early','flow','nontrivial_flow'))
    print(sorted(stats.items()))


def coarse():
    from light_core import early, threshold
    from deficit import mass
    from tight_tree import prepare
    from test_tight_tree import slow
    stats = Counter()
    rng = Random(285)
    for n in range(2,9):
        for _ in range(160):
            arcs = [(rng.randrange(n),rng.randrange(n),rng.randrange(7))
                    for j in range(rng.randrange(n,4*n))]
            p,d,old = prepare(n,arcs,0,n-1,rng,False)
            N,m = len(d),len(old)
            r = 64 << (m-1).bit_length()
            A = 1+r*(N-1)*mass(d)
            unit = 1+8*m*(N-1)*mass(d)
            c = [(u,v,A*(w//unit)+rng.randint(1,r)) for u,v,w in old]
            q,L = threshold(m,r)
            assert (q-1)**3<m<=q**3 and 64*m*L<=r*q<64*m*(L+1)
            optimal = slow(d,c)
            exact = [w-optimal[u]+optimal[v] for u,v,w in c]
            assert min(exact)>=0
            # A near-optimal potential with total tree slack at most L/4.
            T = 4*N*max(w for u,v,w in c)
            y = [a*(T-L) for a in optimal]
            slack = [T*w-y[u]+y[v] for u,v,w in c]
            size = sum(s<=T*L for s in slack)
            assert all(s<=T*L//(4*N) for z,s in zip(exact,slack) if z==0)
            assert all(z<2*L for z,s in zip(exact,slack) if s<=T*L)
            kind,ans = early(n,arcs,p,d,c,T,y,r)
            stats[kind] += 1
            if kind=='large':
                assert size>N-1+q
                continue
            assert ans is not None
            stats['cycle'] += size>N-1
            assert ans[0]==min(sum(w for u,v,w in arcs if mask>>u&1 and not mask>>v&1)
                               for mask in range(1,1<<(n-1),2))
            # Deliberately use a tied perturbation to exercise the large-core guard.
            tied = [(u,v,A*(w//unit)+1) for u,v,w in old]
            z = slow(d,tied)
            status,answer = early(n,arcs,p,d,tied,1,z,r)
            stats['tied_'+status] += 1
            assert status=='large' or answer is not None and answer[0]==ans[0]
    assert stats['cycle'] and stats['tied_large'] and stats['tied_checked']
    print(sorted(stats.items()))


def dense():
    from chain_last import prices
    from deficit import mass,div
    from light_core import reduce_core
    from tight_tree import decode
    rng = Random(286)
    data = []
    for q in [6,8,12,20,32]:
        arcs = [(u,v,4) if rng.randrange(2) else (v,u,4)
                for u in range(q) for v in range(u)]
        arcs += [(0,q,4),(q,0,4)]
        p,U = len(arcs),4*len(arcs)
        raw,d,c,S = prices(q+1,arcs,rng)
        N,m = len(d),len(c)
        assert N==p+q+3 and m==2*p+2*N
        r = 8 << (m-1).bit_length()
        denom = r*(1<<(N-1).bit_length())
        A = 1+r*(N-1)*mass(d)
        M = 4*U+1
        y = [A*M]*q+[A*(M-1)]+[A*(M-2)]*(p+1)+[0]
        assert mass(d)==2*N*U+q+1
        assert 64*r*mass(d)<=48*(S.bit_length()-1)*m*denom
        assert 64*(A-N*r)>16*m*(N-1)*denom
        f = [0]*m
        for e in range(p):
            f[2*e+int(e!=p-2)] = 4*N-1
        f[2*p:2*p+2] = [4*N+1,N*U-4*N-2]
        residual = div(N,c,f)
        for u in range(q):
            f[2*p+2+2*u] = d[u]-residual[u]
        assert min(f)>=0 and div(N,c,f)==d
        high = []
        for i,(u,v,w) in enumerate(c):
            slack = w-y[u]+y[v]
            assert 1<=slack<=r or slack>=A and not f[i]
            weight = 1<<((S**48//slack)-1).bit_length()
            assert (4*m*weight*denom>=64*S**48)==(slack<=r)
            if slack<=r:
                high.append(i)
        basic,cut,k = reduce_core(d,[(c[i][0],c[i][1]) for i in high])
        assert cut is None and k>=p-2 and len(high)-N+1>=p-2-q+1
        answer = decode(q+1,arcs,0,q,raw,c,[i for i,x in zip(high,basic) if x])
        assert answer[0]==4
        data.append((q,m,len(high)-N+1,k))
    print('dense vertices, arcs, rank, kernel',data)


def decision():
    from light_core import bottleneck
    rng = Random(287)
    stats = Counter()
    for n in range(2,8):
        for _ in range(80):
            arcs = [(rng.randrange(n),rng.randrange(n),rng.randint(1,8))
                    for e in range(rng.randint(2,3*n))]
            value = min(sum(w for u,v,w in arcs if mask>>u&1 and not mask>>v&1)
                        for mask in range(1,1<<(n-1),2))
            total = sum(w for u,v,w in arcs)
            for K in sorted({1,max(1,value),min(total,value+1),total}):
                kind,reply,size = bottleneck(n,arcs,K,rng)
                assert kind==('flow' if value>=K else 'cut')
                if kind=='flow':
                    assert reply[0]==K and reply[1][-1]==K
                stats[kind] += 1
                stats['kernel_'+kind] += size>0
    print('decision',sorted(stats.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
    shifted()
    coarse()
    dense()
    decision()
