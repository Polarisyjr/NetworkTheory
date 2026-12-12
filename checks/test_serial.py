"""M59–M61. Delayed cycles, serial bottlenecks and parallel corrections."""
from collections import Counter, deque
from random import Random
from fractions import Fraction

from blocking import maximal_circulation
from deficit import div
from project import project, energy
from smooth import violating_cut
from stars import star_step


def serial(k,r=8,length=5,gate=5):
    n = k+1
    edges = []

    def chain(u,v,L,kind):
        nonlocal n
        p = [u,*range(n,n+L-1),v]
        n += L-1
        edges.extend((a,b,i,kind) for a,b in zip(p,p[1:]))

    for i in range(k):
        offset = n
        n += 2*r
        for j in range(r):
            a = offset+2*j
            b = a+1
            if j+1 < r:
                chain(b,b+1,length,'bridge')
            chain(i,a,1,'entrance')
            chain(a,b,gate,'gate')
            chain(b,i+1,1,'exit')
    K = 1 << (8*(n+len(edges))-1).bit_length()
    assert 2*K % r == 0
    q = 2*K//r
    arcs = [(a,b,q+2*i) for a,b,i,_ in edges]
    return n,arcs,k,K,[0 if kind=='bridge' else q for a,b,i,kind in edges]


def leftover(n,arcs):
    x = maximal_circulation(n,arcs)
    assert not any(div(n,arcs,x))
    indeg, adj = [0]*n, [[] for _ in range(n)]
    for (a,b,u),f in zip(arcs,x):
        assert 0 <= f <= u
        if f < u:
            adj[a].append(b)
            indeg[b] += 1
    queue = deque(i for i,d in enumerate(indeg) if not d)
    while queue:
        a = queue.popleft()
        for b in adj[a]:
            indeg[b] -= 1
            if not indeg[b]:
                queue.append(b)
    assert not any(indeg)


def delayed():
    for n in (8,16,32,128):
        K = 1 << (24*n-1).bit_length()
        arcs = ([(i,i-1,2*K) for i in range(1,n-1)] +
                [(i,i+1,2*K) for i in range(n-1)])
        g = [0]*(n-2)+[2*K]*(n-1)
        for R in (0,1,3,4):
            if n == 128 and R != 3:
                continue
            rounds = []
            for pf in (False,True):
                tr = []
                st,_ = project(n,arcs,0,n-1,K,R,witness=g,trace=tr,
                               prefill=pf,max_rounds=n)
                assert st == 'flow'
                assert all(d['value']==0 for d in tr[:-1])
                rounds.append(len(tr))
            assert rounds == [(n-2)//(R+1)+1,2]
            if R==3:
                print('cycles R=3, n, normal, prefill',n,*rounds)


def stages():
    for k in (1,2,4,8,16):
        for R in (0,1,3):
            n,a,t,K,g = serial(k,gate=R+2,length=R+2)
            for mode in ('layers','smooth','best'):
                tr = []
                st,_ = project(n,a,0,t,K,R,trace=tr,mode=mode,prefill=True,
                               max_rounds=k+2,witness=g)
                assert st == 'flow' and len(tr) >= k+1
                assert [row['value'] for row in tr[:k]] == [K//8+i for i in range(k)]
                assert all(row['distance']==R+2 for row in tr[:k])
            old = len(tr)
            tr = []
            st,_ = project(n,a,0,t,K,0,trace=tr,prefill=True,max_rounds=1,
                           stars=1,witness=g)
            assert st == 'flow' and tr[0]['phases']==1
            if R==3:
                print('serial R=3, k, n, m, normal, star',k,n,len(a),old,len(tr))
    n,a,t,K,g = serial(64)
    assert project(n,a,0,t,K,0,prefill=True,max_rounds=1,stars=1,witness=g)[0]=='flow'


def random_trials(rng,count):
    verdicts = Counter()
    for _ in range(count):
        n = rng.randint(2,20)
        K = 4096
        a = [(rng.randrange(n),rng.randrange(n),rng.randint(0,2*K))
             for _ in range(rng.randrange(65))]
        leftover(n,a)
        # Check M61 against arbitrary box points with nonzero divergence.
        w = [c**2 for _,_,c in a]
        T = 1 << 23
        x = [rng.randint(0,T*c) for _,_,c in a]
        y = [rng.randint(0,c) for _,_,c in a]
        v,score,p = star_step(n,a,0,n-1,x,w,T,threshold=rng.randrange(1,50))
        dual = sum((p[j]-p[i])*z for (i,j,_),z in zip(a,y))
        assert (energy(x,y,w,T)-energy(v,y,w,T)
                >= Fraction(score+2*T*dual,T*T))
        assert all(0 <= z <= T*c for z,(_,_,c) in zip(v,a))
        if rng.randrange(2):
            a.append((0,n-1,2*K))
        st,f = project(n,a,0,n-1,K,rng.randrange(4),power=rng.randrange(3),
                       prefill=True,stars=rng.randint(1,5),carry=bool(rng.randrange(2)))
        verdicts[st] += 1
        if st=='flow':
            d = div(n,a,f)
            assert K//2<=d[0]<=K and d[-1]==-d[0] and not any(d[1:-1])
            assert all(0<=z<=u for z,(_,_,u) in zip(f,a))
        elif st=='cut':
            assert 0 in f and n-1 not in f
            assert sum(u for i,j,u in a if i in f and j not in f) < 2*K
        else:
            assert st=='open'
    # Nonmonotone accumulated potentials need an actual separating threshold.
    assert violating_cut(4,[(0,1,1)],[0,2,-1,3],2,0,1) == {2,0}
    return verdicts


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    delayed()
    stages()
    print('random checks:',random_trials(Random(61),2000))
