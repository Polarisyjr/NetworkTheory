"""M112. Compare tick propagation and rounded projections with rational references."""
from fractions import Fraction as F
from random import Random
from itertools import combinations
from test_diffusion import variance


def ticks(rng):
    depth, width, t = 6, 5, 17
    V = [(i,j) for i in range(depth) for j in range(width)]
    adj = {(i,j): [(i+1,j), (i+1,(j+1)%width)] if i+1<depth else [] for i,j in V}
    buf, sent, goal, low = [dict.fromkeys(V,0) for _ in range(4)]
    paid = pushes = odds = 0

    def send(u,x):
        nonlocal pushes, odds
        a = buf[u]+x
        if a<t:
            buf[u] = a
            return
        buf[u] = a%2
        odds += a%2
        pushes += 1
        sent[u] += a-a%2
        for v in adj[u]:
            send(v,a//2)

    for _ in range(512):
        amounts = dict.fromkeys(V,F(0))
        if rng.randrange(2):
            u = rng.choice(V[:width])
            x = rng.randrange(1,41)
            paid += x
            amounts[u] = F(x)
            send(u,x)
            for a in V:
                for b in adj[a]:
                    amounts[b] += amounts[a]/2
        else:
            i = rng.randrange(depth-1)
            a,b = rng.sample(V[i*width:(i+1)*width],2)
            x,y = (rng.choice(adj[k]) for k in (a,b))
            if x not in adj[b] and y not in adj[a]:
                adj[a].remove(x)
                adj[b].remove(y)
                for v in (x,y):
                    credit = ((i+1)*t+1)//2
                    paid += credit
                    send(v,credit)
                adj[a].append(y)
                adj[b].append(x)
        for u in V:
            goal[u] += amounts[u]
            gap = goal[u]-sent[u]
            assert gap-low[u]<=(u[0]+1)*t and 0<=buf[u]<t
            low[u] = min(low[u],gap)
        assert pushes*t<=2*depth*paid
    assert odds
    print('tick sends, odd remainders',pushes,odds)


def projections(rng):
    # A short prefix with psi=1/2. The proof uses a longer horizon.
    d, turns = 16, 96
    noisy = good = cuts = averages = 0
    for n in range(5,11):
        Q = 1 << (8192*n*turns-1).bit_length()
        edges = [(i,j) for i,j in combinations(range(n),2) if (i<2)==(j<2)]
        R = set(range(n))
        A = [[int(i==j) for j in range(n)] for i in range(n)]
        scale = 1
        history = []
        for _ in range(turns):
            phi = variance(A,R)/scale**2
            if phi<=F(1,16):
                break
            signs = [rng.choice((-1,1)) for _ in range(n)]
            exact = [F(sum(a*b for a,b in zip(row,signs)),scale) for row in A]
            y = [e*Q for e in signs]
            for old in history:
                z = [2*d*v for v in y]
                for i,j in old:
                    z[i] -= y[i]-y[j]
                    z[j] += y[i]-y[j]
                y = [v//(2*d) for v in z]
            err = max(abs(F(v,Q)-x) for v,x in zip(y,exact))
            assert err<=F(len(history),Q)
            noisy += err>0
            mean = sum(exact[i] for i in R)/len(R)
            ok = 2*sum((exact[i]-mean)**2 for i in R)>=phi
            r = len(R)
            z = {i:r*y[i]-sum(y[j] for j in R) for i in R}
            Z = sum(v*v for v in z.values())
            E = [(i,j) for i,j in edges if i in R and j in R]
            if 512*sum((z[i]-z[j])**2 for i,j in E)>=d*Z:
                B = [[2*d*v for v in row] for row in A]
                for i,j in E:
                    for k in range(n):
                        delta = A[i][k]-A[j][k]
                        B[i][k] -= delta
                        B[j][k] += delta
                scale *= 2*d
                A = B
                history.append(E)
                averages += 1
            else:
                u = max(({i:max(0,s*z[i])**2 for i in R} for s in (1,-1)),
                        key=lambda b:sum(b.values()))
                for t in sorted(set(u.values())):
                    if 8*r*t<Z:
                        continue
                    S = {i for i in R if u[i]>=t}
                    if 2*sum((i in S)!=(j in S) for i,j in E)<=d*len(S):
                        break
                else:
                    raise AssertionError('rounded sweep')
                assert 0<9*len(S)<=8*r and 4*sum(u[i] for i in S)>=Z
                R -= S
                cuts += 1
            drop = phi-variance(A,R)/scale**2
            assert drop>=0
            if ok:
                # L=n suffices deterministically by Cauchy on these sign vectors.
                assert 8*Z>=phi*(r*Q)**2 and 4*8192*n*drop>=phi
                good += 1
    assert noisy and good and cuts and averages
    print('rounded errors, good projections, sweeps, averages',noisy,good,cuts,averages)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    ticks(Random(112))
    projections(Random(113))
