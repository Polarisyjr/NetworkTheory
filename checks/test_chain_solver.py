"""Small exact-grid solver connecting the outer loop, one changing forest and recovery.
The test compares arbitrary trees with maximum spanning trees, uses small J,K, scans all edges and all root cuts,
and assigns a separate two-node clock to each edge. No asymptotic guarantee."""
from collections import Counter
from random import Random
from rooted import Rooted
from shift_dual import bounds
from tight_tree import prepare,extract


def solve(n,arcs,rng,weighted=False):
    b,d,c = prepare(n,arcs,0,n-1,rng)
    r,m = len(d),len(c)
    J,K = 8,3
    l = bounds(d,c)
    T = 1<<(48*l)
    floor = 1<<(16*l)
    theta = T*T//(512*J)
    y = [0]*r
    stats = Counter()
    h = [0]*m
    w = [0]*m
    buf = [0]*m
    out = [0]*m
    signals = set()

    def response(i):
        a,v,cost = c[i]
        return T*T//max(floor,cost*T-y[a]+y[v])

    def pulse(i,value):
        out[i] += value
        if out[i]>=theta:
            signals.add(i)
            out[i] = 0

    def rewire(i):
        # One upstream gate with d=1 feeding a persistent outlet with d=2.
        stats['rewires'] += 1
        buf[i] = 0
        pulse(i,theta)

    def sample():
        V = list(range(r))
        tree = []
        perm = rng.sample(range(m),m)
        if weighted:
            perm.sort(key=lambda i:-w[i])
        for i in perm:
            a,v,_ = c[i]
            x,z = V[a],V[v]
            if x!=z:
                tree.append((a,v))
                V = [x if i==z else i for i in V]
        return Rooted(r,tree,[(a,v,w[i]) for i,(a,v,_) in enumerate(c)])

    def read_all():
        for i in range(m):
            h[i] = response(i)
            w[i] = 1<<(h[i]-1).bit_length()
            buf[i] = out[i] = 0
        signals.clear()
        return sample()

    def settle(f):
        seen = set()
        while signals:
            i = signals.pop()
            if i in seen:
                continue
            seen.add(i)
            value = response(i)
            if 64*J*abs(value-h[i])<=h[i]:
                continue
            h[i] = value
            new = 1<<(value-1).bit_length()
            stats['cache'] += 1
            if new==w[i]:
                continue
            old = f.rep
            w[i] = new
            stats['scale'] += 1
            for v in c[i][:2]:
                if v not in f.roots:
                    f.mark(v)
                    stats['mark'] += 1
            for j,(a,v,_) in enumerate(c):
                if i==j or old[a]!=f.rep[a] or old[v]!=f.rep[v]:
                    rewire(j)
        for i in range(m):
            assert 16*J*abs(response(i)-h[i])<=h[i]
            assert h[i]<=w[i]<2*h[i]

    def query(f,scale):
        g = [scale*v for v in d]
        for i,(a,v,_) in enumerate(c):
            g[a] -= h[i]
            g[v] += h[i]
        best = None
        for i in f.cap.keys()-f.cut:
            S = f.side(i)
            z = sum(g[v] for v in S)
            C = 2*f.cap[i]
            if J*abs(z)>C and (best is None or abs(z)*best[0]>C*abs(best[1])):
                best = C,z,S
        if best:
            stats['forest'] += 1
            return best
        roots = sorted(f.roots)
        for mask in range(1,1<<(len(roots)-1)):
            X = {v for i,v in enumerate(roots) if mask>>i&1}
            S = {v for v in range(r) if f.rep[v] in X}
            z = sum(g[v] for v in S)
            C = sum(w[i] for i,(a,v,_) in enumerate(c) if (a in S)!=(v in S))
            if J*abs(z)>C and (best is None or abs(z)*best[0]>C*abs(best[1])):
                best = C,z,S
        if best:
            stats['bottom'] += 1
        return best

    for stage in range(-4*l,8*l+1):
        if sum(z*v for z,v in zip(y,d))<0:
            y = [0]*r
        scale = 1<<(48*l+stage)
        f = read_all()
        steps = count = 0
        while True:
            settle(f)
            candidate = query(f,scale)
            if candidate is None:
                if rng.randrange(1<<(K-count))==0:
                    stats['stop'] += 1
                    break
                count += 1
                stats['redraw'] += 1
                for i in range(m):
                    rewire(i)
                f = sample()
                continue
            C,z,S = candidate
            amount = T*T//(8*J*C)
            assert amount>0 and C>0
            for v in S:
                y[v] += amount if z>0 else -amount
            actual = 0
            for i,(a,v,_) in enumerate(c):
                if (a in S)==(v in S):
                    continue
                actual += w[i]
                buf[i] += w[i]*amount
                if buf[i]>=theta:
                    pulse(i,buf[i])
                    buf[i] = 0
                else:
                    stats['delayed'] += 1
            assert actual<=C
            stats['moves'] += 1
            steps += 1
            assert steps<=16384*J*J*l*m
            if steps%m==0:
                count = 0
                f = read_all()
    S = 1<<(16*l)
    assert all(x*T-y[a]+y[v]>=-T//S for a,v,x in c)
    scaled = [z*S for z in y]
    denom = T*(S+1)
    solution = extract(n,arcs,0,n-1,b,d,c,scaled,denom)
    if solution is None:
        # Diagnostic only. Do not use this value in the solver.
        from test_tight_tree import slow
        from tight_tree import rounding
        opt = slow(d,c)
        rounded = rounding(d,scaled,denom)
        assert all(rounded[u]-rounded[v]<=cost for u,v,cost in c)
        stats['dual_gap'] = sum(q*(z-x) for q,z,x in zip(d,opt,rounded))
        stats['optimal_tight'] = sum(opt[u]-opt[v]==cost for u,v,cost in c)
        stats['recovery_at_optimum'] = int(extract(n,arcs,0,n-1,b,d,c,opt) is not None)
    return solution,stats


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for n,A,val in [(2,[(0,1,3)],3),(3,[(0,1,4),(1,2,2),(0,2,1)],3)]:
        for weighted in (False,True):
            solution,stats = solve(n,A,Random(106+n),weighted)
            print(n,'maximum' if weighted else 'arbitrary',solution,sorted(stats.items()))
            assert all(stats[k] for k in ('scale','mark','forest','bottom','delayed','redraw'))
            if solution is not None:
                assert solution[0]==val
                break
        else:
            raise AssertionError('no certificate')
