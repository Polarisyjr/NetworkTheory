"""Dense checks of sparse cutoffs, short path telescoping, and cycle rounding."""
from collections import deque
import numpy as np


def cycle(live, n, a, b):
    adj = [[] for _ in range(n)]
    for i in np.flatnonzero(live):
        adj[a[i]].append((b[i],i))
        adj[b[i]].append((a[i],i))
    for root in range(n):
        stack = deque([root])
        path = {root:[]}
        while stack:
            x = stack.popleft()
            for y,e in adj[x]:
                if y not in path:
                    path[y] = path[x]+[e]
                    stack.append(y)
                elif path[y]!=path[x]+[e] and path[x]!=path[y]+[e]:
                    p,q = path[x],path[y]
                    start = 0
                    while start<min(len(p),len(q)) and p[start]==q[start]:
                        start += 1
                    ring = p[start:]+[e]+q[start:][::-1]
                    if len(ring)<=2*(2*n).bit_length()+2:
                        assert len(ring)%2==0
                        return ring
    return []


def round_roots(a,b,mass,n,delta,rng):
    out = mass.copy()
    lo = np.floor(out/delta)*delta
    hi = lo+delta
    live = (out-lo>1.e-12)&(hi-out>1.e-12)
    steps = 0
    while True:
        ring = cycle(live,n,a,b)
        if not ring:
            break
        x,y = ring[::2],ring[1::2]
        inc = min(min(hi[x]-out[x]),min(out[y]-lo[y]))
        dec = min(min(out[x]-lo[x]),min(hi[y]-out[y]))
        assert min(inc,dec)>0
        move = inc if rng.random()*(inc+dec)<dec else -dec
        out[x] += move
        out[y] -= move
        live &= (out-lo>1.e-12)&(hi-out>1.e-12)
        steps += 1
    assert live.sum()<=3*n
    assert np.all(out>=-1.e-12) and np.all(abs(out-mass)<=delta+1.e-12)
    return out,steps


def main():
    rng = np.random.default_rng(1023)
    n = 32
    # Complete graph with conductance 2/n has d=1 for every distinct pair.
    # Shortcut paths lie on the binary tree. The initial flow uses the chain.
    tree = [((v-1)//2,v) for v in range(1,n)]
    chain = [(v,v+1) for v in range(n-1)]
    edges = tree+chain
    lengths = rng.uniform(1,2,len(edges))
    div = np.column_stack([np.eye(n)[u]-np.eye(n)[v] for u,v in edges])/lengths
    chains = np.diag(lengths)[n-1:]
    labels = np.zeros((n,len(edges)))
    for i,(u,v) in enumerate(tree):
        labels[v] = labels[u]
        labels[v,i] += lengths[i]
    a = np.repeat(np.arange(n//2),n//2)
    b = np.tile(np.arange(n//2,n),n//2)
    roots = (labels[b]-labels[a]).T
    mass = rng.uniform(0.01,0.12,len(a))
    truth = np.zeros(len(edges))
    parts = []

    def split(i,j,amount):
        short = labels[j]-labels[i]
        if j==i+1:
            v = chains[i]-short
        else:
            k = (i+j)//2
            v = split(i,k,amount)+split(k,j,amount)-short
        if np.any(v):
            parts.append(amount*v)
        return short

    for i,j,x in zip(a,b,mass):
        truth += x*chains[i:j].sum(axis=0)
        split(i,j,x)
    parts = np.array(parts)
    assert abs(parts@div.T).max()<1.e-10
    assert np.allclose(truth,roots@mass+parts.sum(axis=0))
    delta = .95
    q = np.minimum(1,abs(parts).sum(axis=1)/delta)
    variance = (1/q-1)@(parts*parts).sum(axis=1)
    variance += (2*(2*n).bit_length()+2)*delta*(mass@(roots*roots).sum(axis=0))
    draws = []
    steps = []
    for _ in range(300):
        out,c = round_roots(a,b,mass,n,delta,rng)
        z = roots@out + ((rng.random(len(q))<q)/q)@parts
        assert abs(div@(z-truth)).max()<1.e-9
        draws.append(z-truth)
        steps.append(c)
    mse = np.mean(np.sum(np.square(draws),axis=1))
    assert mse<variance
    print('rounding trials',len(draws),'terminal pairs',len(a),'circulations',len(parts),
          'cycle moves',sum(steps),'MSE %.5g bound %.5g'%(mse,variance))
    print('max divergence error %.4g, mean error norm %.4g'%
          (abs(np.array(draws)@div.T).max(),np.linalg.norm(np.mean(draws,axis=0))))

    # Test the integer rounding inclusions on arbitrary coordinates, even
    # when the vector need not be a gradient.
    W = roots.T
    B = abs(W).sum(axis=1).max()
    lam = rng.uniform(.005,.45,len(W))
    keep = rng.random(len(W))<lam
    rate = 0.
    hits = 0
    for _ in range(500):
        x = rng.normal(size=len(edges))*np.exp2(rng.integers(-6,7,len(edges)).astype(float))
        y = abs(W@x)
        s = 2.**rng.integers(-8,2).item()
        Z = np.sum(np.maximum(0,abs(x)-s)**2)
        r = max(s,abs(x).max()/(2+len(x)+len(y))**2)
        while r<=abs(x).max():
            u = np.where(abs(x)>2*r,np.rint(x/r),0.)
            j = np.count_nonzero(u)
            assert j*r*r<=Z+1.e-8
            test = abs(W@u)>=4*B
            hits += int(test.sum())
            assert np.all(test | (y<6*B*r)) and np.all(~test | (y>=2*B*r))
            if j:
                total,obs = lam@test,keep[test].sum()
                rate = max(rate,total/(obs+j),obs/(total+j))
            r *= 2
    assert hits>0
    print('cutoff tests 500, selected entries',hits,'max count ratio %.4g'%rate)


if __name__=='__main__':
    main()
