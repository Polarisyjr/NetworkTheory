"""Check local Dirichlet differences and their full gradient-space spectra."""
from itertools import product
from math import log2,ceil,floor,sqrt
import numpy as np


def graph(n,edges):
    grad = np.zeros((len(edges),n))
    for e,(u,v,c) in enumerate(edges):
        grad[e,u],grad[e,v] = sqrt(c),-sqrt(c)
    return grad


def grid(side,weighted,rng):
    vertices = list(product(range(side),repeat=3))
    ix = {v:i for i,v in enumerate(vertices)}
    edges = []
    for u,p in enumerate(vertices):
        for j in range(3):
            v = tuple(a+int(i==j) for i,a in enumerate(p))
            if v not in ix:
                continue
            if weighted and any(p[:j]) and rng.random()<.38:
                continue
            edges.append((u,ix[v],2.**rng.integers(-5,6) if weighted else 1.))
    return graph(len(vertices),edges)


def piece(M,i,U,p,a):
    y = np.zeros(len(p))
    ids = np.flatnonzero(U)
    if U[i]:
        y[ids] = np.linalg.solve(M[np.ix_(ids,ids)],(ids==i).astype(float))
    diff = p-y
    assert diff.min()>-1e-8 and diff.max()<=a+1e-8
    assert abs(diff@M@diff-diff[i])<1e-7
    return y


def exact_average():
    # All nested masks, including rules that depend on other active columns.
    grad = graph(4,[(0,1,1),(1,2,3),(2,3,1),(0,3,2)])
    M = np.eye(4)+3*grad.T@grad
    p = np.linalg.inv(M)
    depth = 4
    gram = np.zeros((4,4))
    means = [np.zeros((4,4)) for j in range(depth+1)]
    means_diff = np.zeros((4,4))
    probsum = 0.
    for last in product(range(depth+1),repeat=4):
        prob = 2.**(-sum(min(depth,k+1) for k in last))
        probsum += prob
        old = np.zeros_like(p)
        for j in range(depth+1):
            a = .5**j
            active = np.flatnonzero(np.array(last)>=j)
            threshold = a*(.56 if len(active)%2 else .91)
            for i in active:
                z = piece(M,i,p[:,i]>=threshold,p[:,i],a)
                dz = z-old[:,i]
                gram += prob/a*np.outer(dz,dz)
                means[j][:,i] += prob/a*z
                means_diff[:,i] += prob/a*dz
                old[:,i] = z
    assert abs(probsum-1)<1e-12
    err = abs(means[-1]-means_diff).max()
    gap = np.linalg.eigvalsh(gram-means[-1]@means[-1].T/(depth+1)).min()
    assert err<1e-11 and gap>=-1e-10
    print('nested_masks=625 telescope_error=%.2g min_Jensen_gap=%.4g' % (err,gap))


def recover(p,active,a,rng,solve=None):
    # Bucket and bit tests, using columns of p only via products p @ rhs.
    n = p.shape[0]
    reps,buckets,bits = (24 if solve is None else 12),16,(n-1).bit_length()
    group = rng.integers(buckets,size=(reps,len(active)))
    rhs = np.zeros((n,reps,buckets,bits+1))
    for r in range(reps):
        rhs[active,r,group[r],0] = 1
        for j in range(bits):
            rhs[active,r,group[r],j+1] = (active>>j)&1
    flat = rhs.reshape(n,-1)
    results = (p@flat if solve is None else solve(flat)).reshape(rhs.shape)
    estimates = results[:,:,:,0]
    names = np.sum((2*results[:,:,:,1:]>estimates[:,:,:,None])*(1<<np.arange(bits)),axis=3)
    ids = {i:j for j,i in enumerate(active)}
    answer = np.zeros((n,n),dtype=bool)
    for v in range(n):
        for i in set(names[v][estimates[v]>.75*a]):
            if i in ids and estimates[v,np.arange(reps),group[:,ids[i]]].min()>.75*a:
                answer[v,i] = True
    assert np.all(answer[:,active] | (p[:,active]<=a))
    assert np.all(p[answer]>=.5*a)
    return answer


def sketches(rng):
    grad = grid(4,True,rng)
    n = grad.shape[1]
    p = np.linalg.inv(np.eye(n)+grad.T@grad)
    count = 0
    for j in range(7):
        a = .5**j
        for _ in range(3):
            active = np.flatnonzero(rng.random(n)<a)
            count += recover(p,active,a,rng).sum()
    print('bucket_trials=21 accepted_pairs=%d' % count)


def trial(name,grad,rng,reps,hashed=False):
    lap = grad.T@grad
    n = len(lap)
    lam,U = np.linalg.eigh(lap)
    assert lam[1]>1e-10
    eig = lam[1:]
    basis = U[:,1:]
    times = [2.**j for j in range(ceil(-log2(lam[-1])),ceil(-log2(lam[1]))+1)]
    depth = ceil(log2(1000*n*len(times)))
    M = [np.eye(n)+t*lap for t in times]
    P = list(map(np.linalg.inv,M))
    gram = np.zeros((n,n))
    overlap = np.zeros(n)
    emax,cols = 0.,0
    for _ in range(reps):
        for t,m,p in zip(times,M,P):
            active = np.arange(n)
            old = np.zeros_like(p)
            prev_area = np.zeros_like(p,dtype=bool)
            for j in range(depth+1):
                if len(active)==0:
                    break
                a = .5**j
                # Direct threshold oracle for spectra. The bucket code is checked separately.
                if hashed:
                    area = recover(p,active,a,rng,lambda rhs: np.linalg.solve(m,rhs))[:,active]
                else:
                    area = p[:,active] >= (.5+.5*rng.random())*a
                for index,i in enumerate(active):
                    prev_area[:,i] |= area[:,index]
                    y = piece(m,i,prev_area[:,i],p[:,i],a)
                    z = sqrt(t/a)*(y-old[:,i])
                    assert z.min()>-1e-6
                    old[:,i] = y
                    if not np.any(z):
                        continue
                    emax = max(emax,z@lap@z)
                    gram += np.outer(z,z)
                    overlap += z>0
                    cols += 1
                active = active[rng.random(len(active))<.5]
    assert emax<=6.00001
    reduced = basis*np.sqrt(eig)
    frame = reduced.T@(gram/reps)@reduced
    vals = np.linalg.eigvalsh(frame)
    assert vals[0]>0 and vals[-1] <= 12*max(overlap)/reps
    print('%s n=%d m=%d t=%d reps=%d cols/rep=%.1f max_vertex/rep=%.2f max_col_sq=%.4g spectrum=[%.5g,%.5g] slow=%.5g'
          % (name,n,len(grad),len(times),reps,cols/reps,max(overlap)/reps,
             emax,vals[0],vals[-1],frame[0,0]))


if __name__=='__main__':
    rng = np.random.default_rng(923)
    exact_average()
    sketches(rng)
    trial('bucket_path',graph(12,[(i,i+1,1.) for i in range(11)]),rng,8,True)
    rng = np.random.default_rng(891)
    for side in [3,4]:
        trial('cube',grid(side,False,rng),rng,20)
        trial('holes',grid(side,True,rng),rng,20)
    trial('path',graph(90,[(i,i+1,1.) for i in range(89)]),rng,20)
    edges = [(i,i+1,1.) for i in range(47)]
    edges += [(i,i+1,2.**14) for i in range(47) if i!=23]
    trial('bridge',graph(48,edges),rng,20)
