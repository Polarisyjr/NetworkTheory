"""Small reference computations. No dynamic min-ratio data structure."""
from itertools import combinations
import numpy as np


def extraction(rng):
    # Direct chords realize a complete unit metric. A factor 1..2 on the
    # edge lengths permits nonuniform weights and a closed-walk stretch of 2.
    n = 22
    edges = list(combinations(range(n),2))
    idx = {e:i for i,e in enumerate(edges)}
    length = rng.choice([1,2],len(edges))
    div = (np.eye(n)[[i for i,j in edges]]-np.eye(n)[[j for i,j in edges]]).T/length
    depth = 10
    copies = 2**depth
    smallest = float('inf')
    seen = []
    for _ in range(180):
        y = rng.integers(-9,10,len(edges))
        labels = rng.integers(n,size=copies+1)
        labels[-1] = labels[0]
        potential = rng.integers(-50,51,(depth+1,n))
        potential[0] = 0
        shift = np.cumsum(potential,axis=0)

        def edge(u,v):
            if u==v:
                return None,0
            if u>v:
                return idx[v,u],-1
            return idx[u,v],1

        def chord(u,v):
            z = np.zeros(len(edges))
            i,sign = edge(u,v)
            if sign:
                z[i] = length[i]*sign
            return z

        # Build aggregates bottom-up, charging repeated traversals in full.
        vals = [edge(i,j) for i,j in zip(labels[:-1],labels[1:])]
        gains = [np.array([length[i]*s*y[i] if s else 0 for i,s in vals])]
        costs = [np.array([length[i] if s else 0 for i,s in vals])]
        for j in range(1,depth+1):
            step = 2**j
            diff = potential[j,labels[:-1:step]]-potential[j,labels[step::step]]
            gains.append(gains[-1].reshape(-1,2).sum(axis=1)+diff)
            costs.append(costs[-1].reshape(-1,2).sum(axis=1)+rng.integers(0,2,len(diff)))
        if gains[-1][0]==0:
            continue
        sign = -np.sign(gains[-1][0])
        initial = abs(gains[-1][0])/costs[-1][0]

        def view(j,i):
            u,v = labels[i<<j],labels[(i+1)<<j]
            true = gains[j][i]-shift[j,u]+shift[j,v]
            route = sign*chord(u,v)
            return -sign*true+y@route,route,costs[j][i]

        i = 0
        for j in range(depth,0,-1):
            target,old,total = view(j,i)
            kids = [view(j-1,2*i+h) for h in range(2)]
            assert kids[0][2]+kids[1][2]<=total
            c = kids[0][1]+kids[1][1]-old
            score = -y@c
            assert target==score+kids[0][0]+kids[1][0]
            assert np.all(div@c==0)
            assert abs(c).sum()<=4*total
            if score*(j+1)>=target:
                ratio = score/abs(c).sum()
                assert ratio>=initial/(4*(depth+1))
                seen.append(depth+1-j)
                smallest = min(smallest,ratio/initial)
                break
            i = 2*i+max(range(2),key=lambda h:kids[h][0]/max(1,kids[h][2]))
        else:
            raise AssertionError('a single edge equals its direct chord')
    assert len(seen)>150 and max(seen)>2
    print('extraction',len(seen),'walks of',copies,'steps, max levels',max(seen),
          'min ratio relative to input %.5f'%smallest)


def query(rng,d):
    # Parallel two-edge paths, each circulation decomposes into path exchanges.
    path = np.repeat(np.eye(d),2,axis=0)
    ell = rng.choice([1,2],2*d)
    F = np.zeros((d+2,2*d))
    for i in range(d):
        F[0,2*i],F[-1,2*i+1] = 1,-1
        F[i+1,2*i:2*i+2] = [-1,1]
    F /= ell
    normpath = path*ell[:,None]
    b = np.eye(d+2)[0]-np.eye(d+2)[-1]
    z0 = normpath[:,:3]@np.array([13,2,1])/16
    coeff = 1/(normpath**2).sum(axis=0)
    opt = normpath@(coeff/coeff.sum())
    V = np.linalg.norm(opt)
    U = abs(z0).sum()+abs(opt).sum()
    R = U
    cycles = np.array([normpath[:,i]-normpath[:,j] for i,j in combinations(range(d),2)])
    cycles /= abs(cycles).sum(axis=1)[:,None]
    assert abs(F@cycles.T).max()<1.e-14
    s = 2**int(np.ceil(np.log2((4*U/V)**2)))
    groups = []
    for l in range(-4,2):
        val = 2.**l
        ids = np.flatnonzero(np.floor(abs(z0)/val).astype(int)%2)
        if ids.size:
            v = np.zeros_like(z0)
            v[ids] = np.sign(z0[ids])*val
            groups.append((ids,val,v))
    assert np.allclose(sum(g[2] for g in groups),z0)
    transfer = F.T@np.linalg.pinv(F@F.T,hermitian=True)
    errmax = 0.
    def trial(deterministic):
        nonlocal errmax
        y = np.zeros_like(z0)
        counts = np.zeros((len(groups),len(z0)))
        sampled = np.zeros_like(z0)
        correction = np.zeros_like(z0)
        prefix = np.cumsum(abs(z0))
        for j in range(s):
            scores = cycles@y
            best = abs(scores).argmax()
            c = -np.sign(scores[best])*cycles[best]
            assert y@(R*c+z0-opt)<1.e-7
            step = np.zeros_like(z0)
            if deterministic:
                before = y@y
                after = 0.
                for h,(ids,val,v) in enumerate(groups):
                    r = counts[h]-j*v
                    before += r@r
                    key = np.sign(z0[ids])*(y+counts[h])[ids]
                    assert np.allclose(key-j*val,np.sign(z0[ids])*(y+r)[ids])
                    e = ids[np.argmin(key)]
                    take = np.sign(z0[e])*len(ids)*val
                    assert (y[e]+r[e])*take<=(y+r)@v+1.e-7
                    step[e] += take
                    counts[h,e] += take
                    r = counts[h]-(j+1)*v
                    after += r@r
            else:
                e = np.searchsorted(prefix,rng.random()*U,side='right')
                if e<len(y):
                    step[e] = U*np.sign(z0[e])
            y += step+R*c
            correction += R*c
            sampled += step
            if deterministic:
                assert y@y+after<=before+2*V*np.sqrt(before)+(R+U)**2+4*U**2+1.e-7
        z = z0+correction/s
        assert np.allclose(z,y/s+z0-sampled/s)
        errmax = max(errmax,abs(F@z-b).max(),abs(transfer@(F@z)-opt).max())
        assert errmax<1.e-9
        return z@z/(V*V),np.linalg.norm(F@(y/s)-b)

    exact,unfixed = trial(True)
    assert exact<=4*(1+len(groups))
    trials = np.array([trial(False) for _ in range(32)])
    assert trials[:,0].mean()<4
    print('paths',d,'steps',s,'energy/opt initial %.4f deterministic %.4f random mean %.4f'%
          (z0@z0/V**2,exact,trials[:,0].mean()))
    print('unrepaired divergence deterministic %.5g random mean %.5g, max repaired error %.4g'%
          (unfixed,trials[:,1].mean(),errmax))


if __name__=='__main__':
    rng = np.random.default_rng(512)
    extraction(rng)
    for d in (6,12,20):
        query(rng,d)
