"""Dense comparison for pair packing, matrix weights, and terminal graphs."""
from collections import defaultdict
from math import ceil,log2,sqrt
import numpy as np

from curve_resolvent_frame import grid,piece


def exp_sym(A):
    s,U = np.linalg.eigh(A)
    return (U*np.exp(s))@U.T


def blocks(u,replicas):
    # Only group labels are used in this part.
    for axis in u.T:
        for j in range(-15,ceil(log2(max(1.,np.ptp(axis))))+1):
            a = 2.**j
            groups = defaultdict(list)
            for i,key in enumerate(np.floor(axis/a).astype(int)):
                groups[key].append(i)
            for key,left in list(groups.items()):
                for gap in range(2,6):
                    right = groups.get(key+gap)
                    if right:
                        for _ in range(replicas):
                            yield a,left,right


def refine(groups,codes):
    new = []
    for label,left,right in groups:
        parts = defaultdict(lambda:[[],[]])
        for side,ids in enumerate([left,right]):
            for i in ids:
                parts[tuple(codes[label][i])][side].append(i)
        for l,r in parts.values():
            if l and r:
                new.append((label,l,r))
    return new


def apply_blocks(groups,Z,q):
    out = np.zeros_like(Z)
    weight = 0.
    for label,l,r in groups:
        out[l] += len(r)*Z[l]-Z[r].sum(axis=0)
        out[r] += len(l)*Z[r]-Z[l].sum(axis=0)
        weight += len(l)*len(r)*q[label]
    return out,weight


def lap(n,i,j,weights=None):
    ix = np.bincount(i*n+j,weights,minlength=n*n).reshape(n,n)
    ix = ix+ix.T
    return np.diag(ix.sum(axis=1))-ix


def pack(B,u,rng,stats,audit=False):
    n,d = B.shape
    # Reduced constants and exact matrix exponentials, no random projections.
    W,goal,alpha = 0.,1.,.18
    S,L = np.zeros((d,d)),np.zeros((n,n))
    initial = list(blocks(u,2))
    if not initial:
        return None
    q = np.array([a*a for a,_,_ in initial])
    groups = [(id,l,r) for id,(_,l,r) in enumerate(initial)]
    label,i,j = np.array([(id,x,y) for id,l,r in groups for x in l for y in r]).T
    assert np.all(np.sum((u[i]-u[j])**2,axis=1)+1e-10>=q[label])
    if audit:
        check = np.zeros((n,n))
        np.maximum.at(check,(i,j),q[label])
        dist = ((u[:,None,:]-u[None,:,:])**2).sum(axis=2)
        assert np.all(dist<=16*d*(check+check.T)+1e-6)
    first = B.T@lap(n,i,j)@B
    eta0 = eta = .04/max(.04,np.linalg.norm(first,2))
    for step in range(320):
        Y = exp_sym(S/2)
        v = B@Y/np.linalg.norm(Y)
        # All later tests use the same shifts for the implicit and dense versions.
        ids,local = np.unique(label,return_inverse=True)
        origin = rng.random((len(ids),1,d))
        codes = np.floor(v[None,:,:]*np.sqrt(d/q[ids])[:,None,None]+origin)
        if audit:
            groups = refine(groups,dict(zip(ids,codes)))
        keep = (codes[local,i]==codes[local,j]).all(axis=1)
        stats['pruned'] += len(i)-int(keep.sum())
        label,i,j = label[keep],i[keep],j[keep]
        C = lap(n,i,j)
        cost = q[label].sum()
        if audit:
            flow,amount = apply_blocks(groups,B,q)
            assert np.allclose(flow,C@B) and np.isclose(cost,amount)
            stats['block_checks'] += 1
        if not len(i):
            return None
        assert np.all(np.sum((v[i]-v[j])**2,axis=1)<=q[label]+1e-10)
        rate = min(eta,(goal-W)/cost)
        delta = rate*B.T@C@B
        assert np.linalg.eigvalsh(eta0*first+alpha*S-delta).min()>-1e-8
        assert np.linalg.eigvalsh(delta).max()<=1+1e-8
        L += rate*C
        S += delta
        W += rate*cost
        assert np.log(np.trace(exp_sym(S)))<np.log(d)+2*W+1e-8
        if W>=goal-1e-12:
            assert np.trace(u.T@L@u)>=goal-1e-9
            assert np.linalg.eigvalsh(S).max()<4*goal+1e-8
            assert np.allclose(B.T@L@B,S)
            return L/(4*goal)
        eta *= 1+alpha
    raise AssertionError('trial packing cap exceeded')


def recover(B,rng,scaled):
    n,d = B.shape
    stats = defaultdict(int)
    L = np.zeros((n,n))
    U,s,_ = np.linalg.svd((B-B.mean(axis=0)).T,full_matrices=False)
    basis = U[:,s>1e-9]
    for it in range(48):
        X = B.T@L@B
        Y = exp_sym(-X/2)
        trace = np.linalg.norm(Y@basis)**2
        u = B@Y
        for j in range(0,-72,-3):
            theta = 2.**j
            Z = pack(B,(u-u[0])/sqrt(theta),rng,stats,it==0)
            if Z is not None:
                break
            stats['empty'] += 1
        assert Z is not None
        gain = np.trace(u.T@Z@u)
        assert gain>=theta/4-1e-9
        top = np.linalg.eigvalsh(B.T@Z@B).max() if scaled else 1.
        L += Z/top
        new = np.linalg.norm(exp_sym(-B.T@L@B/2)@basis)**2
        assert new<=trace-gain/2+1e-9
    vals = np.linalg.eigvalsh(basis.T@B.T@L@B@basis)
    assert vals.min()>1e-7
    print('terminals=%d outer=48 empty=%d pruned=%d block_checks=%d range=[%.5g,%.5g]'
          %(n,stats['empty'],stats['pruned'],stats['block_checks'],vals.min(),vals.max()))
    return L


def build_factor(L,rng):
    # Dense full-region reference implementation of the local differences.
    lam = np.linalg.eigvalsh(L)
    times = range(ceil(-log2(lam[-1])),ceil(-log2(lam[1]))+1)
    out = []
    reps = 20
    n = len(L)
    for k in times:
        A = np.eye(n)+2.**k*L
        P = np.linalg.inv(A)
        for _ in range(reps):
            ids = np.arange(n)
            prev = np.zeros((n,n))
            for j in range(22):
                a = 2.**-j
                for i in ids:
                    y = piece(A,i,P[:,i]>=.75*a,P[:,i],a)
                    if np.any(y!=prev[:,i]):
                        out.append((y-prev[:,i])*sqrt(2.**k/(a*reps)))
                    prev[:,i] = y
                ids = ids[rng.random(len(ids))<.5]
                if not len(ids):
                    break
    return np.array(out).T


def ratio(L,K):
    vals,U = np.linalg.eigh(K)
    sub = U[:,1:]/np.sqrt(vals[1:])
    spec = np.linalg.eigvalsh(sub.T@L@sub)
    assert spec.min()>1e-9
    return spec.max()/spec.min()


def trial(weighted,rng):
    grad = grid(3,weighted,rng)
    L = grad.T@grad
    B = build_factor(L,rng)
    # Choose terminals after computing B. Extra zero columns test the hidden kernel.
    ids = np.r_[0,np.argsort(np.linalg.norm(B[1:-1],axis=1))[-4:]+1,len(L)-1]
    outside = np.setdiff1d(np.arange(len(L)),ids)
    cross = L[np.ix_(ids,outside)]
    schur = L[np.ix_(ids,ids)]-cross@np.linalg.solve(L[np.ix_(outside,outside)],cross.T)
    BT = B[ids]
    compressed = np.linalg.cholesky(BT@BT.T+1e-13*np.eye(len(ids)))
    cover = np.pad(compressed,((0,0),(0,2)))
    assert np.allclose(BT@BT.T,cover@cover.T)
    seed = int(rng.integers(2**31))
    for scaled in [False,True]:
        H = recover(cover,np.random.default_rng(seed),scaled)
        cond = ratio(H,schur)
        fast = np.linalg.eigvalsh(cover.T@H@cover)[-len(ids)+1:]
        H = H/fast.min()
        edge = np.eye(len(ids))[0]-np.eye(len(ids))[-1]
        addition = 1000*np.outer(edge,edge)
        print('grid3 weighted=%d columns=%d scaled=%d schur_cond=%.5g plus_cond=%.5g'
              %(weighted,B.shape[1],scaled,cond,ratio(H+addition,schur+addition)))


if __name__=='__main__':
    rng = np.random.default_rng(885)
    trial(False,rng)
    trial(True,np.random.default_rng(977))
