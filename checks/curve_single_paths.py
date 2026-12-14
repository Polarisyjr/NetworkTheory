"""Dense replay of the sparse inverse-to-shortcuts construction and split tests."""
import math
from collections import Counter
import numpy as np
from curve_cross_transfer import grid
from curve_price_paths import distances
from curve_terminal_particles import pinv, sqrt_psd


class Boxes:
    """Precompute all column epochs, compare membership directly on tiny graphs."""
    def __init__(self, X, g, h, b, t, E):
        self.g = g
        self.width = 4*g*h
        shifts = (4*np.arange(g)+2)*h
        ok = np.ones((len(X),g),bool)
        self.data = []
        for s in range(E+1):
            value = X*max(1.,2.**(s-b)/math.sqrt(t))
            y = value[:,:,None]-shifts
            rem = y % self.width
            ok &= np.all(np.minimum(rem,self.width-rem)>h,axis=1)
            self.data.append(np.floor(y/self.width).astype(np.int64))
        assert ok.any(axis=1).all()
        self.pick = ok.argmax(axis=1)
        self.same = np.ones((len(X),len(X),g),bool)
        self.refine(0,np.arange(X.shape[1]))

    def refine(self, s, cols):
        if not len(cols):
            return 0
        q = self.data[s][:,cols,:]
        old = self.same.sum()
        self.same &= (q[:,None]==q[None,:]).all(axis=2)
        return int(old-self.same.sum())


class Links:
    def __init__(self, boxes):
        self.box = boxes
        self.order = []
        self.rank = {}
        self.records = {}

    def admit(self, v):
        pos = len(self.order)
        self.rank[v] = pos
        self.order.append(v)
        batch = Counter()
        for k in range(pos.bit_length()):
            if not (pos>>k)&1:
                continue
            start = (pos>>(k+1))<<(k+1)
            ids = np.array(self.order[start:start+(1<<k)])
            same = self.box.same[v,ids]
            pick = np.where(same.any(axis=0),ids[same.argmax(axis=0)],-1)
            self.records[v,k] = pick
            for w,count in Counter(pick.tolist()).items():
                if w != -1:
                    batch[v,w] += count
        return batch

    def route(self, x, y, copy=None, height=None):
        if x==y:
            return [x]
        if copy is None:
            copy = self.box.pick[x]
            assert self.box.same[x,y,copy]
        if self.rank[x]<self.rank[y]:
            return self.route(y,x,copy,height)[::-1]
        k = (self.rank[x]^self.rank[y]).bit_length()-1
        assert height is None or k<height
        w = self.records[x,k][copy]
        assert w>=0
        return [x]+self.route(w,y,copy,k)


def split_test():
    rng = np.random.default_rng(470)
    n = 45
    box = Boxes(np.zeros((n,1)),4,1.,0,1.,0)
    links = Links(box)
    labels = np.zeros((n,4),int)
    old = []
    for i in range(n):
        links.admit(i)
        for j,c in zip(*np.where(box.same[i,:i])):
            old.append((i,j,c))
        for c in range(4):
            labels[rng.choice(n,3,replace=False),c] = i+1
        box.same &= labels[:,None]==labels[None,:]
    broken = hops = 0
    for x,y,c in old:
        p = links.route(x,y,c)
        assert p[0]==x and p[-1]==y and len(p)-1<=6
        if box.same[x,y,c] and any(not box.same[x,w,c] for w in p):
            broken += 1
        hops = max(hops,len(p)-1)
    assert broken>0
    print('split history',len(old),'queries,',broken,
          'still together with departed intermediates, max hops',hops)


def schur(L, T):
    out = np.setdiff1d(np.arange(len(L)),T)
    S = L[np.ix_(T,T)]
    if len(out):
        q = L[np.ix_(out,T)]
        S -= q.T@np.linalg.solve(L[np.ix_(out,out)],q)
    return S


def run(name, L, B, stress=0):
    n,a = B.shape
    l = (n-1).bit_length()
    K = 2**(a-1).bit_length()
    sigma = 2*K
    X = sigma*B
    d = distances(sqrt_psd(pinv(L)))
    base = abs(X[:,None]-X[None,:]).max(axis=2)
    assert np.all(base>=d-1.e-9) and np.all(base<=sigma*K*d+1.e-9)
    spec = np.linalg.eigvalsh(B.T@L@B)
    assert spec[-1]<=K and spec[-n+1]>=1/K
    b = math.ceil(math.log(a,4))+(4 if stress else 0)
    E = b+2
    g = 2**(K*(E+1)).bit_length()
    C0 = 4*g
    D = 4*sigma*K*C0
    F = 8*g*D
    t = 4.**np.arange(-36 if stress else -math.ceil(math.log(n,4)),2)
    cap = g*l*(1+5*g*len(t))
    M = 16*cap
    loads = np.zeros(a)
    H = np.zeros_like(L)
    counts = Counter()
    scale = np.ceil(np.log2(np.where(base>0,base,1))).astype(int)
    for exp in sorted(set(scale[np.triu_indices(n,1)])):
        r = 2.**int(exp)
        initial = Boxes(X,g,r,0,1.,0)
        centers = initial.same.argmax(axis=1)
        pairs = sorted({tuple(sorted((u,int(v)))) for u in range(n)
                        for v in centers[u] if v!=u})
        if not pairs:
            continue
        u,v = np.array(pairs).T
        assert np.all(base[u,v]<=C0*r)
        net = [Boxes(X,g,2*D*r,b,s,E) for s in t]
        links = [Links(Boxes(X,g,(2*F+4*D)*r,b,s,E)) for s in t]
        length = links[0].box.width
        threshold = (stress/length**2 if stress else M)
        epoch = np.zeros(a,int)
        money = 4.**(epoch-b)
        cost = 0.
        local = np.zeros(a)
        Q = [set() for _ in t]
        todo = [(0,x) for x in range(n)]
        while True:
            if todo:
                j,x = todo.pop()
                if x in links[j].rank:
                    continue
                batch = links[j].admit(x)
                inc = np.zeros(a)
                for (x,y),c in batch.items():
                    delta = B[x]-B[y]
                    charge = (delta/length)**2
                    assert sigma*max(abs(delta)*np.maximum(1,np.sqrt(money/t[j])))<=length
                    assert charge@money<=t[j]*(1+1.e-10)
                    inc += c*charge
                    counts['edges'] += c
                    z = (np.eye(n)[x]-np.eye(n)[y])/length
                    H += c*np.outer(z,z)
                loads += inc
                cost += inc@money
                local += inc
                upd = np.flatnonzero(local>=threshold)
                if len(upd):
                    local[upd] = 0
                    epoch[upd] += 1
                    money[upd] *= 4
                    counts['raises'] += len(upd)
                    if name=='undercut' and money.sum()>=2:
                        print('deliberately small threshold, stopped at total price',money.sum())
                        return 'crossed'
                    assert max(epoch)<=E and money.sum()<2, (epoch,money.sum(),threshold)
                    for s in np.unique(epoch[upd]):
                        ids = upd[epoch[upd]==s]
                        for main,aux in zip(net,links):
                            counts['splits'] += main.refine(s,ids)+aux.box.refine(s,ids)
                assert money.sum()<=1+3*cost/threshold+1.e-8
                assert cost<=cap*(1+money.sum())
                continue

            # Slow global scan in place of maintaining the two queues.
            scaled = X[None,:,:]*np.maximum(1,np.sqrt(money/t[:,None]))[:,None,:]
            dist = abs(scaled[:,:,None]-scaled[:,None,:]).max(axis=3)
            bad = dist[:,u,v]>4*D*r
            assert not bad[-1].any()
            reps = []
            for j,box in enumerate(net):
                active = np.unique(np.array(pairs)[bad[j]])
                pick = box.pick
                same = box.same[np.arange(n),:,pick]
                assert np.all(same | (dist[j]>2*D*r))
                same &= pick[:,None]==pick[None,:]
                row = {}
                for x in active:
                    options = [y for y in sorted(Q[j]) if same[x,y]]
                    if not options:
                        Q[j].add(x)
                        counts['reps'] += 1
                        todo.extend([(j,x),(j+1,x)])
                        break
                    row[x] = options[0]
                if todo:
                    break
                reps.append(row)
            if not todo:
                break

        for j,box in enumerate(net):
            assert len(Q[j])*t[j]<=g*money.sum()+1.e-10
            for c in sorted({box.pick[x] for x in Q[j]}):
                ids = sorted(x for x in Q[j] if box.pick[x]==c)
                assert all(dist[j,x,y]>2*D*r for x in ids for y in ids if x!=y)
                W = [next(y if x==z else x for (x,y),live in zip(pairs,bad[j])
                          if live and z in (x,y)) for z in ids]
                T = sorted(set(ids+W))
                S = schur(L,T)
                cones = np.maximum(0,D*r-dist[j,ids][:,T])
                assert np.all(np.diag(cones@S@cones.T)>=(D/C0)**2*(1-1.e-7))
                tr = -.5*np.sum(S*d[np.ix_(T,T)]**2)
                assert abs(tr-len(T)+1)<1.e-6
                assert len(ids)*t[j]<=money.sum()+1.e-10
                counts['cones'] += len(ids)
        paths = {}
        for ix,(x,y) in enumerate(pairs):
            sides = [[x],[y]]
            for j,aux in enumerate(links):
                if not bad[j,ix]:
                    mid = aux.route(sides[0][-1],sides[1][-1])
                    path = sides[0][:-1]+mid+sides[1][-2::-1]
                    assert path[0]==x and path[-1]==y and len(path)-1<=(2*j+1)*l
                    assert all(H[i,k]<0 for i,k in zip(path,path[1:]))
                    paths[x,y] = len(path)-1
                    break
                for side in sides:
                    side.extend(aux.route(side[-1],reps[j][side[0]])[1:])
        for x,y in zip(*np.where(np.triu(scale==exp,1))):
            z = centers[x,initial.pick[x]]
            assert initial.same[x,y,initial.pick[x]]
            hops = sum(paths[tuple(sorted((w,z)))] for w in (x,y) if w!=z)
            assert 1<=hops<=2*(2*len(t)-1)*l
            counts['hops'] = max(counts['hops'],hops)
            counts['pairs'] += 1
    assert counts['pairs']==n*(n-1)//2
    assert np.allclose(np.diag(B.T@H@B),loads,rtol=1.e-7,atol=1.e-100)
    white = sqrt_psd(pinv(L))
    worst = np.linalg.eigvalsh(white@H@white)[-1]
    assert worst<=2*K*K*max(loads)
    if stress:
        assert counts['raises'] and counts['splits'] and counts["cones"], counts
    print(name, 'n',n,*(k+'='+str(counts[k]) for k in
          ('pairs','edges','cones','raises','splits','hops')),
          'spectral/(2K^2 load)=%.5g'%(worst/(2*K*K*max(loads))))


if __name__=='__main__':
    split_test()
    points,edges,f = grid(2)
    weights = np.array([.007 if x[0]!=y[0] else 1 for x,y in edges])
    L = (f*weights)@f.T
    B = sqrt_psd(pinv(L))
    run('weak cube',L,B)
    ids = [0,1,3,4,6,7]
    run('terminal subset',schur(L,ids),B[ids])
    run('cube stress',L,B,10000)
    assert run('undercut',L,B,100) == 'crossed'
