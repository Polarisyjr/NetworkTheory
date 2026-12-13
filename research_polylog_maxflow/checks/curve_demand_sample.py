"""Enumerate means and diagonal second moments; no stochastic tail estimates."""
import numpy as np
from curve_oblique import branch, star_pieces, incidence, norm

rng = np.random.default_rng(128736)


def packet(A):
    # Dense version of the column sampler. Omit entries below roundoff only
    # when the matrix is zero, keep the null outcome in every column.
    W = abs(A)
    if not np.any(W):
        return W
    C = 2*norm(W)
    v, w = np.ones(W.shape[1]), np.ones(W.shape[0])
    for _ in range(40):
        v, w = 1+W.T@w/C, 1+W@v/C
    prob = W*w[:,None]/(C*v[None,:])
    assert np.max(prob.sum(0)) <= 1+1e-10
    second = np.divide(A*A, prob, out=np.zeros_like(A), where=prob>0)
    assert np.max(second.sum(1))<=C*C*(1+1e-10)
    return second


class Paths:
    """Precompute rooted paths as intervals on heavy chains."""
    def __init__(self, details, D, s):
        adj = details['forest']
        n = len(adj)
        order = list(details['portals'])
        self.roots = details['roots']
        parent = [-1]*n
        up_edge = [-1]*n
        for u in order:
            for v,e in adj[u]:
                if v!=parent[u]:
                    parent[v], up_edge[v] = u,e
                    order.append(v)
        assert len(set(order))==len(order)==n
        size = [1]*n
        heavy = [-1]*n
        for v in reversed(order):
            u = parent[v]
            if u>=0:
                size[u] += size[v]
                if heavy[u]<0 or size[heavy[u]]<size[v]:
                    heavy[u] = v
        self.parent = parent
        self.head = [-1]*n
        self.pos = [-1]*n
        self.edge = []
        self.sign = []
        for u in order:
            a = parent[u]
            if a<0 or heavy[a]!=u or parent[a]<0:
                v = u
                while v>=0 and parent[v]>=0:
                    self.head[v] = u
                    self.pos[v] = len(self.edge)
                    e = up_edge[v]
                    self.edge.append(e)
                    self.sign.append(D[v,e])
                    v = heavy[v]
        self.s = s
        self.prefix = np.r_[0,np.cumsum(s[self.edge]**2)]

    def demand_load(self,b):
        events = {}
        reduced = np.zeros(1+max(self.roots))
        for v in np.flatnonzero(b):
            z = b[v]
            reduced[self.roots[v]] += z
            while self.parent[v]>=0:
                h = self.head[v]
                a, end = self.pos[h],self.pos[v]+1
                events[a] = events.get(a,0)+z
                events[end] = events.get(end,0)-z
                v = self.parent[h]
        # Enumerate intervals to verify the sampling law, expand only for comparison.
        y = np.zeros_like(self.s)
        start, value, energy = 0,0.,0.
        for end,change in sorted(events.items()):
            energy += value**2*(self.prefix[end]-self.prefix[start])
            for i in range(start,end):
                e = self.edge[i]
                y[e] = self.s[e]*value*self.sign[i]
            start,value = end,value+change
        assert abs(value)<1e-12 and np.isclose(energy,y@y)
        return y,reduced


def local_second(z):
    a = z@z
    if not a:
        return np.zeros_like(z)
    prob = z*z/a
    assert abs(sum(prob)-1)<1e-12
    value = np.divide(z,prob,out=np.zeros_like(z),where=prob>0)
    assert norm(prob*value-z)<1e-12
    return prob*value*value


class Node:
    def __init__(self,n,edges,s,depth):
        self.D = incidence(n,edges)
        self.s = s
        self.F = self.D/s
        self.inv = np.linalg.pinv(self.F)
        self.J = self.inv@self.F
        self.H = np.zeros_like(self.J)
        self.parts = []
        self.depth = depth
        weights = np.exp2(rng.integers(-3,4,len(s)))
        self.r = 5 if depth==2 else 3
        self.load = np.zeros_like(self.J)
        self.mats = []
        for i in range(self.r):
            k = 40 if depth else 2**35
            details = {}
            B,L,C,E,sc,z,_ = branch(n,edges,s,k,weights,details=details)
            paths = Paths(details,self.D,s)
            weights *= 1+np.ceil(z)/(8*k)
            self.H += B/self.r
            self.load += B/self.r
            if not E:
                self.parts.append((B,paths,None,None,None,None))
                continue
            v = int(max(max(pair) for pair in E)+1)
            A,G,Gt,e1,s1 = star_pieces(v,E,sc,32768)
            child = Node(int(max(max(pair) for pair in e1)+1),e1,s1,depth-1)
            V = L@Gt
            transfer = child.F@A@C
            assert norm(transfer@self.J-transfer)<1e-9
            self.parts.append((B,paths,V,transfer,child,slice(sum(a.shape[1] for a in self.mats),
                                                         sum(a.shape[1] for a in self.mats)+V.shape[1])))
            self.mats.append(V)
            self.H += V@child.H@A@C/self.r
        if self.mats:
            self.second = packet(np.hstack(self.mats))
        assert norm(self.F@self.H-self.F)<1e-7 and norm(self.H@self.J-self.H)<1e-8

    def check(self,b):
        x = self.inv@b
        energy = x@x
        assert energy>0
        cur = np.zeros_like(x)
        diag = np.zeros_like(x)
        terms = []
        for B,paths,V,transfer,child,sl in self.parts:
            z,reduced = paths.demand_load(b)
            assert norm(z-B@x)<1e-8
            cur += z/self.r
            diag += local_second(z)/self.r
            if child is None:
                continue
            bj = np.pad(reduced,(0,len(child.D)-len(reduced)))
            assert norm(bj-transfer@x)<1e-8
            assert np.count_nonzero(bj)<=np.count_nonzero(b)
            if not np.any(bj):
                continue
            y,d,e = child.check(bj)
            # Artificially disturbed positive estimates, within a factor two.
            terms.append((V,sl,y,d,e,e*rng.uniform(.5,2.)))
        if self.depth:
            mass = sum(t[-1] for t in terms)
            increment = np.zeros_like(x)
            for V,sl,y,d,e,est in terms:
                prob = est/mass
                assert e/prob<=4*sum(t[-2] for t in terms)+1e-12
                cur += prob*(V@y)/(self.r*prob)
                increment += prob*(self.second[:,sl]@d)/(self.r*prob)**2
            if terms:
                child_K = max(np.max(t[3])/t[4] for t in terms)
                bound = child_K*max(t[4]*mass/t[5] for t in terms)
                bound *= np.max(self.second.sum(1))/self.r**2
                assert np.max(increment)<=bound+1e-10
            diag = 2*(diag+increment)
        assert norm(cur-self.H@x)<1e-8
        assert np.min(diag-cur**2)>=-1e-10
        return cur,diag,energy


def grid():
    n = 27
    edges = []
    for i in range(n):
        opts = [i-d for d in [1,3,9] if i//d%3]
        for h,j in enumerate(opts):
            if h==0 or rng.random()<.8:
                edges.append((j,i))
    root = Node(n,edges,np.exp2(rng.integers(-1,2,len(edges))),2)
    J = root.J
    second = packet(J)
    test = [np.eye(n)[0]-np.eye(n)[-1],
            np.eye(n)[1]-np.eye(n)[2]+3*np.eye(n)[6]-3*np.eye(n)[20],
            np.arange(n,dtype=float)-(n-1)/2]
    y = rng.normal(size=len(edges))
    for b in test:
        mean,diag,energy = root.check(b)
        x = root.inv@b
        result = J@mean
        var = second@diag
        assert norm(result-x)<1e-7
        assert np.max(var)<=np.max(second.sum(1))*max(diag)+1e-8
        true = b@np.linalg.pinv(root.F@root.F.T)@root.F@y
        assert abs(result@y-true)<1e-7
        assert (y*y)@var<=max(var)*(y@y)+1e-8
        print("support %d, energy %.6g, mean error %.3g, max second/E %.6g, voltage error %.3g" %
              (np.count_nonzero(b),energy,norm(result-x),max(var)/energy,abs(result@y-true)))
    x = root.inv@test[0]
    noise = (np.eye(len(J))-J)@y
    x1 = x+1e6*noise
    assert norm(root.F@x1-test[0])<1e-7
    print("cycle contamination: edge energy / demand energy %.4g" % ((x1@x1)/(x@x)))


def budget():
    # Scalar extremal example for branching costs. Mean is one. Only the
    # first branch acts. Its input and lift each have size sqrt(r).
    for r in [2,16,128,1024]:
        e = np.zeros(r)
        e[0] = r
        z = np.sqrt(e)
        imp = e/sum(e)
        uniform = np.ones(r)/r
        def exact_second(prob):
            vals = np.divide(z*z,r*prob,out=np.zeros(r),where=prob>0)
            assert abs(prob@vals-1)<1e-12
            return prob@(vals**2)
        assert abs(exact_second(imp)-1)<1e-10
        assert abs(exact_second(uniform)-r)<1e-10
        print("r %d, scalar second moment uniform %.5g, energy-weighted %.5g" %
              (r,exact_second(uniform),exact_second(imp)))


if __name__ == "__main__":
    grid()
    budget()
