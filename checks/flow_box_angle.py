"""Dense numerical diagnostic. Outputs are checked against the integer graph."""
from math import sqrt
import numpy as np

from deficit import mass, residual, round_deficit, div


def sweep(n, edges, p, target):
    # Look at all level sets, with deterministic tie breaking.
    adj = [[] for _ in range(n)]
    for a,b,u in edges:
        adj[a].append((b,u,0))
        adj[b].append((a,0,u))
    seen = set()
    cap = 0
    for i in sorted(range(n),key=lambda j:(-p[j],j)):
        seen.add(i)
        for v,f,b in adj[i]:
            cap += -b if v in seen else f
        if 0 in seen and 1 not in seen and cap < target:
            assert cap==sum(u for a,b,u in edges if a in seen and b not in seen)
            return seen
    return None


def recover(n, edges, demand, z):
    den = 1<<(16*len(edges)).bit_length()
    y = [min(u*den,max(0,round(float(x)*den))) for x,(_,_,u) in zip(z,edges)]
    if mass(residual(n,edges,y,[v*den for v in demand]))>=den:
        return None
    f = round_deficit(n,edges,y,den,demand)
    assert div(n,edges,f)==demand and all(0<=x<=u for x,(_,_,u) in zip(f,edges))
    return f


class BoxGraph:
    def __init__(self,n,edges):
        self.n,self.edges = n,edges
        self.u = np.array([u for _,_,u in edges],float)
        self.D = np.zeros((n,len(edges)))
        for i,(a,b,u) in enumerate(edges):
            self.D[a,i] += 1
            self.D[b,i] -= 1
        self.inv = np.linalg.pinv(self.D@self.D.T,rcond=1e-13)
        self.b = np.zeros(n)
        self.b[0],self.b[1] = 1,-1

    def test(self,target,K=8,limit=10000,center=False,modes=0):
        self.learned = []
        self.dual_calls = 0
        n,edges,u,D = self.n,self.edges,self.u,self.D
        demand = [target,-target]+[0]*(n-2)
        start = u*.5 if center else np.zeros_like(u)
        p = self.inv@(target*self.b-D@start)
        x = start+D.T@p
        if np.linalg.norm(D@x-target*self.b)>1e-6:
            cut = sweep(n,edges,target*self.b-D@x,target)
            assert cut is not None
            return 'cut',cut,1,0
        lam = 1/((8*K)**2-1)
        beta = (sqrt(1+lam)-sqrt(lam))/(sqrt(1+lam)+sqrt(lam))
        count,halves = 1,0
        radius = 1/(32*len(edges))
        hi = u+radius
        V = np.zeros((len(edges),0))
        W = np.zeros((n,0))
        base = x
        # Floating limit of the small penalty parameter, with dual residual checks.
        while count<limit:
            def constrained(y):
                # Minimize the low-dimensional dual by a damped
                # semismooth Newton iteration. Numerical diagnostic only.
                w = np.zeros(V.shape[1])
                for _ in range(300):
                    self.dual_calls += 1
                    v = V@w
                    z = np.clip(y+v,-radius,hi)
                    grad = V.T@(z-base)
                    if np.linalg.norm(grad)<1e-10:
                        return z,v,W@w,None
                    p = W@w
                    if np.dot(u,np.maximum(v,0)) < target*(p[0]-p[1])-1e-8:
                        cut = sweep(n,edges,p,target)
                        assert cut is not None
                        return None,None,None,cut
                    S = V[(z>-radius)&(z<hi)]
                    H = S.T@S+1e-7*np.eye(len(w))
                    h = np.linalg.solve(H,-grad)
                    # Exact directional derivative of the dual, bisected.
                    d = V@h
                    left,right = 0.,1.
                    if d@(np.clip(y+v+d,-radius,hi)-base)>0:
                        for _ in range(50):
                            mid = (left+right)/2
                            if d@(np.clip(y+v+mid*d,-radius,hi)-base)>0:
                                right = mid
                            else:
                                left = mid
                    w = w+right*h
                raise ArithmeticError('small dual did not converge')

            ref = x
            z,_,_,cut = constrained(x)
            if cut is not None:
                return 'cut',cut,count,halves
            norm0 = np.linalg.norm(x-z)
            prev = x
            while count<limit:
                y = x+beta*(x-prev)
                z,v,q,cut = constrained(y)
                if cut is not None:
                    return 'cut',cut,count,halves
                f = recover(n,edges,demand,z)
                if f is not None:
                    return 'flow',f,count,halves
                r = y-z
                size = np.linalg.norm(r)
                if size<=norm0/2:
                    x = y
                    halves += 1
                    break
                p = self.inv@(D@r)
                count += 1
                cut = sweep(n,edges,p+q,target)
                if cut is not None:
                    return 'cut',cut,count,halves
                g = D.T@p
                a = r-g
                if np.linalg.norm(a) <= size/(2*K):
                    total = g+v
                    bad = ((total>0)&(z<hi)) | ((total<0)&(z>-radius))
                    mag = np.linalg.norm(g)
                    ratio = np.linalg.norm(total[bad])/mag
                    slack = np.maximum(total,0)@u - target*((p+q)[0]-(p+q)[1])
                    assert slack >= -1e-6
                    assert slack+radius*sum(abs(total))+mag**2 <= np.linalg.norm(
                        (u+2*radius)[bad])*np.linalg.norm(total[bad])+1e-6
                    assert ratio <= 1/K+1e-8
                    assert np.linalg.norm(D@y-target*self.b)<1e-6
                    assert np.linalg.norm(V.T@g)<1e-7*mag
                    if V.shape[1]>=modes:
                        return 'angle',(z,p+q,ratio),count,halves
                    pp = p-W@(V.T@g)
                    gg = D.T@pp
                    length = np.linalg.norm(gg)
                    V = np.column_stack([V,gg/length])
                    W = np.column_stack([W,pp/length])
                    assert np.linalg.norm(V.T@V-np.eye(V.shape[1]))<1e-7
                    self.learned.append((ratio,np.linalg.norm(total)/mag))
                    x = base
                    break
                prev,x = x,(y-a+lam*ref)/(1+lam)
        raise AssertionError(('iteration limit',n,target,K))

    def search(self,K=8,modes=0):
        lo = 0
        f = [0]*len(self.edges)
        cut = {0}
        hi = sum(u for a,b,u in self.edges if a==0 and b!=0)
        self.history = []
        work = 0
        while lo<hi:
            mid = (lo+hi+1)//2
            kind,obj,calls,_ = self.test(mid,K,modes=modes)
            self.history.append((mid,kind,calls,len(self.learned),self.dual_calls))
            work += calls
            if kind=='angle':
                return None,work
            if kind=='flow':
                lo,f = mid,obj
            else:
                cut = obj
                hi = sum(u for a,b,u in self.edges if a in cut and b not in cut)
        assert div(self.n,self.edges,f)==[lo,-lo]+[0]*(self.n-2)
        assert lo==sum(u for a,b,u in self.edges if a in cut and b not in cut)
        return lo,work
