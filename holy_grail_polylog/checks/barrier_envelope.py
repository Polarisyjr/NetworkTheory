"""Dense floating checks for a general-graph screening certificate.
Use the exact-anchor formula for the normalized forcing on sampled stages.
"""
from barrier_grid import cube,simulate


def bounds(v,r):
    import numpy as np
    norm = np.hypot(v,1-v)
    A,C = (1-v)/norm,v/norm
    eta = r/np.maximum(A,C)
    def at(u):
        return u*(1+A*A/(1+A*u)+C*C/(1-C*u))
    return A,C,at(-eta),at(eta)


def reflect(w,A,C):
    import numpy as np
    u = np.zeros_like(w)
    for _ in range(12):
        s,t = 1+A*u,1-C*u
        v = u*(A*A/s+C*C/t)
        err = u+v-w
        if np.max(abs(err))<1e-13:
            return v-u
        step = -err/(1+(A/s)**2+(C/t)**2)
        u += np.clip(step,-.9*s/A,.9*t/C)
    raise ArithmeticError('scalar inversion')


def screen(P,e,v,r=1/64,margin=1.,counts=None):
    import numpy as np
    k = len(e)
    b = np.max(np.abs(e))
    assert b<1
    mass = np.ones(k) if counts is None else np.asarray(counts)
    energy = np.dot(mass*e,e)/(1-b)**2
    h = 2*(P@e)
    T = np.eye(k)-2*P
    M = np.abs(T)
    if counts is not None:
        # Each type consists of identical parallel arcs. A group block of T
        # is a constant matrix minus identity on its diagonal block.
        d = (np.diag(T)+1.)/mass
        np.fill_diagonal(M,np.abs(d-1)+(mass-1)*np.abs(d))
    M *= margin
    A,C,lo,hi = bounds(v,r)
    # First center the interval by a few signed iterations. No acceptance
    # depends on their convergence. Try a zero-centered box if needed.
    c = h.copy()
    shifted_ok = True
    try:
        for _ in range(2):
            c = h+T@reflect(c,A,C)
    except ArithmeticError:
        shifted_ok = False
    for threshold in (np.inf,None,.5,.25,.125):
        shifted = threshold==np.inf
        marked = np.zeros(k,bool) if threshold is None else abs(h)>=threshold
        if mass[marked].sum()>mass.sum()/2:
            continue
        if not shifted:
            c = np.zeros_like(h)
        if shifted and not shifted_ok:
            continue
        try:
            base = np.abs(h+T@reflect(c,A,C)-c)+1e-12
        except ArithmeticError:
            continue
        spread = M@marked.astype(float)
        z = 1.1*base
        z[marked] = 0
        for step in range(10):
            if shifted:
                w = abs(c)+z
                f = z*w/np.hypot(2,w)
            else:
                f = z*z/(np.hypot(2,z)+2)
            a = base+M@f
            if marked.any():
                g = np.where(marked,a,0.)
                norm = np.max((M@g)[marked])
                cap = energy
                if norm<2:
                    cap = min(cap,np.dot(g*mass,g)/(4-2*norm))
                a += cap*spread
                a[marked] = 0.
            if np.all((a<z)|marked):
                chosen = marked|(c-a<=lo)|(c+a>=hi)
                if mass[chosen].sum()<=64*energy/r**2+1e-9:
                    return chosen,c,a,marked
                break
            z = np.maximum(z,a*1.1+1e-12)
            if z.max()>1e4:
                break
    return None


class Tracker:
    def __init__(self,stride=1):
        self.trials = self.ok = self.extra = self.wait = self.selected = 0
        self.splits = self.real = self.seen = 0
        self.stride = stride

    def __call__(self,A,theta,delta,v,x,M):
        import numpy as np
        self.seen += 1
        if self.seen%self.stride:
            return
        self.trials += 1
        sqrtD = np.hypot(1/v,1/(1-v))
        B = A/sqrtD
        P = np.eye(len(x))-B.T@np.linalg.solve(B@B.T+np.eye(len(A))/(theta*M),B)
        e = delta*(1/(1-v)-1/v)/sqrtD
        u = sqrtD*(x-v)
        y = (1/(1-x)-1/x-1/(1-v)+1/v)/sqrtD
        self.real += int(np.sum(abs(x-v)>=np.minimum(v,1-v)/64))
        out = screen(P,e,v)
        if out is None:
            self.wait += 1
            return
        chosen,c,z,marked = out
        # Numerical convergence of the full surrogate is not exact.
        assert np.max(np.where(marked,0.,np.abs(u+y-c)-z))<2e-4
        assert not np.any((abs(x-v)>=np.minimum(v,1-v)/64)&(~chosen))
        self.ok += 1
        self.selected += int(chosen.sum())
        self.splits += int(marked.any())
        self.extra += int(np.sum(chosen&(abs(x-v)<np.minimum(v,1-v)/64)))


if __name__=='__main__':
    print('L faces k delta flow sampled accepted split fallback actual_far selected extra')
    for L in (3,4,5):
        for face in (False,True):
            n,g = cube(L,123+L,face)
            for delta in (1/32,1/8):
                o = Tracker()
                k,_,value,*_ = simulate(n,g,delta,observer=o)
                print(L,int(face),k,delta,value,o.trials,o.ok,o.splits,o.wait,o.real,
                      o.selected,o.extra,flush=True)
