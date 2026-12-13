"""Floating diagnostic for discovery, using dense dual Newton solves.
Only the recovered flow/cut certificate is exact. Requires NumPy.
"""
from curve_grid import cube
from random_curve import decode


def simulate(n,g,delta,r=1/64,observer=None,visit_trial=None,visit_potential=None):
    import numpy as np
    U = sum(u for a,b,u in g)
    h = g+[(1,0,U)]
    k = len(h)
    A = np.zeros((n,k))
    for e,(u,v,w) in enumerate(h):
        A[u,e],A[v,e] = w,-w
    u = np.array([w for a,b,w in h])
    P = (128*k*(U+1)-1).bit_length()
    T = 2**14*k*P
    # Parameter here is t*T. On original vertices L = I/(2**14*n*T).
    c = np.zeros(k)
    c[-1] = -U
    diag = np.eye(n)
    def grad(x):
        return 1/(1-x)-1/x

    def invh(x):
        return 1/(1/(1-x)**2+1/x**2)

    def trial(v,theta,guess,free):
        d = r*np.minimum(v,1-v)
        lo,hi = v-d,v+d
        lower,upper = grad(lo),grad(hi)
        alpha = 1/(theta*2**14*n)

        def evaluate(p):
            a = -A.T@p-theta*c
            b = np.where(free,a,np.clip(a,lower,upper))
            t = 2/(2+np.abs(b)+np.hypot(2,b))
            z = np.where(b<0,t,1-t)
            w = invh(t)
            x = z+(a-b)*w
            return A@x-alpha*p,x,w

        p = guess
        for it in range(100):
            res,x,w = evaluate(p)
            err = np.max(np.abs(res))
            if err<2e-8:
                return x,p
            step = np.linalg.solve((A*w)@A.T+alpha*diag,res)
            for j in range(40):
                new = p+step*(.5**j)
                if np.max(np.abs(evaluate(new)[0]))<err:
                    p = new
                    break
            else:
                raise ArithmeticError((theta,err))
        raise ArithmeticError('Newton limit')

    v = np.full(k,.5)
    p = np.zeros(n)
    theta = delta/(2**18*n*U**2)
    count = calls = worst = largest = mass = extra = 0
    while True:
        count += 1
        free = np.zeros(k,dtype=bool)
        width = r*np.minimum(v,1-v)
        rounds = 0
        while True:
            rounds += 1
            calls += 1
            mass += int(free.sum())
            x,y = trial(v,theta,p,free)
            add = (np.abs(x-v)>=.75*width)&(~free)
            if visit_trial is not None:
                visit_trial(count,rounds,v,x,free,add)
            if not np.any(add):
                break
            free |= add
        assert np.all((x>0)&(x<1))
        worst = max(worst,rounds)
        largest = max(largest,int(free.sum()))
        extra += int(np.count_nonzero(free&(np.abs(x-v)<.75*width)))
        if observer is not None and count>1:
            observer(A,theta,delta,v,x,2**14*n)
        if visit_potential is not None and count>1:
            visit_potential(A,theta,2**14*n,v,p,x,y)
        p,v = y,x
        if theta>=1:
            cert = decode(n,g,0,1,v*u)
            if cert is not None:
                return (k,delta,cert[0],count,calls,worst,largest,mass,extra)
        assert theta<T
        theta = min(T,theta*(1+delta))


if __name__=='__main__':
    print('L faces k delta value steps trials max_trials max_selected sum_selected false_positive')
    for L in (3,4,5):
        for face in (False,True):
            n,g = cube(L,123+L,face)
            for delta in (1/32,1/96):
                print(L,int(face),*simulate(n,g,delta),flush=True)
