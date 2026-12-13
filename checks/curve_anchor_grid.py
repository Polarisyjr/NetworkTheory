"""Dense simulation of local quadratic resets. Uses enlarged steps and tolerances."""
from curve_grid import cube
from random_curve import lift, decode


def run(L, seed, power=16, kappa=.16, radius=.016, audit=None):
    import numpy as np
    n,g = cube(L,seed,True)
    h,c = lift(g,0,1)
    c = np.asarray(c,dtype=float)
    N = len(h)
    u = np.array([w for i,j,w in h],dtype=float)
    D = np.zeros((n,N))
    for j,(s,t,w) in enumerate(h):
        D[s,j],D[t,j] = 1,-1
    rng = np.random.default_rng(seed)

    def coeff(a,b):
        return (1-kappa)*(a**-2+(b-a)**-2),1/(b-a)-1/a

    def fresh():
        G = D/H
        M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
        M = (M+M.T)/2
        return M,M@(H*a-grad-time*c),-M@c

    def value(y,a,H,grad,u):
        return (-np.log(a/u)-np.log1p(-a/u)
                +(y-a)*(grad+.5*H*(y-a)))

    time = 0.
    a = u/2
    H,grad = coeff(a,u)
    root = np.sqrt(H)
    M,y,v = fresh()
    if audit:
        audit(time,root*(y-a),None)
    steps = updates = nonmax = 0
    peak = 0.
    while True:
        # Faster than the theoretical schedule. Limit the actual motion per step.
        dt = radius/2/max(abs(root*v))
        time += dt
        y += dt*v
        steps += 1
        if audit:
            audit(time,root*(y-a),None)
        while True:
            z = root*(y-a)
            r = abs(z)
            top = max(r)
            peak = max(peak,top/radius)
            assert top < 4*radius
            if top <= radius:
                break
            weights = (r/top)**(power-2)
            weights[r<radius/4] = 0
            i = np.searchsorted(weights.cumsum(),weights.sum()*rng.random())
            nonmax += int(r[i]<top)
            # Deliberately return a coarse value.
            ai = a[i]+round(z[i]*128/radius)*(radius/128)/root[i]
            hi,gi = coeff(ai,u[i])
            change = hi-H[i]
            force = (gi+hi*(y[i]-ai))-(grad[i]+H[i]*(y[i]-a[i]))
            col = M[:,i].copy()
            denom = 1+change*col[i]
            gain = (value(y[i],ai,hi,gi,u[i])-value(y[i],a[i],H[i],grad[i],u[i])
                    -.5*force**2*col[i]/denom)
            if kappa:
                assert gain >= kappa*z[i]**2/8
            y -= (force/denom)*col
            v -= (change*v[i]/denom)*col
            M -= (change/denom)*np.outer(col,col)
            H[i],grad[i],a[i],root[i] = hi,gi,ai,np.sqrt(hi)
            updates += 1
            if updates%512==0:
                M,x,v = fresh()
                assert max(abs(root*(x-y)))<1e-5
                y = x
            if audit:
                audit(time,root*(y-a),i)
        assert min(y)>0 and min(u-y)>0 and max(abs(D@y))<1e-6
        if steps%16==0:
            ans = decode(n,g,0,1,y)
            if ans:
                return L,seed,N,ans[0],steps,updates,nonmax,round(peak,3)
        assert time<128*N


if __name__ == '__main__':
    print('L seed N flow steps updates nonmax peak/radius')
    for L in (3,4):
        for seed in (123+L,451):
            print(*run(L,seed))
