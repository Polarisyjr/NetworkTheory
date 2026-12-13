"""Six group continuation, accelerated trial steps and exact output checks."""
from test_curve_frame import fork
from random_curve import decode


def run(d):
    n,edges = fork(d)
    U = len(edges)
    mult = [1,2*d,1]*2
    u = [1.,1.,float(U)]*2
    c = [0.,0.,-1.,2.,2.,2.]
    N = sum(mult)
    y = [w/2 for w in u]
    g = [0.]*6
    t = 0.
    steps = stages = 0
    p = 6
    delta = .08

    def state(y,g):
        H = [1/a**2+1/(w-a)**2 for a,w in zip(y,u)]
        gap = [b+1/a-1/(w-a) for a,b,w in zip(y,g,u)]
        r2 = [e*e/h for e,h in zip(gap,H)]
        W = sum(k*z**(p//2) for k,z in zip(mult,r2))
        return H,gap,r2,W

    while t<128*N:
        new = min(128*N,t+.025*(t+1/U))
        lam = (new-t)/(t+1/U)
        g = [b+lam*(b-cost/U) for b,cost in zip(g,c)]
        t = new
        stages += 1
        while True:
            H,gap,r2,W = state(y,g)
            peak = max(r2)
            if peak<=delta**2:
                break
            # Solve H q + h = sqrt(H) z / max(|r|)^(p-2).
            rhs = [a*(e/peak)**(p//2-1) for a,e in zip(gap,r2)]
            R = [1/(1/H[i]+1/H[i+3]) for i in range(3)]
            current = [rhs[i]/H[i]-rhs[i+3]/H[i+3] for i in range(3)]
            # Net flows along entrance, branches and return are F, F/2, F.
            scale = [1.,.5,1.]
            F = sum(mult[i]*s*R[i]*current[i] for i,s in enumerate(scale))
            F /= sum(mult[i]*s*s*R[i] for i,s in enumerate(scale))
            h = [R[i]*(current[i]-s*F) for i,s in enumerate(scale)]
            h += [-v for v in h]
            q = [(a-b)/w for a,b,w in zip(rhs,h,H)]
            assert abs(h[0]+d*h[1]+h[2])<1.e-6
            alpha = 1.
            while True:
                yy = [a+alpha*b for a,b in zip(y,q)]
                gg = [a-alpha*b for a,b in zip(g,h)]
                if all(0<a<w for a,w in zip(yy,u)) and state(yy,gg)[-1]<W:
                    y,g = yy,gg
                    break
                alpha /= 2
                assert alpha>1.e-12
            steps += 1
            assert steps<200000
        net = [y[i]-y[i+3] for i in range(3)]
        assert abs(net[0]-2*net[1])+abs(net[0]-net[2])<1.e-8
        potential = [a+t*b for a,b in zip(g,c)]
        assert max(abs(potential[i]+potential[i+3]) for i in range(3))<1.e-6
        assert abs(potential[0]+d*potential[1]+potential[2])<1.e-6
    expanded = [a for a,k in zip(y,mult) for _ in range(k)]
    ans = decode(n,edges,0,1,expanded)
    assert ans and ans[0]==1
    print(d,N,stages,steps,ans[0],flush=True)


if __name__=='__main__':
    print('length augmented stages steps flow=cut')
    for d in (8,32,128,512):
        run(d)
