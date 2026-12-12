"""Screen common-terminal links with scalar source envelopes.
The small tests use dense grounded systems. The chain uses a path solver.
"""
from math import sqrt
from random import Random
from test_barrier_reduce import grad,hess,solve,plusdiag,mv

R = 1/64


def envelope(n,linear,rows,chosen,delta,H,audit):
    # Rows contain the non-ground vertex, u/sqrt(D) and multiplicity.
    b = 2*delta
    alpha = 1/(16*max(1,H))
    diag = [0.]*n
    source = [0.]*n
    plain = [0.]*n
    marked = []
    for i,(j,a,m) in enumerate(rows):
        if i in chosen:
            marked.append((j,a,m))
        else:
            diag[j] += m*alpha*a*a
            plain[j] += 4*m*a*b
        source[j] += 4*m*a*b

    def newton(q,level):
        d = diag.copy()
        rhs = plain.copy()
        for j,a,m in marked:
            x = level*a*q[j]/b
            den = (1+x)**2
            d[j] += 4*m*a*a*level/den
            # Replace the constant source by the tangent intercept.
            rhs[j] += 4*m*a*b*(1+2*x)/den
        return linear(d,rhs)

    q = linear(diag,source)
    if marked:
        level = alpha
        while max(level*a*q[j] for j,a,m in marked)>b:
            level /= 2
        while level<=alpha:
            q = [v*.5 for v in q]
            for _ in range(3):
                q = newton(q,level)
            if audit:
                exact = q
                for _ in range(7):
                    exact = newton(exact,level)
                assert all(.6*t-1e-11<=v<=1.001*t+1e-11 for v,t in zip(q,exact))
            level *= 2
    w = [alpha*a*q[j] for j,a,m in rows]
    energy = sum(m*w[i]**2 for i,(j,a,m) in enumerate(rows) if i not in chosen)
    assert energy<=20*b*b*sum(m for j,a,m in rows)
    return w,alpha


def screen(n,linear,rows,delta,initial,truth=None):
    H = 1.
    while H<initial:
        H *= 2
    chosen = set()
    changes = 0
    while H>R/32:
        w,alpha = envelope(n,linear,rows,chosen,delta,H,truth is not None)
        new = {i for i,t in enumerate(w) if i not in chosen and t>=alpha*H/8}
        changes += bool(new)
        chosen |= new
        H /= 2
        if truth is not None:
            assert all(i in chosen or t<=H+1e-9 for i,t in enumerate(truth))
    return chosen,changes


def path(h,delta):
    u = delta/(16*(h+1)**2)
    count = 1024*(h+1)**3/delta**2
    rows = [(0,u/sqrt(hess(.75)),count)]+[(j,1/sqrt(8),1) for j in range(1,h+1)]

    def linear(d,rhs):
        c = [x+2 for x in d]
        c[0] -= 1
        p = rhs.copy()
        for i in range(1,h+1):
            c[i] -= 1/c[i-1]
            p[i] += p[i-1]/c[i-1]
        p[-1] /= c[-1]
        for i in range(h-1,-1,-1):
            p[i] = (p[i]+p[i+1])/c[i]
        return p

    chosen,changes = screen(h+1,linear,rows,delta,43*(h+1)**2)
    assert chosen==set(range(1,h+1))
    return changes


def mixed(rng):
    # Manufacture a true displacement with mixed orientations and arbitrary L.
    n = 5
    L = [[0.]*n for _ in range(n)]
    for i in range(n):
        L[i][i] = rng.uniform(.5,2.)
    for _ in range(12):
        i,j = rng.sample(range(n),2)
        c = rng.uniform(.1,2.)
        L[i][i] += c
        L[j][j] += c
        L[i][j] -= c
        L[j][i] -= c
    delta = 2**-24
    rows,truth = [],[]
    p = [rng.uniform(-2,2) for i in range(n)]
    rhs = mv(L,p)
    for i in range(12):
        j = rng.randrange(n)
        u = 2**rng.uniform(-42,6)
        a = rng.uniform(.08,.92)
        d = rng.choice([-1,1])
        z = grad(a)*(1+delta)-d*u*p[j]
        t = 2/(2+abs(z)+sqrt(4+z*z))
        y = t if z<0 else 1-t
        rhs[j] -= d*u*(y-a)
        scale = u/sqrt(hess(a))
        rows.append((j,scale,1))
        truth.append(abs(scale*p[j]))
    # Supply the missing injection per vertex by a group of small links.
    for j,v in enumerate(rhs):
        d = 1 if v>=0 else -1
        count = 2**70
        lo,hi = 0.,delta/16
        for _ in range(70):
            u = (lo+hi)/2
            z = grad(.75)*delta-d*u*p[j]
            # Solve grad(.75+t)-grad(.75)=z stably.
            t = z/hess(.75)
            for _ in range(3):
                t = z/(1/(.25*(.25-t))+1/(.75*(.75+t)))
            if u*count*t<abs(v):
                lo = u
            else:
                hi = u
        assert abs(u*count*t-abs(v))<1e-8
        rows.append((j,u/sqrt(hess(.75)),count))
        truth.append(abs(p[j]*u/sqrt(hess(.75))))
    selected,_ = screen(n,lambda d,b:solve(plusdiag(L,d),b),rows,delta,128.,truth)
    assert all(i<12 for i in selected)
    return len(selected)


if __name__=='__main__':
    for h in (32,128,512,1024):
        print('path length, nonempty screen rounds',h,path(h,2**-24))
    from test_barrier_chain import run
    print('same-step sequential trials and max new',*run(1024,2**-24))
    rng = Random(2813)
    print('mixed systems, marked rows',20,sum(mixed(rng) for _ in range(20)))
