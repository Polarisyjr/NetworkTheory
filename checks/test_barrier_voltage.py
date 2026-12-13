"""Rational verification of a signed voltage certificate and two stress families."""
from fractions import Fraction as F
from random import Random
from test_barrier_reduce import grad,hess,solve,mv,sub,plusdiag
from test_barrier_root_chain import parameters


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def pd(A):
    a = [list(row) for row in A]
    for j,row in enumerate(a):
        if row[j]<=0:
            return False
        for i in range(j+1,len(a)):
            t = a[i][j]/row[j]
            for l in range(j+1,len(a)):
                a[i][l] -= t*row[l]
    return True


def sinh_upper(t):
    t = abs(t)
    term = total = t
    for j in range(1,12):
        term *= t*t/((2*j)*(2*j+1))
        total += term
    # Bound every subsequent ratio by the first omitted one.
    ratio = t*t/(24*25)
    assert ratio<1
    return total+term*ratio/(1-ratio)


def system(rng):
    n = rng.randint(3,6)
    # A connected grounded graph with paths, cycles and nonuniform shunts.
    L = plusdiag([[F()]*n for _ in range(n)],
                 [F(rng.randint(1,6),4) for i in range(n)])
    for i in range(n):
        j = (i+1)%n
        L[i][i] += 1
        L[j][j] += 1
        L[i][j] -= 1
        L[j][i] -= 1
    q = [F(t,1000) for t in rng.sample(range(-40,41),n)]
    bcols,cols,x,y,ell = [],[],[],[],[]
    for i in range(n+3):
        a,b = rng.sample(range(n),2)
        col = [F(int(j==a)-int(j==b)) for j in range(n)]
        t = dot(col,q)
        i,j,k = rng.choice([(3,4,5),(4,3,5),(12,5,13),(5,12,13)])
        pred = F(i,i+j)
        true = pred-t*F(rng.randint(1,8),40)
        cap = (grad(pred)-grad(true))/t
        assert cap>0
        scale = cap*F(i*j,k*(i+j))
        assert scale**2*hess(pred)==cap**2
        assert cap*abs(pred-true)>=scale**2*abs(t)/(1+scale*abs(t))
        bcols.append(col)
        cols.append([cap*v for v in col])
        x.append(true)
        y.append(pred)
        ell.append(scale)

    def load(flows):
        return mv(list(zip(*cols)),flows)

    truth = solve(L,load(x))
    p = sub(truth,q)
    c = sub([-grad(v) for v in x],mv(cols,truth))
    assert sub([-grad(v) for v in y],mv(cols,p))==c
    d = sub(load(y),mv(L,p))
    s = F(1,128)
    while True:
        w = [s*t*t/(1+s*t) for t in ell]
        K = [[s*v+sum(c[i]*c[j]*t for c,t in zip(bcols,w))
              for j,v in enumerate(row)] for i,row in enumerate(L)]
        if all(pd(plusdiag(K,[sign*2*t for t in d])) for sign in [-1,1]):
            break
        s *= 2
        assert s<64
    energy = dot(d,solve(K,d))
    for b in bcols:
        resistance = dot(b,solve(K,b))
        assert sinh_upper(dot(b,q)/s)**2<=4*resistance*energy
    return len(bcols)


def alternating(k):
    # Even cycle with matched nonlinear columns. Use an exact anchor shift
    # to set the drive instead of rounding the inverse gradient.
    n = 2*k
    t = F(1,2**22)
    b = t**4
    a = F(3,4)
    y = a+b
    delta = grad(y)/grad(a)-1
    eta = t**6
    s = 128*t
    ell = F(1,5)  # conservative lower bound
    assert ell**2*hess(y)<1 and delta/10<b<delta
    w = s*ell**2/(1+s*ell)
    K = plusdiag([[F()]*n for _ in range(n)],[eta*s]*n)
    for i in range(n):
        j = (i+1)%n
        c = s*eta+(w if i%2==0 else 0)
        K[i][i] += c
        K[j][j] += c
        K[i][j] -= c
        K[j][i] -= c
    d = [(-1)**i*b for i in range(n)]
    assert all(pd(plusdiag(K,[16*sign*x for x in d])) for sign in [-1,1])
    assert not pd(plusdiag(K,[-abs(x) for x in d]))


def chain(h):
    H,_,_,_ = parameters(h)
    a = F(1,H)
    delta = F(1,4096)
    radius = delta*(-grad(a))/H
    assert radius<delta
    for cap,x in [(1,F(1,2)),(H,a),(H,1-a)]:
        width = min(x,1-x)/64
        assert grad(x-width)<grad(x)-2*cap*radius
        assert grad(x)+2*cap*radius<grad(x+width)
    assert 2*H*radius>grad(F(1,2)+F(1,128))


if __name__=='__main__':
    rng = Random(358)
    print('rational systems, voltage pairs',120,sum(system(rng) for _ in range(120)))
    for k in (2,3,5,8,13):
        alternating(k)
    for h in (2,8,32,128,512,2**20):
        chain(h)
    print('signed-only cycles, root chain screens',5,6)
