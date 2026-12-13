"""Check the signed cover and the inverse-Hessian obstruction."""
from random import Random
from test_barrier_reduce import solve,plusdiag


def edge(M,i,j,w):
    M[i][i] += abs(w)
    M[j][j] += abs(w)
    M[i][j] -= w
    M[j][i] -= w


def check(rng):
    n = rng.randint(3,9)
    ground = [rng.uniform(.25,2.) for i in range(n)]
    K = plusdiag([[0.]*n for _ in range(n)],ground)
    L = plusdiag([[0.]*(2*n) for _ in range(2*n)],ground*2)
    for _ in range(3*n):
        i,j = rng.sample(range(n),2)
        w = rng.choice([-1,1])*rng.uniform(.1,3.)
        edge(K,i,j,w)
        edge(L,i,j+n*(w<0),abs(w))
        edge(L,i+n,j+n*(w>0),abs(w))
    x = [rng.uniform(-5.,5.) for _ in range(n)]
    y = solve(K,x)
    z = solve(L,x+[-v for v in x])
    assert max(abs(a-b) for a,b in zip(z,y+[-v for v in y]))<1e-11


def path(h):
    # Upper and lower comparison use the maximal regularizer 1/h^2.
    # Solve (P + I/h^2)y = 1 by tridiagonal elimination.
    d = [2+1/h**2]*h
    y = [1.]*h
    for j in range(1,h):
        d[j] -= 1/d[j-1]
        y[j] += y[j-1]/d[j-1]
    y[-1] /= d[-1]
    for j in range(h-2,-1,-1):
        y[j] = (y[j]+y[j+1])/d[j]
    green = sum((i+1)*(h-i)/(h+1) for i in range(h))
    assert abs(green-h*(h+2)/6)<1e-9
    assert sum(y)>=h*(h+1)*(h+2)/24
    floor = sum(y)/(2*green)
    assert floor>=(h+1)/8
    print('length, inverse row-sum test',h,round(floor,3))


if __name__=='__main__':
    rng = Random(5813)
    for i in range(400):
        check(rng)
    print('signed double covers',400)
    for h in (8,32,128,512,2048):
        path(h)
