"""Rational enclosures for a three-retry instance and the scalar jump bound."""
from fractions import Fraction as F
from math import isqrt
from random import Random


def grad(x):
    return 1/(1-x)-1/x


def hess(x):
    return 1/(1-x)**2+1/x**2


def inverse_lower(z):
    """For z>0 return a lower bound on the inverse gradient at z."""
    den = 1 << 260
    t = (4+z*z)*den**2
    root = F(isqrt(t.numerator//t.denominator),den)
    return 1-2/(2+z+root)-F(1,2**250)


eps = F(1,2**249)
r = F(1,64)
half = F(1,2)
source = F(3,4)
radius = r*half
at = half+radius
threshold = grad(at)
slope = hess(at)
m = 2**28
drive = grad(source)/4096
p0 = F('.55')
s = (drive+grad(source)-grad(source+F('.000036')))/p0
cols = [F(1),threshold/F('.5501'),threshold/F('.55345107179911')]


def drain(t,real):
    if t<=threshold or real:
        return inverse_lower(t)-half
    return radius+(t-threshold)/slope


def circuit():
    L = (m*s*F('.000036')-sum(c*drain(c*p0,False) for c in cols))/p0
    assert 0<L<1
    def box(j):
        def residual(p):
            load = inverse_lower(grad(source)+drive-s*p)-source
            assert 0<load<r*(1-source)
            value = L*p+sum(c*drain(c*p,i<j) for i,c in enumerate(cols))-m*s*load
            error = eps*(m*s+sum(cols))
            return value-error,value+error
        lo,hi = F('.54'),F('.56')
        assert residual(lo)[1]<0<residual(hi)[0]
        for _ in range(130):
            mid = (lo+hi)/2
            x,y = residual(mid)
            if x>0:
                hi = mid
            elif y<0:
                lo = mid
            else:
                # Strict increase at slope at least L.
                return mid-y/L,mid-x/L
        return lo,hi

    def excess(j,p):
        # w^2 = (8*u_physical + grad_change)^2/8 on centered drains.
        return sum(((1+8/slope)*max(0,c*p-threshold))**2/8 for c in cols[j:])

    last = None
    for j in range(4):
        a,b = box(j)
        assert 0<b-a<F(1,10**30)
        if last is not None:
            assert 3*excess(j,b)<last
        if j<3:
            assert cols[j]*a>threshold and all(c*b<threshold for c in cols[j+1:])
            assert (8*drain(cols[j]*b,False)+cols[j]*b)**2<2
            last = excess(j,a)
            assert last>0
        else:
            assert excess(j,b)==0


def scalar(rng):
    # Compare a normalized extended state to a completely arbitrary real state.
    a,b,c = rng.choice([(3,4,5),(4,3,5),(5,12,13),(12,5,13)])
    scale = F(c*(a+b),a*b)
    a = F(a,a+b)
    direction = rng.choice([-1,1])
    boundary = a+direction*r*min(a,1-a)
    x = boundary+direction*F(rng.randint(1,190),1000)/scale
    gx = grad(boundary)+hess(boundary)*(x-boundary)
    y = rng.choice([F(rng.randint(1,999),1000),x,
                    x+F(rng.randint(-500,500),1000000)])
    ux,vx = scale*(x-a),(gx-grad(a))/scale
    uy,vy = scale*(y-a),(grad(y)-grad(a))/scale
    w = ux+vx
    assert abs(w)<half
    excess = abs(w-(scale*(boundary-a)+(grad(boundary)-grad(a))/scale))
    gain = ((vy-uy)-(vx-ux))**2-((uy+vy)-w)**2
    assert gain<=F(5,4)*w*w*excess**2
    return gain>0


if __name__=='__main__':
    circuit()
    rng = Random(5515)
    positive = sum(scalar(rng) for _ in range(4000))
    assert positive>0
    print('mild retries, scalar pairs, positive gains',3,4000,positive)
