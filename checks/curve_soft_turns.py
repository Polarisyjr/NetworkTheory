"""Scalar bounds for simultaneous drift in shifted ladder modules."""
from decimal import Decimal as Z,getcontext
getcontext().prec = 50


def g(x):
    return x/(4+2*(4+x*x).sqrt())


def b(t,v):
    return g(v-t)+g(v+t)


def inverse(func,q):
    lo,hi = Z(-20),Z(20)
    assert func(lo)<q<func(hi)
    for _ in range(145):
        mid = (lo+hi)/2
        if func(mid)<q:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def cell(t,q):
    return inverse(lambda v:b(t,v/10+3*t/5)+2*b(t,v/12-t/3),q)


def shift(t):
    return -cell(t,Z(0))/(2*t)


def check(t1,t2,k):
    low,high = shift(t1),shift(t2)
    assert 0<low<high<Z('.5')
    j1 = int(low*k*k)
    j0 = j1-k//10+1
    assert 0<=j0<=j1<k*k//2
    old_bound = 4*t1*(k*k*low-j0)/(30*k)
    assert old_bound<Z('.25')
    q = Z(2)/k
    V = 2*k*k*cell(t2,q)+(4*k*k+2)*inverse(lambda x:b(t2,x),q)+4*j1*t2
    H = -V/(4*(k+1))
    assert H>t2+2
    dist = 2/(H-t2)
    a = Z(4+21**2).sqrt()
    energy_ratio = dist*dist*a*(2+a)
    assert energy_ratio<1
    print('k=%d j_count=%d S_old<=%.5g H_new>=%.5g L_new/L_old<=%.5g'
          %(k,j1-j0+1,old_bound,H,energy_ratio))


if __name__=='__main__':
    t1,t2 = Z('4.13'),Z('4.17')
    print('times=%s,%s shifts=%.8g,%.8g'%(t1,t2,shift(t1),shift(t2)))
    for k in [10**6,10**7,10**8]:
        check(t1,t2,k)
