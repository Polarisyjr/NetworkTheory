"""Paired steps. Reduced integer examples and bounds for the large family."""
from fractions import Fraction as F
from crossing import example


def bounds(J,r):
    assert J>=1<<32 and r>=2**24*J*J
    B,H = 128*J,4096*r
    assert H>=B*B
    assert B*J*10**6<7*H//10
    low = F(1,1)/(F(1,2)+F(5*H,4*r))
    high = F(1,1)/(F(1,3)+F(3*H,4*r))
    assert low>F(1,6000) and 2*high+F(3,4)<F(751,1000)
    gap = F(19*J,8*J+38)
    assert gap*F(999,1000)**2>F(236,100)
    assert gap*F(1001,1000)**2<F(239,100)
    assert 10**6*J*J<r
    # Symmetric first-stage movement range.
    assert F(1)/(F(9,4)+F(1,2*J))**2>F(19,100)
    assert F(6,5)/F(7,4)**2<F(4,10)
    assert F(128,25)>F(11,10)+F(1,10)
    assert F(2*267,100)*F(1000,998)**2/16<F(34,100)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for i in range(32,87):
        J = 1<<i
        bounds(J,2**24*J*J)
        bounds(J,2**48*J*J)
    print('large-parameter inequalities checked',110)
    for r in (16,128,1024,4096,8192,16384,32768):
        x = example(r,64,B=256,H=max(65536,16*r))
        assert x.seeds==r and x.distinct_moves==max(1,r//1024)
        print('r, paired stage steps, relative width, different pair moves',
              r,x.steps,round(x.middle_new/x.middle_old,4),x.distinct_moves)
