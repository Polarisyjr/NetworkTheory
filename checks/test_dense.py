"""M88. Verify the numerical margins and a symmetric star-stage trajectory."""
from fractions import Fraction as F
from math import isqrt


def margins(J,r):
    B,H = 128*J,(1<<14)*r*r
    assert J>=4096 and r>=65536*J
    assert 625*r*J*J<=B*H
    assert F(B,1+H*F(99,100))<F(1,1000)
    assert F(3*r*r,1)/(H*F(9,10))<=F(1,4000)
    d = F(1,16*J)
    high = 2/(2-F(5,J))/(1+d)
    low = 2/(2-F(3,J))/(1-d)
    assert (J-1)*high>J+1
    assert (J-1)*(low+F(2,B))<J+1
    assert (J+1)/(1+d)>J-1
    assert 1-F(3,J)+F(201,100*J)+F(1,100*J)<1
    assert F(J+2,J-2)<F(101,100)
    assert F(J-1,J+1)**2>F(99,100)
    assert 2*(2+F(202,100))*F(1,1000)<F(1,50)
    m = 6*B*H+B+3*r*r
    K = 1<<(8*(m+4*r+2)-1).bit_length()
    assert K%H==0 and (2*K)%(r*r)==0 and B*H%r==0


def star(r,J,B,H):
    # One representative per symmetric class. Signs use the star's center as zero.
    # Symmetry holds within classes under the selected tie rule and eager rereads.
    sizes = [1,r,r,r,r,1]
    a = [(0,1,B*H,1,H),(1,0,2*B*H,1,H),(4,5,B*H,1,H),
         (5,4,2*B*H,1,H),(5,0,B,1,1)]+[(i,i+1,r*r,2,r*r) for i in (1,2,3)]
    m = sum(c for _,_,c,_,_ in a)
    K = 1<<(8*(m+sum(sizes))-1).bit_length()
    T = 1<<(1024*J*(16*(m+1)*(2*K+1))**4).bit_length()
    p = [0]*6
    for steps in range(500000):
        err = [K*T,0,0,0,0,-K*T]
        width = [0]*6
        sq = [0]*6
        flow = []
        for u,v,c,num,den in a:
            cap = K*num//den
            h = cap*T*T//(T+cap*max(0,p[v]-p[u]))
            flow.append(c*h)
            err[u] -= c*h
            err[v] += c*h
            for i in (u,v):
                width[i] += c*h
                sq[i] += c*h*h
        def best(sign):
            chosen = [i for i in range(6) if sign*J*err[i]>width[i]]
            R = sum(sign*err[i] for i in chosen)
            W = sum(width[i] for i in chosen)
            S = sum(sq[i] for i in chosen)
            return J*R-W,sign,R,S,chosen
        gain,sign,R,S,chosen = max(best(1),best(-1))
        if not gain:
            assert 10*(p[4]-p[1])*K>=9*H*T
            assert 1000*flow[-2]<K*T
            return steps,round(flow[-2]/(K*T),8)
        step = min(T*T//(4*(isqrt(S-1)+1)),T*T*R//(4*S))
        assert step>0
        for i in chosen:
            p[i] += sign*step
    raise AssertionError('step cap')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for i in range(12,65):
        for j in [16,24,40]:
            margins(1<<i,1<<(i+j))
    print('large-parameter margin checks',159)
    for r in [2,4,8,16,32]:
        print('r, reduced first-stage steps and final middle flow',r,star(r,64,256,4096*r*r))
