"""Rational graph identities, damped stationary equations and path speeds."""
from fractions import Fraction as F
from random import Random
from test_barrier_reduce import grad,hess,solve,mv,sub,product,inverse,transpose,plusdiag


def norm2(a):
    return sum(x*x for x in a)


def instance(rng,beta):
    tau = (1-beta)/(1+beta)
    n,k = 4,7
    def edge():
        a,b = rng.sample(range(n+1),2)
        scale = F(rng.randint(1,6),4)
        return [scale*(int(a==i)-int(b==i)) for i in range(n)]

    links = [edge() for _ in range(n)]
    L = plusdiag(product(transpose(links),links),[F(1)]*n)
    AT = [edge() for _ in range(k)]
    abc = [rng.choice([(3,4,5),(4,3,5),(12,5,13),(8,15,17)]) for _ in AT]
    a = [F(i,i+j) for i,j,_ in abc]
    scale = [F(z*(i+j),i*j) for i,j,z in abc]
    D = [s*s for s in scale]
    assert D==list(map(hess,a))
    H = [F(rng.choice([0,1,20,300])) for _ in AT]
    J = [v/d for v,d in zip(H,D)]
    M = [1/(1+tau*v) for v in J]
    BT = [[v/s for v in row] for row,s in zip(AT,scale)]
    def gram(cols,mat):
        return product(product(cols,inverse(mat)),transpose(cols))
    R = plusdiag(gram(BT,L),J)
    K = [[v+tau*sum(m*b[i]*b[j] for m,b in zip(M,BT)) for j,v in enumerate(row)]
         for i,row in enumerate(L)]
    AT2 = [[v*m for v in row] for row,m in zip(AT,M)]
    Q2 = [[(1-tau*tau)*v for v in row] for row in gram(AT2,K)]
    H2 = [(h+tau*d)*m for h,d,m in zip(H,D,M)]
    R2 = [[v/(s*t) for v,t in zip(row,scale)] for s,row in zip(scale,plusdiag(Q2,H2))]
    left = plusdiag([[tau*v for v in row] for row in R],[F(1)]*k)
    assert list(map(list,product(left,R2)))==plusdiag(R,[tau]*k)
    P = inverse(plusdiag(R,[F(1)]*k))
    T = plusdiag([[-2*v for v in row] for row in P],[F(1)]*k)
    x = [t+F(rng.randint(-10,10),10**7) for t in a]
    u = [s*(b-t) for s,b,t in zip(scale,x,a)]
    v = [(grad(b)-grad(t))/s for s,b,t in zip(scale,x,a)]
    w = [p+q for p,q in zip(u,v)]
    d = sub(v,u)
    U = [(p+tau*q)/(1+tau) for p,q in zip(u,v)]
    V = [(q+tau*p)/(1+tau) for p,q in zip(u,v)]
    e = [t+r for t,r in zip(V,mv(R,U))]
    assert max(map(abs,e))<F(1,2048)
    h = [2*t for t in mv(P,e)]
    assert sub(w,h)==[beta*t for t in mv(T,d)]
    rhs = [(1+tau)*t for t in solve(left,e)]
    load = mv(transpose(BT),[m*t for m,t in zip(M,e)])
    assert rhs==[(1+tau)*m*(t-tau*q) for m,t,q in zip(M,e,mv(BT,solve(K,load)))]
    c = [-grad(t)-s*r-q for t,s,r,q in zip(a,scale,rhs,mv(Q2,a))]
    assert all(grad(y)+b+q+l*(y-t)==0
               for t,y,b,q,l in zip(a,x,c,mv(Q2,x),H2))
    E = norm2(e)/(1-max(map(abs,e)))**2
    assert sum(map(abs,d))<=sum(p*q for p,q in zip(U,V))<=E
    slopes = [(hess(y)-z)/(hess(y)+z) for y,z in zip(x,D)]
    system = plusdiag([[-beta*t*z for t,z in zip(row,slopes)] for row in T],[F(1)]*k)
    # Elementary elimination requires nonzero pivots. All principal minors
    # are positive since the derivative of the fixed point map has norm < 1.
    speed = solve(system,[(1-beta)*t for t in mv(T,d)])
    cost = sum((1-beta*l*l)*q*q for l,q in zip(slopes,speed))
    assert cost<=(1-beta)*norm2(d)<=min(4*E,(1-beta)*E*E)
    assert bool(cost)==bool(beta<1)


if __name__=='__main__':
    rng = Random(313)
    values = [F(0),F(1,128),F(1,2),F(127,128),F(1)]
    for beta in values:
        for _ in range(20):
            instance(rng,beta)
    print('damping levels, graph instances, exact coordinates',len(values),100,700)
