"""Exact single-arc primal-dual actions and a changing-column replay audit."""
from fractions import Fraction as F
from random import Random
from random_curve import lift,projection
from deficit import div


def H(a,u):
    return 1/a**2+1/(u-a)**2


def deriv(a,u):
    return 1/(u-a)-1/a


def test(seed):
    rng = Random(seed)
    n = 4
    arcs = [(0,1,1),(0,2,1),(1,3,1),(2,3,1),(1,2,1)]
    h,c = lift(arcs,0,3)
    N = len(h)
    u = [F(w) for i,j,w in h]
    y = [v/2 for v in u]
    L = 4096
    r = F(1,4096*L)
    xi = r/(2**16*L)
    a = [w+r*rng.randint(-2,2)/16 for w in y]
    curvature = [H(z,v) for z,v in zip(a,u)]
    pi = [r*rng.randint(-8,8)/(L*16) for _ in range(n)]
    t = r/(4*L)
    g = [pi[i]-pi[j]-t*b for (i,j,w),b in zip(h,c)]
    step = r/(16*L)
    g = [v+step*(v-F(b,len(arcs))) for v,b in zip(g,c)]
    t += step*(t+F(1,len(arcs)))
    assert all(z+t*b==(1+step)*(pi[i]-pi[j]) for z,b,(i,j,w) in zip(g,c,h))

    def radius(i,point,flow,grad):
        z = H(point,u[i])
        d = grad-deriv(point,u[i])-z*(flow-point)
        return d,(flow-point)**2*z+L**2*d*d/z

    old = [radius(i,a[i],y[i],g[i]) for i in range(N)]
    assert max(z for d,z in old)<(4*r)**2
    total = 0
    for i,(_,sq) in enumerate(old):
        if sq<(r/8)**2:
            continue
        col = projection(n,h,curvature,[F(j==i) for j in range(N)])
        for sign in (-1,1):
            b = y[i]+sign*xi/8
            val = g[i]-sign*xi/4
            force = deriv(b,u[i])-val
            assert force**2/curvature[i]<=4*sq/L**2
            yy = [z-force*w for z,w in zip(y,col)]
            gg = [v+force*((i==j)-w*f)
                  for j,(v,w,f) in enumerate(zip(g,col,curvature))]
            assert not any(div(n,h,yy))
            assert not any(projection(n,h,[F(1)]*N,[z+t*b for z,b in zip(gg,c)]))
            for j in range(N):
                d,s = radius(j,b if i==j else a[j],yy[j],gg[j])
                if j!=i:
                    assert d==old[j][0]
                else:
                    assert 64*s<=sq
            total += 1
    return total


def replay():
    # A unit oriented cycle with varying resistances. Q_ki=sqrt(H_k H_i)/sum H.
    # Each column sample selects k with probability H_k/sum H.
    N = 6
    events = []
    counts = [0]*N
    by_level = [0]*8
    blocks = 0
    for j in range(53):
        i = (j%3 if j%5 else j%N)
        counts[i] += 1
        roots = [F(10+((k+j*j)%4),10) for k in range(N)]
        impulse = F((-1)**j,100)
        events.append((i,roots,impulse))
        width = 1
        while (j+1)%width==0:
            part = events[-width:]
            by_level[width.bit_length()-1] += sum(counts[e] for e,_,_ in part)
            for k in range(N):
                variance = F(0)
                for e,root,b in part:
                    denom = sum(t*t for t in root)
                    prob = root[k]**2/denom
                    weight = root[e]/root[k]
                    q = root[e]*root[k]/denom
                    assert prob*weight==q
                    # Both physical columns, without the deterministic identity.
                    for scale in (root[k],1/root[k]):
                        assert prob*weight*b*scale==q*b*scale
                    variance += prob*weight**2/counts[e]
                assert variance<=2
            blocks += 1
            width *= 2
    assert max(by_level)<=sum(c*c for c in counts)
    return blocks,max(counts),max(by_level),sum(c*c for c in counts)


if __name__=='__main__':
    print('states signed_trials',16,sum(test(s) for s in range(16)))
    print('replay blocks max_count max_level sum_sq',*replay())
