"""Exhaust all eligible actions at a wired-grid state, then replay mixed edits."""
from fractions import Fraction as F
from math import isqrt
from random import Random
from curve_pivot import dyadic,edit,Prefix
from curve_grid import cube
from random_curve import projection,lift,parameters
from deficit import div


def h2(y,u):
    return 1/y**2+1/(u-y)**2


def sqrt_floor(q,prec):
    return F(isqrt(int(q*2**(2*prec))),2**prec)


def scores(y,g,u,S,delta):
    H = h2(y,u)
    r = H/S**2
    error = (g+1/y-1/(u-y))/delta
    return error**2/H,(r+1/r-2)/16,error


def W(Y,b,S,U,delta,p,up):
    den = 2**384
    def power(a,k):
        x = int(a*den)+up
        z = den
        while k:
            if k&1:
                z = z*x//den+up
            x = x*x//den+up
            k //= 2
        return z
    total = 0
    for y,z,s,u in zip(Y,b,S,U):
        for a in scores(y,s*s*y-z,u,s,delta)[:2]:
            total += power(a,p//2)
    return F(total,den)


def exhaustive():
    n,raw = cube(3,126,True)
    edges,c = lift(raw,0,1)
    N = len(edges)
    p = 32*parameters(len(raw),len(raw))[0]
    delta = F(1,2**40)
    gamma = F(1,2**(48+(p-1).bit_length()))
    tol = delta*gamma/2**48
    U = [F(w) for _,_,w in edges]
    Y = [u/2 for u in U]
    # Use the same physical scale ratio on both sides of a terminal.
    pi = [3*delta if i<2 else F(0) for i in range(n)]
    g = [pi[a]-pi[b] for a,b,w in edges]
    S = [dyadic(h2(y,u)) for y,u in zip(Y,U)]
    S[0] *= 4
    S[1] /= 4
    S[2] *= 8
    b = [s*s*y-a for s,y,a in zip(S,Y,g)]
    H = [s*s for s in S]
    assert projection(n,edges,H,b)==Y
    old = W(Y,b,S,U,delta,p,0)
    Z = F(0)
    counts = [0,0]
    gain = 0
    for i,(s,y,u) in enumerate(zip(S,Y,U)):
        rho,d,err = scores(y,g[i],u,s,delta)
        assert max(rho,d)<=4,(i,rho,d,s)
        Z += rho**(p-1)+d**(p-1)
        col = projection(n,edges,H,[s*int(i==j) for j in range(N)])
        for pivot,val in enumerate((rho,d)):
            if 4*val<1:
                continue
            counts[pivot] += 1
            weight = sqrt_floor(val**(p-1),256)
            if not pivot:
                R = h2(y,u)/s**2
                weight = sqrt_floor((R+2+1/R)*val**(p-1),256)
            gains = []
            for sign in ((-1,1) if pivot else (1,)):
                reading = y+sign*tol/s
                a = None if pivot else (1 if err>0 else -1)*delta*gamma
                newS,newb = S[:],b[:]
                edit(i,newS,newb,reading,h2(reading,u),a)
                if pivot:
                    assert newS[i]!=s
                    t = newS[i]**2/H[i]-1
                    a = t*s*(reading-y)/(1+t*s*col[i])
                    assert abs(a)<=2**10*tol
                pred = [v+a*w for v,w in zip(Y,col)]
                trial = projection(n,edges,[v*v for v in newS],newb)
                assert trial==pred
                gains.append(old-W(trial,newb,newS,U,delta,p,1))
            gain += weight*min(gains)
    assert min(counts)>0 and gain>=p*gamma*Z/4
    print('arcs power residual_actions reset_actions certified',N,p,*counts,True)


def replay(L,seed):
    rng = Random(seed)
    n,raw = cube(L,seed,True)
    edges,c = lift(raw,0,1)
    N = len(edges)
    y = [F(u,2) for a,b,u in edges]
    S = [dyadic(h2(x,u)) for x,(_,_,u) in zip(y,edges)]
    b = [s*s*x for s,x in zip(S,y)]
    unit = F(1,2**15)
    def rnd(x):
        return round(x/unit)*unit
    def values():
        return [s*x for s,x in zip(S,y)]
    states = [values()]
    changes = []
    counts = [0,0,0]
    def oracle(l,r):
        touched = {i for i in changes[l:r] if i is not None}
        counts[0] += 1
        counts[1] += len(touched)
        reset = {i:rnd(states[r][i]) for i in touched}
        diff = {}
        for i,(a,v) in enumerate(zip(states[l],states[r])):
            if i not in touched and rnd(v-a):
                diff[i] = rnd(v-a)
        counts[2] += len(diff)
        return reset,diff
    pref = Prefix(values(),oracle)
    for j in range(1,26):
        i = rng.randrange(4) if j%3==0 else rng.randrange(N)
        if j%3==0:
            # Stress overwrites with artificial changes, including reversals.
            t = S[i]*2**rng.choice([1,2]) if j%2 else S[i]/4
            b[i] += (t*t-S[i]**2)*y[i]
            S[i] = t
            changes.append(i)
        else:
            edit(i,S,b,None,None,F(rng.choice([-1,1]),256))
            changes.append(None)
        y = projection(n,edges,[s*s for s in S],b)
        assert not any(div(n,edges,y))
        states.append(values())
        pref.add(j)
        for i,x in enumerate(states[-1]):
            assert abs(pref.read(i)-x)<=len(pref.blocks)*unit/2
    print('side arcs prefixes resets differences',L,N,*counts)


if __name__=='__main__':
    exhaustive()
    replay(3,126)
    replay(4,127)
