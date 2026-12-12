"""Reference continuation for a random C1 piecewise quadratic barrier.

This is an exact, deliberately slow oracle. Dynamic detection of the next
crossing is NOT implemented. All returned values have a flow/cut certificate.
"""
from bisect import bisect_left
from fractions import Fraction as Q
from deficit import div, mass, round_deficit
from tight_tree import verify_transport


def parameters(m,U):
    N = 2*(m+1)
    P = (64*N*(U+1)-1).bit_length()
    K = 8*P
    return P,K,128*N*K


def lift(g,s,t):
    assert all(type(w) is int and w>0 for u,v,w in g) and g and s!=t
    h = g+[(t,s,sum(c for u,v,c in g))]
    return h+[(v,u,c) for u,v,c in h],[0]*len(g)+[-1]+[2]*len(h)


def knots(h,P,K,rng,bits=None):
    """A record is (physical threshold, curvature increment when moving right).
    Return one sorted list per variable and a mask coverage flag.
    """
    if bits is None:
        bits = 150*P
    assert bits>K
    rows = []
    safe = True
    for u,v,c in h:
        row = []
        for side in (0,1):
            deep = 0
            for k in range(3,K+1):
                if not rng.getrandbits(3):
                    continue
                deep += int(k>=7*P)
                base = 1<<(bits-k)
                r = Q(c*(base+rng.randrange(base)),1<<bits)
                w = Q(1<<(2*k),c*c)
                row.append((c-r,w) if side else (r,-w))
            safe = safe and deep>=2
        rows.append(sorted(row))
    return rows,safe


def projection(n,h,weights,load):
    """Solve min sum w_i x_i^2/2 - load_i x_i on the circulation subspace."""
    L = [[Q(0) for _ in range(n+1)] for _ in range(n)]
    for (u,v,c),w,b in zip(h,weights,load):
        z = 1/w
        L[u][u] += z
        L[v][v] += z
        L[u][v] -= z
        L[v][u] -= z
        L[u][n] += z*b
        L[v][n] -= z*b
    for i in range(n):
        if not L[i][i]:
            assert not any(L[i])
            continue
        for j in range(i+1,n):
            if L[j][i]:
                a = L[j][i]/L[i][i]
                for k in range(i,n+1):
                    L[j][k] -= a*L[i][k]
    p = [Q(0)]*n
    for i in reversed(range(n)):
        if L[i][i]:
            p[i] = (L[i][n]-sum(L[i][j]*p[j] for j in range(i+1,n)))/L[i][i]
    x = [(b-p[u]+p[v])/w for (u,v,_),b,w in zip(h,load,weights)]
    assert not any(div(n,h,x))
    return x


def decode(n,g,s,t,x):
    """Use only the original and return coordinates. Check exact integers."""
    F = int(round(x[len(g)]))
    den = 1<<(32*len(g)).bit_length()
    num = [max(0,min(den*c,int(round(z*den)))) for (_,_,c),z in zip(g,x)]
    d = [F*((v==s)-(v==t)) for v in range(n)]
    if mass([den*b-z for b,z in zip(d,div(n,g,num))])>=den:
        return None
    y = round_deficit(n,g,num,den,d)
    cert = [0]*(2*len(g)+1)
    cert[::2] = y+[F]
    return verify_transport(n,g,s,t,cert)


def exact(n,g,s,t,rng,*,stats=None,visit=None,cap=None):
    """Try one sample. Reject ties or a missing deep band."""
    h,c = lift(g,s,t)
    P,K,T = parameters(len(g),sum(w for u,v,w in g))
    rows,safe = knots(h,P,K,rng)
    if not safe:
        return None
    x = [Q(w,2) for u,v,w in h]
    W = [Q(1,w*w) for u,v,w in h]
    idx = [bisect_left(row,(z,)) for row,z in zip(rows,x)]
    initial = idx[:]
    now = count = 0
    if stats is None:
        stats = {}
    if cap is None:
        cap = 1<<26
        cap *= len(h)*P*P
    while True:
        velocity = projection(n,h,W,[-v for v in c])
        end = Q(T)
        hit = None
        collision = False
        for i,(row,d,j,z) in enumerate(zip(rows,velocity,idx,x)):
            p = j if d>0 else j-1
            if not d or not 0<=p<len(row):
                continue
            when = now+(row[p][0]-z)/d
            if when<=now:
                return None
            if when==end:
                collision = True
            if when<end:
                end = when
                hit = i
                collision = False
        if collision:
            return None
        if visit is not None:
            visit(h,c,rows,now,end,x,velocity,hit)
        x = [z+(end-now)*d for z,d in zip(x,velocity)]
        assert all(0<z<w for (_,_,w),z in zip(h,x))
        now = end
        if hit is None:
            break
        count += 1
        if count>cap:
            return None
        i = hit
        up = velocity[i]>0
        j = idx[i] if up else idx[i]-1
        r,change = rows[i][j]
        assert x[i]==r
        W[i] += change if up else -change
        idx[i] += 1 if up else -1
        assert W[i]>0
    stats.update(events=count,recross=count-sum(abs(a-b) for a,b in zip(idx,initial)),
                 knots=sum(map(len,rows)),end=T,scale=P)
    return decode(n,g,s,t,x)
