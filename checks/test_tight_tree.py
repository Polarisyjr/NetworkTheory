from random import Random
from tight_tree import prepare,extract,rounding
from deficit import div


def slow(d,c):
    # A unit test oracle only. Successive shortest augmentations with reverse arcs.
    n = len(d)
    f = [0]*len(c)
    r = d.copy()
    while max(r)>0:
        s = r.index(max(r))
        dist = [None]*n
        dist[s] = 0
        prev = {}
        for _ in range(n):
            changed = False
            for e,(u,v,w) in enumerate(c):
                for i,j,z in ((u,v,1),(v,u,-1)):
                    if dist[i] is not None and (z==1 or f[e]):
                        new = dist[i]+z*w
                        if dist[j] is None or dist[j]>new:
                            dist[j] = new
                            prev[j] = i,e,z
                            changed = True
            if not changed:
                break
        t = min((i for i in range(n) if r[i]<0),key=dist.__getitem__)
        amount = min(r[s],-r[t])
        v = t
        while v!=s:
            v,e,z = prev[v]
            if z<0:
                amount = min(amount,f[e])
        v = t
        while v!=s:
            v,e,z = prev[v]
            f[e] += z*amount
        r[s] -= amount
        r[t] += amount
    assert div(n,c,f)==d
    y = [-x for x in dist]
    assert all(y[x]-y[v]<=w for x,v,w in c)
    assert sum(a*b for a,b in zip(y,d))==sum(z*w for z,(_,_,w) in zip(f,c))
    return y


def run(rng):
    solved = rejected = plain = 0
    for _ in range(180):
        n = rng.randrange(2,8)
        a = [(rng.randrange(n),rng.randrange(n),rng.randrange(5)) for _ in range(rng.randrange(12))]
        opt = min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                  for i in range(1,1<<(n-1),2))
        for jitter in (False,True):
            b,d,c = prepare(n,a,0,n-1,rng,jitter)
            y = slow(d,c)
            Q = 1+2*sum(x*z for x,z in zip(d,y))
            z = [(Q-1)*x for x in y]
            h = rounding(d,z,Q)
            assert sum(x*z for x,z in zip(d,h))==sum(x*z for x,z in zip(d,y))
            out = extract(n,a,0,n-1,b,d,c,z,Q)
            if out is None:
                if jitter:
                    rejected += 1
                else:
                    plain += 1
            else:
                assert opt==out[0]
                solved += int(jitter)
    assert plain>0 and solved>150,(solved,plain,rejected)
    print('decoded with jitter, retries, rejected without jitter',solved,rejected,plain)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run(Random(101))
