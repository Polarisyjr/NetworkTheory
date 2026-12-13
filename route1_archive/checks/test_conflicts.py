from random import Random
from conflicts import decide
from test_local import samples,spanning,leaves


def brute(rng):
    yes = no = forced = reduced = 0
    for _ in range(900):
        n,a = samples(rng)
        C = rng.choice([spanning,leaves])(n,a,[w for _,_,w in a])
        if len(C.parent)>12:
            continue
        bound = [rng.randrange(0,30) for _ in C.parent[:-1]]
        free = [rng.randrange(0,16) for _ in a]
        z = [rng.randint(-w,w) for w in bound]
        for e,path in enumerate(C.inc):
            t = rng.randint(-free[e],free[e])
            for j,s in path:
                z[j] += t*s
        if rng.randrange(2):
            for i in range(3):
                z[rng.randrange(len(z))] += rng.randint(-25,25)
        out = decide(C,a,free,z,bound)
        ok = True
        for mask in range(1<<len(z)):
            coeff = [(mask>>j&1)-(mask>>p&1) for j,p in enumerate(C.parent[:-1])]
            demand = abs(sum(c*x for c,x in zip(coeff,z)))
            cap = sum(abs(c)*w for c,w in zip(coeff,bound))
            cap += sum(f for (u,v,_),f in zip(a,free) if (mask>>u^mask>>v)&1)
            if demand>cap:
                ok = False
                break
        assert ok==(out.flow is not None)
        yes += int(ok)
        no += int(not ok)
        forced += out.forced
        reduced += int(out.nodes<len(C.parent))
    print('feasible, separated, forced arcs, contracted cases',yes,no,forced,reduced)


def coupled(rng):
    from hot import project,Trace
    from test_local import Potential,adaptive
    moves = nodes = total = 0
    for _ in range(150):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-18,18)*P.T//512 for _ in range(n)]
        C = rng.choice([leaves,spanning])(n,a,P.current())
        w = Trace()
        assert project(P,C,w,audit=True,conflict=True)
        moves += w.joint_moves
        notes = w.queries
        total += notes
        nodes = max(nodes,w.peak)
    print('150 stages, checks, actual separating steps, largest residual graph',total,moves,nodes)
    a = [(0,1,128),(1,2,128),(1,0,9),(2,0,29)]
    assert adaptive(3,a,0,2,64,builder=leaves,quotient='conflicts',audit=True)[0]=='weak'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    brute(Random(94))
    coupled(Random(940))
