"""Independent pullback checks on a deeper chain with nonzero suffix rebuilds."""
from collections import Counter
from random import Random
from chain_paths import Solver, base, width
from test_rows import quotient


def prefix(depth,length):
    rng = Random(109)
    _,d,c = base.prepare(3,[(0,1,4),(1,2,2),(0,2,1)],0,2,rng)
    class Deep(Solver):
        pass
    Deep.depth = depth
    t = Deep(d,c,rng)
    steps = checks = flipped = rebuilds = distinct = 0
    for k in range(-4*t.l,8*t.l+1):
        if sum(t.y[i]*v for i,v in enumerate(d))<0:
            t.y = dict.fromkeys(t.V,0)
        t.init(k)
        local = 0
        while steps < length:
            options = t.query()
            if not options:
                if t.failure():
                    break
                continue
            allopts = []
            real = t.edges
            a = b = 1
            for j,L in enumerate(t.layers):
                f = L.f
                z = Counter()
                for v in L.g:
                    z[L.rep[v]] += L.g[v]
                assert dict(z)==L.mass
                for e in f.cap.keys()-f.cut:
                    # Explicit component behind the endpoint, using no segment data.
                    root = f.rep[e]
                    seen = {root}
                    todo = [root]
                    for v in todo:
                        for u in f.adj[v]:
                            edge = v if f.par[v]==u else u
                            if u not in seen and edge!=e and edge not in f.cut:
                                todo.append(u)
                                seen.add(u)
                    S = {L.V[i] for i,r in enumerate(f.rep) if r==root and i not in seen}
                    assert S and S.isdisjoint(L.mass)
                    side = sum(L.g[i] for i in S)
                    endpoint,score = f.descriptor(e)
                    assert score==side and L.V[endpoint] in S
                    flipped += endpoint!=e
                    assert width(real,S)<=2*f.cap[e]
                    if base.J*abs(side)>2*f.cap[e]:
                        allopts.append(j)
                    checks += 1
                real = quotient(real,L.rep)
                if L.active:
                    a *= 33
                    b *= 32
                names = sorted(z)
                for mask in range(1,1<<(len(names)-1)):
                    S = {x for i,x in enumerate(names) if mask>>i&1}
                    assert a*width(real,S)==b*width(L.out,S)
                    distinct += 1
            opt = options[0]
            for cand in options[1:]:
                if abs(cand[4])*opt[3]>abs(opt[4])*cand[3]:
                    opt = cand
            assert opt[0] == min(allopts,default=depth)
            t.move(opt)
            steps += 1
            local += 1
            if local%t.m==0:
                t.init(k)
            elif steps%11==0 and len(set(t.y.values()))>1:
                # Extra, deliberately scheduled suffix rebuild. Keep open blocks.
                j = 1+rebuilds%(depth-1)
                t.cnt[j:] = [0]*(depth-j)
                before = t.read()
                t.install(j)
                assert before==t.read()
                rebuilds += 1
        if steps==length:
            break
    counts = [t.stats['move'+str(i)] for i in range(depth+1)]
    assert steps==sum(counts)==length and all(counts) and rebuilds and distinct and flipped
    print('depth, steps by layer, sides, reversed, cuts, extra suffix rebuilds',
          depth,counts,checks,flipped,distinct,rebuilds)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    prefix(3,128)
    prefix(4,128)
