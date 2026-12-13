"""Checks for the M51 blocking implementation and the M52 separator."""
from random import Random
from itertools import product
from blocking import block
from deficit import div, maxflow
from reference import solve, interpolate, oracle, bfs_budget, scaled_budget, share_budget


def check_block(rng):
    for _ in range(5000):
        n = rng.randrange(2, 35)
        arcs = [(rng.randrange(n), rng.randrange(n), rng.randrange(1, 100))
                for _ in range(rng.randrange(160))]
        limit = rng.randint(1, 500)
        value, x = block(n, arcs, 0, n-1, limit)
        assert 0 <= value <= limit
        assert div(n, arcs, x) == [value]+[0]*(n-2)+[-value]
        adj = [[] for _ in range(n)]
        for (a,b,u), z in zip(arcs, x):
            assert 0 <= z <= u
            if z < u:
                adj[a].append(b)
        if value < limit:
            seen, stack = {0}, [0]
            while stack:
                for v in adj[stack.pop()]:
                    if v not in seen:
                        seen.add(v)
                        stack.append(v)
            assert n-1 not in seen
    # Long common prefix, repeated pushes, no recursion in the forest.
    length = 6000
    arcs = [(i, i+1, length) for i in range(length)]
    arcs += [(length, length+1, 1)]*length
    info = {}
    value, _ = block(length+2, arcs, 0, length+1, length, info)
    assert value == length and info['pushes'] == length


def normalized(n, m):
    return 1 << (8*(n+m)-1).bit_length()


def tower(k):
    arcs, n = [], 2
    for j in range(1, k+1):
        path = [0, *range(n, n+j), 1]
        n += j
        arcs.extend(zip(path, path[1:]))
    K = normalized(n, len(arcs))
    return n, [(a, b, 2*K//k) for a, b in arcs], K


def comb(k, stretch=True):
    """Bridges come before exits, so the first path can use every gate."""
    n, arcs, flags = 2+2*k, [], []

    def path(a, b, length, gate):
        nonlocal n
        p = [a, *range(n, n+length-1), b]
        n += length-1
        arcs.extend(zip(p, p[1:]))
        flags.extend([gate] * length)

    for i in range(k):
        a, b = 2+2*i, 3+2*i
        if i+1 < k:
            path(b, b+1, 4*(i+1), False)
        path(0, a, 1, True)
        path(a, b, 4*(i+1) if stretch else 1, True)
        path(b, 1, 1, True)
    K = normalized(n, len(arcs))
    q = 2*K//k
    return n, [(a, b, q) for a,b in arcs], K, [q*int(f) for f in flags]


def check_families():
    from segments import solve as old_solve
    n, arcs, K = tower(64)
    cap = [u for _,_,u in arcs]
    _, old, _ = old_solve(n, arcs, 0, 1, K, witness=cap)
    new = solve(n, arcs, 0, 1, K, bfs_budget(n,arcs,0,1), witness=cap)
    assert len(old) == 16 and len(new.phases) == 1
    print('tower k=64, old/new phases:', len(old), len(new.phases))
    # Give every internal vertex a one-hop path from s and to t.
    # Keep the 2K promise and the original capacity scale separation.
    n, plain, _ = tower(64)
    pairs = {(a,b) for a,b,_ in plain}
    extras = [(a,b,1) for v in range(2,n) for a,b in [(0,v),(v,1)] if (a,b) not in pairs]
    K = normalized(n,len(plain)+len(extras))
    arcs = [(a,b,2*K//64) for a,b,_ in plain] + extras
    g = [2*K//64]*len(plain) + [0]*len(extras)
    raw = solve(n,arcs,0,1,K,bfs_budget(n,arcs,0,1),witness=g)
    fixed = solve(n,arcs,0,1,K,scaled_budget(n,arcs,0,1),witness=g)
    assert len(raw.phases) == 16 and len(fixed.phases) == 1
    print('tower + unit shortcuts, BFS/scaled phases:', len(raw.phases), len(fixed.phases))
    local = solve(n,arcs,0,1,K,share_budget(n,arcs,0,1),witness=g)
    assert len(local.phases) == 1
    # Equal-capacity shortcuts share one inlet and one outlet.
    xhub, yhub = n, n+1
    extra = [(0,xhub),(yhub,1)]+[e for v in range(2,n) for e in [(xhub,v),(v,yhub)]]
    K = normalized(n+2,len(plain)+len(extra))
    q = 2*K//64
    arcs = [(a,b,q) for a,b,_ in plain]+[(a,b,q) for a,b in extra]
    g = [q]*len(plain)+[0]*len(extra)
    raw = solve(n+2,arcs,0,1,K,scaled_budget(n+2,arcs,0,1),witness=g)
    local = solve(n+2,arcs,0,1,K,share_budget(n+2,arcs,0,1),witness=g)
    assert len(raw.phases) >= 64//16 and len(local.phases) == 1
    print('tower + hubs, scaled/local share phases:',len(raw.phases),len(local.phases))
    # Pad local capacities behind two more single-edge bottlenecks.
    z, w = n+2, n+3
    pad = [(0,z),(w,1)]
    for i in range(n-2):
        p, r = n+4+2*i, n+5+2*i
        pad.extend([(z,p),(p,xhub),(yhub,r),(r,w)])
    N = n+4+2*(n-2)
    K = normalized(N,len(arcs)+len(pad))
    q = 2*K//64
    arcs = [(a,b,q) for a,b,_ in arcs] + [(a,b,q) for a,b in pad]
    g = [q]*len(plain)+[0]*(len(extra)+len(pad))
    hard = solve(N,arcs,0,1,K,share_budget(N,arcs,0,1),witness=g)
    print('tower + padded hubs, local share phases:',len(hard.phases))
    assert 40*len(hard.phases) >= 64
    n, arcs, K, g = comb(32)
    cap = [u for _,_,u in arcs]
    counts = []
    for b in range(9):
        x = solve(n, arcs, 0, 1, K, [b*u//8 for u in cap], witness=g)
        assert len(x.phases) >= 4
        counts.append(len(x.phases))
    assert sum(p['undo'] for p in x.phases) > 0
    print('comb k=32, phases at fractions 0/8 through 8/8:', counts)
    x, history = interpolate(n, arcs, 0, 1, K, [u-z for u,z in zip(cap,g)], g, 0, witness=g)
    assert x.status == 'flow' and len(history) > 1
    print('comb, supplied complementary masks:', history)
    auto = solve(n, arcs, 0, 1, K, bfs_budget(n,arcs,0,1), witness=g)
    assert len(auto.phases) == 1
    print('comb, BFS budget phases:', len(auto.phases))
    # A blocking step can consist exclusively of a circulation.
    z = solve(3, [(0,1,8),(1,0,8),(1,2,8)], 0, 2, 4, [8,8,8])
    assert [(p['d'],p['q']) for p in z.phases] == [(0,0),(1,2)]
    # Zero-length cycles are allowed and charge no paid mass.
    x = solve(4, [(0,1,8),(1,2,3),(2,1,3),(1,3,8)], 0, 3, 4, [8,3,3,8])
    assert x.phases[0]['cycles'] == 1 and x.paid == 0


def check_witnesses(rng):
    for _ in range(600):
        n = rng.randrange(2, 22)
        k = 16
        table = {}
        for _ in range(k):
            p = [0, *rng.sample(range(1,n-1), rng.randrange(n-1)), n-1]
            for e in zip(p, p[1:]):
                table[e] = table.get(e, 0)+1
        K = normalized(n, len(table))
        g = [v*(2*K//k) for v in table.values()]
        arcs = [(a, b, min(2*K,z+rng.randrange(K//4))) for (a,b),z in zip(table,g)]
        h = [rng.randint(0,u) for _,_,u in arcs]
        result = solve(n, arcs, 0, n-1, K, h, witness=g)
        assert result.status == 'flow'
        assert len(result.phases) <= 1 + sum(abs(z-y) for z,y in zip(h,g))//K
        # Force a predictor with zero error somewhere on the line, not
        # necessarily at its endpoints.
        swing = [rng.randint(0, min(z, u-z)) for z, (_,_,u) in zip(g,arcs)]
        result, _ = interpolate(n, arcs, 0, n-1, K, [z-v for z,v in zip(g,swing)],
                                [z+v for z,v in zip(g,swing)], 0, witness=g)
        assert result.status == 'flow'


def check_outer(rng):
    for _ in range(120):
        n = rng.randrange(2, 9)
        arcs = [(rng.randrange(n),rng.randrange(n),rng.randrange(20))
                for _ in range(rng.randrange(1,30))]
        val, x, side = maxflow(n, arcs, 0, n-1, oracle)
        opt = min(sum(u for a,b,u in arcs if cut[a] and not cut[b])
                  for bits in product(range(2),repeat=n-2) for cut in [(1,*bits,0)])
        assert val == opt == sum(u for a,b,u in arcs if a in side and b not in side)
        assert div(n, arcs, x) == [opt]+[0]*(n-2)+[-opt]
        assert all(0 <= z <= u for z,(_,_,u) in zip(x,arcs))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(51)
    check_families()
    check_block(rng)
    check_witnesses(rng)
    check_outer(rng)
    print('OK: 5000 blocking graphs, shared prefix, 600 witnesses, 120 outer runs')
