import random, sys, time, math
from fractions import Fraction
from hp import Pruner, conductance, check_expansion


def rand_graph(rng, n, mult, pad_mode):
    edges = []
    for u in range(n):
        for v in range(u + 1, n):
            k = rng.choice(mult)
            edges += [(u, v)] * k
    realdeg = [0] * n
    for u, v in edges:
        realdeg[u] += 1
        realdeg[v] += 1
    if pad_mode == 'double':          # the 2*Delta padding of M99/M136
        Delta = max(realdeg)
        deg = [2 * Delta] * n
    elif pad_mode == 'tight':
        deg = [max(1, x) for x in realdeg]
    else:
        deg = [max(1, x + rng.randint(0, 3)) for x in realdeg]
    return edges, deg


def run(seed, n, mult, pad_mode, cfac, early, strategy):
    rng = random.Random(seed)
    edges, deg = rand_graph(rng, n, mult, pad_mode)
    if not edges:
        return None
    phi = conductance(n, edges, deg)
    if not phi:
        return None
    b = math.ceil(4 / phi)
    c = cfac * b
    p = Pruner(deg, edges, b, c, early=early, rng=rng)
    assert all(p.livev) and p.P == 0
    stats = dict(tr=0)
    target = rng.randrange(n)
    while True:
        alive = [e for e in range(len(edges)) if p.livee[e]]
        if not alive:
            break
        if strategy == 'random':
            e = rng.choice(alive)
        elif strategy == 'vertex':       # clear a row, like M136 drains
            row = [e for e in alive if target in edges[e]]
            if not row:
                # after draining, target must be gone if block had >=2 vertices
                assert not p.livev[target], "drained vertex survived"
                cand = [v for v in range(n) if p.livev[v] and any(p.livee[e] for e, _ in p.adj[v])]
                if not cand:
                    break
                target = rng.choice(cand)
                continue
            e = row[0]
        else:                              # 'cut': delete edges across a fixed bisection first
            half = set(range(n // 2))
            cr = [e for e in alive if (edges[e][0] in half) != (edges[e][1] in half)]
            e = rng.choice(cr) if cr else rng.choice(alive)
        p.delete(e)
        check_expansion(p, phi)
        # time/ledger claims
        if b == c:
            assert 13 * p.Z <= 16 * b * p.H * (p.L0 + 2 * p.D), "Z bound (b=c)"
        assert p.W <= p.P
    # final: isolated live vertices must not exist unless everything is consistent
    for v in range(n):
        if p.livev[v]:
            assert p.lost[v] * b * 16 <= 16 * deg[v]
    return dict(b=b, H=p.H, D=p.D, P=p.P, W=p.W, Z=p.Z, prunes=p.nprune, down=p.ndown, maxh=p.maxh,
                live=sum(p.livev), phi=str(phi))


if __name__ == '__main__':
    t0 = time.time()
    cnt = 0
    agg = dict(prunes=0, down=0, top=0)
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 60
    seed = 0
    while time.time() - t0 < budget:
        seed += 1
        rng = random.Random(1000 + seed)
        n = rng.choice([3, 4, 5, 6])
        mult = rng.choice([[0, 1, 1], [1], [0, 1, 2, 5], [1, 2], [0, 0, 1, 8]])
        pad = rng.choice(['double', 'tight', 'rand'])
        cfac = rng.choice([1, 1, 2, 3])
        early = rng.choice([True, False]) if len(sys.argv) < 3 else (sys.argv[2] == 'early')
        strat = rng.choice(['random', 'vertex', 'cut'])
        res = run(seed, n, mult, pad, cfac, early, strat)
        if res is None:
            continue
        cnt += 1
        agg['prunes'] += res['prunes']
        agg['down'] += res['down']
        agg['top'] += res['maxh'] == res['H']
        if cnt % 20 == 0:
            print(cnt, seed, n, pad, cfac, early, strat, res, flush=True)
    print('runs', cnt, agg, 'time', time.time() - t0)
