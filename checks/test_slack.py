"""M143. Recover with a strict raw-slack cutoff, even for slightly infeasible y."""
from collections import Counter
from random import Random
from deficit import mass
from tight_tree import prepare, from_slack, tree_flow
from test_tight_tree import slow


def run(seed):
    rng = Random(seed)
    stats = Counter()
    for _ in range(160):
        n = rng.randrange(2, 8)
        a = [tuple(rng.randrange(n) for _ in range(2))+(rng.randrange(6),)
             for _ in range(rng.randrange(14))]
        opt = min(sum(w for u,v,w in a if (i >> u)&1 and not (i >> v)&1)
                  for i in range(1, 1 << (n-1), 2))
        b, d, base = prepare(n, a, 0, n-1, rng, False)
        m = len(base)
        M = 1 << (m-1).bit_length()
        old_A = 1+8*m*(len(d)-1)*mass(d)
        for gap in (1, 1 << 24):
            R = 8*M*gap
            A = 1+R*(len(d)-1)*mass(d)
            c = [(u,v,A*(w//old_A)+rng.randint(1, R)) for u,v,w in base]
            y = slow(d, c)
            slacks = [w-y[u]+y[v] for u,v,w in c]
            I = [e for e,z in enumerate(slacks) if z == 0]
            bad = len(I) != len(d)-1 or any(0 < z < gap for z in slacks)
            stats['gap_bad'] += bad
            # Relative to y*, slack on each tree edge is either tiny negative
            # or a small positive; supply-weighted error is bounded explicitly.
            B = 1 << max(m, sum(abs(v) for v in d), max(w for _,_,w in c)).bit_length()
            Q = B**48
            for mode in (0, 1):
                if mode == 0:
                    z = [Q*v+rng.randint(-1,1) for v in y]
                else:
                    loss = Q*gap//(16*(1+sum(p*v for p,v in zip(y,d))))
                    z = [v*(Q-loss) for v in y]
                L = [Q*w-z[u]+z[v] for u,v,w in c]
                assert min(L) >= -Q//B**16
                assert 16*sum((Q*u-v)*w for u,v,w in zip(y,z,d)) <= gap*Q
                stats['negative'] += int(min(L) < 0)
                if not bad:
                    x = tree_flow(d,c,I)
                    assert x is not None and min(x[e] for e in I) > 0
                    assert 8*sum(abs(L[e]) for e in I) <= gap*Q
                    assert [i for i,u in enumerate(L) if 2*u < gap*Q] == I
                result = from_slack(n, a, 0, n-1, b, c, z, Q, gap)
                assert result or bad
                if result:
                    assert result[0] == opt
                    stats['returned'] += 1
                else:
                    stats['retry'] += 1
    print('M143', sorted(stats.items()))


run(143)


def actual():
    from shift_dual import exhaustive
    rng = Random(144)
    a = [(0, 1, 3)]
    b,d,c = prepare(2,a,0,1,rng)
    for gap in (1, 1 << 24):
        m = len(c)
        old_A = 1+8*m*(len(d)-1)*mass(d)
        R = 8*(1 << (m-1).bit_length())*gap
        A = 1+R*(len(d)-1)*mass(d)
        E = [(u,v,A*(w//old_A)+rng.randint(1, R)) for u,v,w in c]
        y,Q,steps,first,last = exhaustive(d, E, raw_gap=gap)
        out = from_slack(2, a, 0, 1, b, E, y, Q, gap)
        assert out == (3, [3], {0})
        print('M143 actual gap, exponents, steps, certificate', gap, first, last, steps, out)


actual()
