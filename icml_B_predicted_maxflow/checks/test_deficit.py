"""Slow test fixtures only. Reproduce with python3 -B checks/test_deficit.py."""
from fractions import Fraction
from itertools import permutations, product
from random import Random
from deficit import div, mass, maxflow, feasible, round_deficit, residual


def noisy(n, arcs, s, t, K, rho):
    """Generate a witness with simultaneous capacity and divergence errors.
    Uses slow BFS augmentations to make a test input, never a time bound.
    """
    assert 1 <= rho and max(u for _, _, u in arcs) <= 2 * K
    adj = [[] for _ in range(n)]
    for i, (a, b, _) in enumerate(arcs):
        adj[a].append((b, i, 1))
        adj[b].append((a, i, -1))
    x = [0] * len(arcs)
    remain = (K + rho - 1) // rho + 2
    while remain:
        q = [s]
        prev = {s: None}
        for a in q:
            for b, i, sign in adj[a]:
                cap = arcs[i][2] - x[i] if sign > 0 else x[i]
                if cap and b not in prev:
                    q.append(b)
                    prev[b] = (a, i, sign, cap)
        if t not in prev:
            return None
        z, b = remain, t
        while b != s:
            b, _, _, cap = prev[b]
            z = min(z, cap)
        b = t
        while b != s:
            b, i, sign, _ = prev[b]
            x[i] += z * sign
        remain -= z
    if rho > 1 and 0 in x:
        i = x.index(0)
        x[i] = Fraction(-3, 4)
        j = next(j for j, z in enumerate(x) if z > 0)
        x[j] -= Fraction(1, 4)
    elif rho == 1:
        x = [Fraction(z * K, K + 2) for z in x]
    return x


def compare(n, arcs, rho):
    s, t = 0, n-1
    opt = min(sum(u for a, b, u in arcs if side[a] and not side[b])
              for bits in product(range(2), repeat=n-2) for side in [(1, *bits, 0)])
    f, x, S = maxflow(n, arcs, s, t, noisy, rho)
    assert f == opt == sum(u for a, b, u in arcs if a in S and b not in S)
    assert div(n, arcs, x) == [opt] + [0]*(n-2) + [-opt]
    assert all(0 <= z <= u and isinstance(z, int) for z, (_, _, u) in zip(x, arcs))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    rng = Random(4901)
    for caps in product(range(3), repeat=6):
        compare(3, [(a, b, u) for (a, b), u in zip(permutations(range(3), 2), caps)], 2)
    for _ in range(160):
        n = rng.randrange(2, 9)
        arcs = [(rng.randrange(n), rng.randrange(n), rng.randrange(15))
                for _ in range(rng.randrange(1, 24))]
        compare(n, arcs, rng.choice([1, 2, 3, 7]))
        d = div(n, arcs, [rng.randint(0, c) for _, _, c in arcs])
        x = feasible(n, arcs, d, noisy, 3)
        assert x is not None and div(n, arcs, x) == d
        for _ in range(10):
            D = 2 ** rng.randrange(1, 11)
            num = [rng.randint(0, D*c) for _, _, c in arcs]
            y = round_deficit(n, arcs, num, D, d)
            assert D * mass(residual(n, arcs, y, d)) <= mass(residual(n, arcs, num, [D*z for z in d]))
    compare(3, [(0, 1, 2**30+3), (1, 2, 2**30+2)], 2)
    print("OK: 890 max-flow/min-cut cases, 160 feasible demands, 1600 dyadic roundings")
