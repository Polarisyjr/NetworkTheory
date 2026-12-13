"""M151. Enumerate the conditional law at fixed averaging histories."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


def average(matrix, edges, d, rounded=False):
    out = [[2*d*v for v in row] for row in matrix]
    for i, j in edges:
        for k in range(len(matrix[0])):
            delta = matrix[i][k]-matrix[j][k]
            out[i][k] -= delta
            out[j][k] += delta
    if rounded:
        return [[x//(2*d) for x in row] for row in out]
    return [[F(x, 2*d) for x in row] for row in out]


def centered(matrix, live):
    mean = [F(sum(matrix[i][k] for i in live), len(live)) for k in range(len(matrix[0]))]
    return {i: sum((x-y)**2 for x, y in zip(matrix[i], mean)) for i in live}


def quadratic():
    labels = list(product((0, 1), repeat=3))
    rows = [(1, x, y, z, x*y, x*z, y*z) for x, y, z in labels]
    signs = [tuple((-1)**sum(a*b for a, b in zip(row, seed)) for row in rows)
             for seed in product((0, 1), repeat=7)]
    assert len(set(signs)) == 128 < 2**len(labels)
    for group in combinations(range(8), 4):
        counts = Counter(tuple(v[i] for i in group) for v in signs)
        assert len(counts) == 16 and set(counts.values()) == {8}
    return signs


def enumerate_step(n, edges, history, live, rounded, law=None):
    d, psi = 8, F(1, 2)
    # Enough precision for this finite prefix, including histories of length 9.
    Q = 1 << 20
    assert 4096*n*len(history) <= Q*psi
    graph = [(i, j) for i, j in edges if i in live and j in live]
    size = len(live)
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    for old in history:
        I = average(I, old, d)
    r = centered(I, live)
    phi = sum(r.values())
    assert phi > F(1, 16)
    energy = sum((a-b)**2 for i, j in graph for a, b in zip(I[i], I[j]))/F(d)
    drop = phi-sum(centered(average(I, graph, d), live).values())
    assert 2*drop >= energy
    b = n*F(len(history), Q)**2 if rounded else F(0)
    assert 8192*b <= psi**2*phi
    if law is None:
        law = list(product((-1, 1), repeat=n))
    count = len(law)
    Zavg = Zcut = D = selected = captured = energy_sum = F(0)
    fourth = {i: F(0) for i in live}
    avg = noisy = 0
    for signs in law:
        x = [sum(a*t for a, t in zip(row, signs)) for row in I]
        y = x
        if rounded:
            tmp = [[t*Q] for t in signs]
            for old in history:
                tmp = average(tmp, old, d, True)
            y = [F(row[0], Q) for row in tmp]
            noisy += x != y
            assert max(abs(a-b) for a, b in zip(x, y)) <= F(len(history), Q)
        mu = sum(x[i] for i in live)/F(size)
        z = {i: (x[i]-mu)**2 for i in live}
        Z = sum(z.values())
        for i in live:
            fourth[i] += z[i]**2
        E = sum((x[i]-x[j])**2 for i, j in graph)/F(d)
        energy_sum += E
        my = sum(y[i] for i in live)/F(size)
        Y = sum((y[i]-my)**2 for i in live)
        Ey = sum((y[i]-y[j])**2 for i, j in graph)/F(d)
        if psi**2*Y <= 128*Ey:
            avg += 1
            Zavg += Z
            D += drop
            assert psi**2*Z <= 512*E+1026*b
        else:
            u = max(({i: max(F(0), s*(y[i]-my))**2 for i in live} for s in (-1, 1)),
                    key=lambda v: sum(v.values()))
            for t in sorted(set(u.values())):
                if 8*size*t < Y:
                    continue
                S = {i for i in live if u[i] >= t}
                if sum((i in S) != (j in S) for i, j in graph) <= psi*d*len(S):
                    break
            else:
                raise AssertionError('missing sweep')
            assert 0 < 9*len(S) <= 8*size and 4*sum(u[i] for i in S) >= Y
            mass = sum(r[i] for i in S)
            gain = phi-sum(centered(I, live-S).values())
            U = sum(z[i] for i in S)
            assert gain >= mass and Z <= 16*U+18*b
            Zcut += Z
            D += gain
            selected += mass
            captured += U
    assert energy_sum == count*energy and Zavg+Zcut == count*phi
    assert all(fourth[i] <= 3*count*r[i]**2 for i in live)
    assert Zavg <= 3*avg*phi+count*phi/4
    assert captured <= 48*selected+count*phi/64
    assert psi**2*Zavg <= 512*count*energy+1026*count*b
    assert Zcut <= 16*(48*D+count*phi/64)+18*count*b
    assert avg*energy <= 2*D and psi**2*count*phi <= 49152*D
    return avg, count-avg, noisy, int(2*Zavg >= count*phi)


def main():
    n = 7
    edges = [(i, j) for i, j in combinations(range(n), 2) if i//3 == j//3]
    edges.append((0, 1))  # parallel
    live = set(range(n))
    smaller = live-{5, 6}
    reduced = [(i, j) for i, j in edges if i in smaller and j in smaller]
    cases = [(edges, [edges]*t, live) for t in (0, 2, 7, 9)]
    cases += [(edges, [edges]*3+[reduced]*6, smaller), ([], [], live)]
    out = [enumerate_step(n, graph, hist, points, rounded)
           for graph, hist, points in cases for rounded in (False, True)]
    a, c, noisy, high = map(sum, zip(*out))
    assert a and c and noisy and 0 < high < len(out)
    assert any(i and j for i, j, _, _ in out)
    law = quadratic()
    short = [enumerate_step(8, edges, [edges]*t, set(range(8)), True, law)
             for t in (0, 7, 9)]
    assert sum(i+j for i, j, _, _ in short) == 3*len(law)
    print('quadratic signs, four-point marginals, rounded decisions', len(law), 70, 3*len(law))
    print('conditional laws, average, sweep, rounded differences, high average mass',
          len(out), a, c, noisy, high)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
