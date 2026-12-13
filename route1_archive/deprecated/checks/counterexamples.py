"""Reproducible checks for the corrected statements. Run without -O."""
from fractions import Fraction as Q
from pathlib import Path
import math
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from verify_stage3_bounded_general_graph_ipm import make_2d_grid_instance
from verify_sprint18_p0_serial_bottleneck_refutes_boxquad import build_serial_bottleneck_chain
from verify_sprint45_double_broom_kswap_wall import build_double_broom


def grid():
    _, n, edges, c, f0, ref, target = make_2d_grid_instance(8, seed=50)
    better = f0 + 2 * (ref - f0)
    assert min(better) >= 0 and max(better) <= 1
    div = np.zeros(n)
    for (u, v), d in zip(edges, better - f0):
        div[u] -= d
        div[v] += d
    assert np.max(abs(div)) < 1e-12 and c @ better < target
    print(f'M24 grid 8x8   target={target:.8f} feasible={c @ better:.8f}')


def serial(r):
    # Known optimum used ONLY as a witness against a geometry-only lower bound.
    _, edges, _, m, optimum = build_serial_bottleneck_chain(r)
    u = np.array([e[5] for e in edges])
    c = np.array([e[6] for e in edges])
    f0 = np.array([e[7] for e in edges])
    star = np.array([v for j in range(1, r+1) for v in (j, r+2-j)] + [r+2])
    assert max(abs(c)) == r+1 and c @ star == optimum
    assert np.all(star <= u) and np.all(star >= 0)
    gap0 = float(c @ f0 - optimum)
    assert gap0 == (2*r*r + 4*r + 5) / 4
    alpha = 1 / (4 * math.log2(m))
    rho = 1 / (4 * (r + 2))
    t, count, max_step = 0., 0, 0.
    goal = 1 - 1 / (32 * gap0)
    while t < goal:
        nxt = min(goal, t + min(t + rho, 1 - t) / 32)
        f = f0 + t * (star - f0)
        g = f0 + nxt * (star - f0)
        assert np.allclose(g[:-1:2] + g[1:-1:2], g[-1], rtol=0, atol=1e-12)
        assert np.all(g > 0) and np.all(g < u)
        for a, q in [(alpha, 20*m), (0, 2*m)]:
            ell = f**(-1-a) + (u-f)**(-1-a)
            max_step = max(max_step, float(max(abs((g-f)*ell))))
            def barrier(x):
                slacks = np.r_[x, u-x]
                return sum(slacks**(-a)) if a else -sum(np.log(slacks))
            assert q * math.log((1-nxt)/(1-t)) + barrier(g) - barrier(f) < 0
        count += 1
        t = nxt
    assert max_step <= .25 and abs(c @ g - optimum - 1/32) < 1e-8
    print(f'M33 r={r:4} W={r+1} gap0={gap0} steps={count} max_scaled={max_step:.6f}')


def broom(L, q):
    n, edges, bridge, left, right, *_ = build_double_broom(L, q)
    edges.update(zip(left, right))
    side = {0} | (set(range(2, 2+q*L)) - set(left))
    for deleted in (False, True):
        if deleted:
            edges.remove(bridge)
        cut = sum((u in side) != (v in side) for u, v in edges)
        vol = sum((u in side) + (v in side) for u, v in edges)
        assert vol <= len(edges) and n == 2*q*L+2
        assert cut == q+1-deleted and vol == (2*L-1)*q+1-deleted
        assert Q(cut, vol) < Q(1, L)
        print(f'M46 L={L} q={q} deleted={deleted} cut/vol={Q(cut, vol)} < 1/{L}')


def pushes():
    # 0 -> 1 -> 2 -> 3, unit capacities. Standard initial saturation, then local steps.
    h, excess = [2, 0, 0, 0], [-1, 1, 0, 0]
    for u in [1, 2]:
        assert excess[u] == 1
        h[u] = 1 + min(h[u-1], h[u+1])
        assert max(h) <= 2 and h[u] == h[u+1]+1
        excess[u] -= 1
        excess[u+1] += 1
    assert excess == [-1, 0, 0, 1]
    print(f'M48 capped path length=3 cap=2 delivered={excess[3]} heights={h}')


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Assertions required')
    grid()
    for r in [4, 32, 128, 512]:
        serial(r)
    broom(4, 8)
    pushes()
