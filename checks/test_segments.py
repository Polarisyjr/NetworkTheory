"""M50 reference tests with explicit witnesses and a forced cancellation."""
from random import Random
from deficit import maxflow
from segments import solve, oracle

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    # First s-a-b-t, then s-c-b, undo a-b, continue a-d-t.
    edges = [(0,1,1),(1,2,4),(2,5,1),(0,3,1),(3,2,1),(1,4,1),(4,5,1)]
    x, levels, undos = solve(6, edges, 0, 5, 4)
    assert x == [1,0,1,1,1,1,1] and undos == 1
    # k branches of increasing length force k/4 different distances.
    k, K = 64, 65536
    arcs, nxt = [], 2
    for j in range(1, k+1):
        path = [0, *range(nxt, nxt+j), 1]
        nxt += j
        arcs.extend((a, b, 2*K//k) for a, b in zip(path, path[1:]))
    x, levels, _ = solve(nxt, arcs, 0, 1, K, witness=[2*K//k]*len(arcs))
    assert len(levels) == k//4
    print('Tower phases:', len(levels))
    rng = Random(50)
    for trial in range(350):
        n, K = rng.randrange(4, 18), 128
        routes = rng.randrange(6, 24)
        pieces = sorted(rng.sample(range(1, 2*K), routes - 1))
        table = {}
        for lo, hi in zip([0]+pieces, pieces+[2*K]):
            path = [0, *rng.sample(range(1, n-1), rng.randrange(1, n-1)), n-1]
            for e in zip(path, path[1:]):
                table[e] = table.get(e, 0) + hi-lo
        arcs = [(a, b, z + rng.randrange(12)) for (a,b), z in table.items()]
        x, _, _ = solve(n, arcs, 0, n-1, K, witness=list(table.values()))
        assert x is not None
        if trial < 30:
            value, _, _ = maxflow(n, arcs, 0, n-1, oracle)
            assert value >= 2*K
    print('OK: forced undo, 350 promised instances, 30 complete runs with cut certificates')
