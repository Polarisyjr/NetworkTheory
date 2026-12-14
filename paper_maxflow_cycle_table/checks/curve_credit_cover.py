"""Integer credit tests for successive shell cuts and high-arity tree paths."""
from collections import Counter
from itertools import combinations
from math import fsum
from random import Random


def split(block, levels, k, unit, total, stats):
    # All masses have denominator unit**k. Scale the rounded exponential
    # weights by the same power of two, exactly, within a block.
    exp = {v: total[v]//unit for v in block}
    top = max(exp.values())
    w = {v: 1 << (top-exp[v]) for v in block}
    mass, loss = [0], [0]
    for group in levels:
        mass.append(mass[-1]+sum(block[x]**k for x in group))
        loss.append(loss[-1]+sum(w[x]*block[x] for x in group))
    cap = unit**k
    assert 0 < 2*mass[-1] <= cap
    for i in range(1, len(levels)):
        a, b = 4*k+1, 4*k
        if mass[i]*(1 << k) <= cap:
            a, b = 2, 1
            while mass[i]*(2*a)**k <= cap:
                a *= 2
        m, end = mass[i+1], mass[-1]
        cost = loss[i+1]-loss[i]
        left = (a-b)*loss[i]
        if 64*k*end*b*cost > 4*k*end*left + b*m*(loss[-1]-loss[i+1]):
            stats['rejected'] += 1
            continue
        core = set().union(*levels[:i])
        shell = set(levels[i])
        tail = set().union(*levels[i+1:])
        assert not (core & shell or shell & tail or core & tail)
        first, second = {}, {}
        def potential():
            return fsum(2.0**((top*unit-total[x])/unit) for x in block)

        old = potential()
        for v, c in block.items():
            if v in core:
                new = first[v] = c*a//b
            elif v in shell:
                new = 0
            elif v in tail:
                new = second[v] = c + c*m//(4*k*end)
            else:
                new = second[v] = c
            if v not in shell:
                assert new >= c
            total[v] += new-c
            assert total[v] > 0
        assert potential() <= old*(1+1e-13)
        for child in (first, second):
            assert child and sum(c**k for c in child.values()) <= cap
        stats['cuts'] += 1
        stats['demoted'] += len(shell)
        stats['tail_needed'] += int(16*b*cost > left)
        stats['promoted'] += len(core)+len(tail)
        return first, second
    raise AssertionError('no cut')


def credits():
    rng = Random(53)
    n, p, k = 128, 9, 2
    unit = 1 << (10*p)
    width = 1 << ((p+k-1)//k)
    copies = 4*p*width
    total = [copies*unit//width]*n
    items = [{x: unit//width for x in range(n)} for _ in range(copies)]
    counts = Counter()
    # Give the two ends disjoint prefixes. One has at most half the budget.
    # These are abstract nested neighborhoods, not actual distance searches.
    while items:
        block = items.pop(rng.randrange(len(items)))
        order = list(block)
        rng.shuffle(order)
        mid = len(order)//2
        if mid == 0:
            continue
        side = min((order[:mid], order[mid:]), key=lambda a: sum(block[v]**k for v in a))
        levels = [{side[0]}]
        idx = 1
        while idx < len(side):
            size = rng.choice([1, 1, 2, 3])
            levels.append(set(side[idx:idx+size]))
            idx += size
        levels.append(set())
        first, second = split(block, levels, k, unit, total, counts)
        items.extend(x for x in (first, second) if len(x) > 1)
    assert min(total) > p*unit and counts['demoted'] > 0
    print('online nested sets', n, copies, 'minimum total floor', min(total)//unit,
          *sorted(counts.items()))
    # A separate local test with unequal prior credits, requiring the outer term.
    b = {x: unit//4 for x in range(4)}
    special = Counter()
    split(b, [{0}, {1}, {2}], k, unit, [i*unit for i in (50, 40, 20, 30)], special)
    assert special['tail_needed'] == 1 and special['demoted'] == 1
    print('unequal weights, shell paid by outer neighbors', *sorted(special.items()))


def tree_cover(par, width):
    n = len(par)
    depth = [0]
    for x in range(1, n):
        depth.append(1+depth[par[x]])

    def lca(x, y):
        while x != y:
            if depth[x] >= depth[y]:
                x = par[x]
            else:
                y = par[y]
        return x

    def path(x, y):
        z = lca(x, y)
        front, back = [], []
        while x != z:
            front.append(x)
            x = par[x]
        while y != z:
            back.append(y)
            y = par[y]
        return front+[z]+back[::-1]

    labels = set()
    loads = Counter()
    def solve(inside, boundary, level):
        assert len(boundary) <= 2
        limit = len(inside)//width
        sizes = {x: 1 for x in inside}
        marks = set(boundary)
        for x in sorted(inside, key=depth.__getitem__, reverse=True):
            if sizes[x] > limit:
                marks.add(x)
            elif par[x] in inside:
                sizes[par[x]] += sizes[x]
        # Branches in the minimal tree of the marks. A global-root LCA
        # could be outside this piece, so test the actual connecting paths.
        degree = {x: set() for x in inside}
        for x, y in combinations(marks, 2):
            line = path(x, y)
            for u, v in zip(line, line[1:]):
                if u in inside:
                    degree[u].add(v)
                if v in inside:
                    degree[v].add(u)
        marks.update(x for x in inside if len(degree[x]) >= 3)
        assert len(marks) <= 2*(width+2)
        for x, y in combinations(marks, 2):
            line = path(x, y)
            assert set(line[1:-1]) <= inside
            labels.add((x, y))
            labels.add((y, x))
            loads.update(max(u, v) for u, v in zip(line, line[1:]))
        pending = inside - marks
        graph = {x: set() for x in inside | boundary}
        for v in graph:
            if par[v] in graph:
                graph[v].add(par[v])
                graph[par[v]].add(v)
        while pending:
            piece = {pending.pop()}
            todo = list(piece)
            adj = set()
            for x in todo:
                for y in graph[x]:
                    if y in marks:
                        adj.add(y)
                    elif y in pending:
                        pending.remove(y)
                        piece.add(y)
                        todo.append(y)
            assert len(piece) <= limit
            solve(piece, adj, level+1)
    solve(set(range(n)), set(), 0)
    height = 1
    while width**height <= n:
        height += 1
    assert max(loads.values()) <= height*(2*(width+2))**2
    pairs, peak = 0, 0
    for x, y in combinations(range(n), 2):
        line = path(x, y)
        dp = [0]
        for j in range(1, len(line)):
            dp.append(min([n]+[dp[i]+1 for i in range(j) if (line[i], line[j]) in labels]))
        assert dp[-1] <= 2*height
        peak = max(peak, dp[-1])
        pairs += 1
    return pairs, peak, max(loads.values())


if __name__ == '__main__':
    credits()
    rng = Random(39)
    trees = [[-1]+[i-1 for i in range(1, 64)], [-1]+[0]*63,
             [-1]+[(i-1)//2 for i in range(1, 64)]]
    trees.extend([-1]+[rng.randrange(i) for i in range(1, 64)] for _ in range(8))
    for width in (2, 4, 8):
        rows = [tree_cover(t, width) for t in trees]
        print('tree fanout', width, 'pairs', sum(x for x, _, _ in rows),
              'peak hops', max(y for _, y, _ in rows), 'peak load', max(z for _, _, z in rows))
