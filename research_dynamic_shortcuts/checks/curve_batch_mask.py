"""Replay closing and lending connected pieces of a single batch on unit 3D subgraphs."""
from collections import Counter, defaultdict, deque
from itertools import product
from random import Random


def edge(x, y):
    assert sum(abs(i-j) for i, j in zip(x, y)) == 1
    return tuple(sorted((x, y)))


def adjacency(edges):
    g = defaultdict(list)
    for x, y in sorted(edges):
        g[x].append(y)
        g[y].append(x)
    return g


def distances(g, root, limit):
    q = deque([root])
    d = {root: 0}
    while q:
        x = q.popleft()
        if d[x] < limit:
            for y in g[x]:
                if y not in d:
                    d[y] = d[x]+1
                    q.append(y)
    return d


def pieces(edges, radius):
    # Use a spanning forest. Assign every extra edge as a leaf at one end.
    g = adjacency(edges)
    seen, covered = set(), set()
    pieces_out = []
    for start in sorted(g):
        if start in seen:
            continue
        order = [start]
        seen.add(start)
        children = defaultdict(list)
        for x in order:
            for y in g[x]:
                e = edge(x, y)
                if e in covered:
                    continue
                covered.add(e)
                fresh = y not in seen
                children[x].append((y if fresh else None, e))
                if fresh:
                    order.append(y)
                    seen.add(y)
        loose = {}
        for x in reversed(order):
            bag = set()
            for child, e in children[x]:
                branch = loose.pop(child) if child is not None else set()
                branch.add(e)
                if 4*len(branch) >= radius:
                    pieces_out.append((x, branch))
                    continue
                bag.update(branch)
                if 4*len(bag) >= radius:
                    pieces_out.append((x, bag))
                    bag = set()
            loose[x] = bag
        if loose[start]:
            pieces_out.append((start, loose[start]))
    assert set().union(*(b for _, b in pieces_out)) == edges
    assert sum(len(b) for _, b in pieces_out) == len(edges)
    for root, b in pieces_out:
        assert 0 < len(b) <= radius
        sub = adjacency(b)
        assert set(distances(sub, root, radius)) == set(sub)
    return pieces_out


def comb(levels, seed):
    rng = Random(seed)
    r, alpha = 8, 2
    t = 32*alpha**2*r
    arm = t+10
    bridge = edge((0, 0, 0), (0, 0, 1))
    original, requests, blocks = {bridge}, [], []
    for j in range(levels):
        request, group = {bridge}, set()
        size = 2**(levels-j)
        for z in (0, 1):
            request.update(edge((0, y, z), (0, y+1, z)) for y in range(j))
            request.update(edge((x, j, z), (x+1, j, z)) for x in range(arm))
            group.update((arm+i, j, z) for i in range(size//2))
            original.update(edge((arm+i, j, z), (arm+i+1, j, z))
                            for i in range(size//2-1))
        requests.append(request)
        original.update(request)
        blocks.append(group)
    protected = set(bridge)
    active = set.union(protected, *blocks)
    # First request is separate. Each subsequent name can peel off the
    # smaller suffix including the central witness before committing its tree.
    base = set(original)
    permanent = set()
    closed = set()
    loans = set()
    stats = Counter()
    use = Counter()
    g0 = adjacency(original)
    infinity = 10**7
    saved = {x: distances(g0, x, r) for x in sorted(active)}
    for j, tree in enumerate(requests):
        now = set.union(protected, *blocks[j:])
        later = set.union(protected, *blocks[j+1:])
        if j:
            assert 2*len(later) <= len(now)
            assert bridge in loans
        assert loans <= closed <= base
        work = base - (closed - loans)
        if j:
            left, right = bridge
            naive = adjacency(base-closed)
            assert right not in distances(naive, left, t)
            assert distances(adjacency(work), left, t)[right] == 1
            stats['saved_bridge_pairs'] += 1
        assert tree <= work
        gu, gw = adjacency(base), adjacency(work)
        for x in sorted(now):
            du, dw = distances(gu, x, t), distances(gw, x, t)
            for y in now & du.keys():
                assert du[y] == dw[y]
                stats['near_ordered_pairs'] += int(x != y)
            if x in blocks[j]:
                assert later.isdisjoint(du)
        old = loans
        use.update(tree)
        stats['restored_edges'] += len(old)
        batch = pieces(old | tree, r)
        gu = adjacency(base)
        loans = set()
        # All choices use the same pre-deletion graph.
        closed |= tree
        for q, part in batch:
            stats['groups'] += 1
            d = distances(gu, q, 2*alpha*r)
            hit = sorted(active & d.keys())
            forced = [x for x in hit if d[x] <= 2*r]
            if not forced and (not hit or rng.randrange(2)):
                base -= part
                closed -= part
                permanent.update(part)
                stats['permanent'] += len(part)
                continue
            center = rng.choice(hit)
            stats['grey_hits'] += int(d[center] > 2*r)
            if center in later:
                if part & old:
                    assert 2*len(later) <= len(now)
                    stats['passed_again'] += 1
                loans.update(part)
        assert bridge in loans
        assert closed.isdisjoint(permanent)
        gn = adjacency(base)
        for x in active:
            assert saved[x] == distances(gn, x, r)
    assert use[bridge] == levels == max(use.values())
    assert max(use.values()) <= 1+len(active).bit_length()
    assert stats['passed_again'] and stats['permanent'] and stats['grey_hits']
    print('comb levels', levels, 'peak', use[bridge], *sorted(stats.items()))


if __name__ == '__main__':
    for height in (3, 5, 7):
        comb(height, 100+height)
    rng = Random(0)
    cubes = set(product(range(5), repeat=3))
    grid = [edge(x, y) for x in sorted(cubes) for y in sorted(cubes)
            if x < y and sum(abs(i-j) for i, j in zip(x, y)) == 1]
    for i in range(80):
        sub = set(rng.sample(grid, rng.randrange(len(grid)+1)))
        parts = pieces(sub, rng.choice([4, 8, 12, 16, 24]))
    print('80 cyclic or disconnected 3D grid subgraphs, connected piece checks passed')
