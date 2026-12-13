"""Recover pairs of original routes from one Hamming residue bit per root."""
from curve_prefix_pack import expand


def depth(n):
    d = 0
    while (d+1)*(4**(d+1))*4096 <= n:
        d += 1
    return d


def rows(graph):
    """Slow exact baseline. Store only the odd terminal labels."""
    n = len(graph[0])//2
    cur = [{x} for x in range(n)]
    for layer in graph[::-1]:
        cur = [cur[layer[2*x]] ^ cur[layer[2*x+1]] for x in range(n)]
    return [(len(row)//2) & 1 for row in cur]


def duplicates(graph):
    """Union-only version. Discard a set as soon as a duplicate has appeared."""
    n = len(graph[0])//2
    cur = [{x} for x in range(n)]
    for layer in graph[::-1]:
        after = []
        for x in range(n):
            a, b = cur[layer[2*x]], cur[layer[2*x+1]]
            if a is None or b is None or not a.isdisjoint(b):
                after.append(None)
            else:
                after.append(a | b)
        cur = after
    return [int(row is None) for row in cur]


def terminal_pairs(graph):
    """Compute the residue by applying the prefix rows to a sparse quadratic."""
    n = len(graph[0])//2
    slots = [[] for _ in range(n)]
    for i, y in enumerate(graph[-1]):
        slots[y].append(i//2)
    terms = [(u, v) for ids in slots for j, u in enumerate(ids) for v in ids[:j]]
    answer = []
    for x in range(n):
        support = {x}
        for layer in graph[:-1]:
            nxt = set()
            for u in support:
                for v in layer[2*u:2*u+2]:
                    nxt.symmetric_difference_update([v])
            support = nxt
        answer.append(sum(u in support and v in support for u, v in terms) % 2)
    return answer


def measure(graph, oracle, rng, width):
    n = len(graph[0])//2
    masks, signatures = [], []
    base = oracle(graph)
    for j in range(1, len(graph)):
        keep = [rng.getrandbits(width) for _ in range(2*n)]
        data = [0]*n
        for bit in range(width):
            g = graph.copy()
            g[j] = [y if (key >> bit) & 1 else rng.randrange(n)
                    for key, y in zip(keep, graph[j])]
            for x, flag in enumerate(oracle(g)):
                data[x] |= flag << bit
        masks.append(keep)
        signatures.append(data)
    return base, masks, signatures


def decode(graph, measures, stats, limit=16):
    n = len(graph[0])//2
    d = len(graph)
    base, masks, signatures = measures
    stats.update(active=sum(base), overflows=0, visits=0)
    for x, live in enumerate(base):
        if not live or graph[0][2*x] == graph[0][2*x+1]:
            continue
        cursors = [((2*x,), (2*x+1,))]
        cost = 0
        for j in range(1, d):
            target = signatures[j-1][x]
            keep = masks[j-1]
            cur = []
            cost += len(cursors)
            if cost > limit*d:
                stats['overflows'] += 1
                break
            for a, b in cursors:
                u = graph[j-1][a[-1]]
                v = graph[j-1][b[-1]]
                for l in (2*u, 2*u+1):
                    for r in (2*v, 2*v+1):
                        if keep[l] & keep[r] != target:
                            continue
                        if (graph[j][l] == graph[j][r]) != (j == d-1):
                            continue
                        cur.append((a+(l,), b+(r,)))
            cursors = cur
        else:
            if cursors:
                yield x, cursors[0]
        stats['visits'] += cost


def pack(n, pairs, rng, oracle=rows, d=None, width=6, stats=None, observe=None):
    if stats is None:
        stats = {}
    if d is None:
        d = depth(n)
    if d < 2:
        return [[(i, 1)] for i, (x, y) in enumerate(pairs) if x == y]
    buckets = [[] for _ in range(n)]
    for i, (x, y) in enumerate(pairs):
        buckets[x].append(i)
    if min(map(len, buckets)) < 2*d:
        stats['short'] = True
        return []
    ids = [[e for bucket in buckets for e in bucket[2*j:2*j+2]] for j in range(d)]
    graph = [[pairs[e][1] for e in layer] for layer in ids]
    answers = measure(graph, oracle, rng, width)
    stats.update(queries=1+(d-1)*width, recovered=0, accepted=0)
    used = set()
    cycles = []
    parent = [None]*n
    for root, (a, b) in decode(graph, answers, stats):
        path = [ids[i][l] for i, l in enumerate(a)] + [ids[i][r] for i, r in enumerate(b)]
        stats['recovered'] += 1
        if observe is not None:
            observe(root, a, b, path)
        if used.isdisjoint(path):
            used.update(path)
            cycles.extend(expand(pairs, parent, [(e, 1) for e in path]))
            stats['accepted'] += 1
    return cycles
