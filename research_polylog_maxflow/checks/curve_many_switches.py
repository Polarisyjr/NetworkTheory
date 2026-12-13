"""Compile layered cycle packings jointly for all layer choices."""
from bisect import bisect_right
from collections import defaultdict
from itertools import accumulate, islice

from curve_block_stream import directed, extend, flatten, join


def plan(b, h, v):
    # b label bits, 2**h blocks, v option bits in total.
    assert h >= 3 and 0 <= v <= (b+h-1)//h
    w = (b+v+h)//(h+1)
    e = (h+1)*w-b-v
    cuts = [i*w for i in range(h)]
    cuts[-1] += e
    assert cuts[-1] <= b and v <= w
    return w, (w << h)-v, cuts+[b]


def layout(b, h, bits):
    w, k, cuts = plan(b, h, sum(bits))
    assert len(bits) == k and min(bits) >= 0 and max(bits) < w
    pos = list(accumulate((1+s for s in bits), initial=0))
    ends = [bisect_right(pos, i*w)-1 for i in range((1 << h)+1)]
    assert ends[-1] == k
    return pos, ends, cuts


class Overflow(Exception):
    pass


def table(rows, limit):
    if limit is None:
        return list(rows)
    out = list(islice(rows, limit+1))
    if len(out) > limit:
        raise Overflow
    return out


def compile_paths(b, h, bits, pairs, stats, limit=None):
    """Input IDs in layer, option, slot order. No loop over global versions."""
    pos, ends, cuts = layout(b, h, bits)
    n = 1 << b
    offsets = list(accumulate((2*n << s for s in bits), initial=0))
    assert offsets[-1] == len(pairs)
    stats.update(ends=ends, partial=0, levels=[], versions=defaultdict(int))
    tags = []
    tables = []
    for lo, hi in zip(ends, ends[1:]):
        rows = [(x, x, None) for x in range(n)]
        for j in range(lo, hi):
            adj = defaultdict(list)
            for eid in range(offsets[j], offsets[j+1]):
                x, y = pairs[eid]
                adj[x].append((y, eid))
                tags.append(((eid-offsets[j])//(2*n)) << (pos[j]-j))
            rows = table(extend(rows, adj, False), limit)
            stats['partial'] += len(rows)
        tables.append(rows)
    stats['levels'].append(sum(map(len, tables)))
    for c in cuts[1:]:
        tables = [table(join(x, y, c), limit) for x, y in zip(tables[::2], tables[1::2])]
        stats['levels'].append(sum(map(len, tables)))
    for x, y, tree in tables[0]:
        assert x == y
        path = tuple(flatten(tree))
        tag = sum(tags[i] for i in path)
        stats['versions'][tag] += 1
        yield tag, path


def fallback(b, h, bits, pairs, observe=None):
    """Recompute a Boolean relation with one witness per pair after each deletion."""
    pos, ends, cuts = layout(b, h, bits)
    offsets = list(accumulate((2 << (b+s) for s in bits), initial=0))

    def combine(left, right, c):
        rel = {}
        for x, y, tree in join(left, right, c):
            rel[x, y] = tree
        return [(x, y, tree) for (x, y), tree in rel.items()]

    result = []
    for version in range(1 << sum(bits)):
        used = set()
        cycles = []
        while True:
            blocks = []
            for lo, hi in zip(ends, ends[1:]):
                rows = [(x, x, None) for x in range(1 << b)]
                for j in range(lo, hi):
                    option = (version >> (pos[j]-j)) & ((1 << bits[j])-1)
                    start = offsets[j]+(option << (b+1))
                    edges = [(*pairs[i], i) for i in range(start, start+(2 << b))
                             if i not in used]
                    rows = combine(rows, edges, 0)
                blocks.append(rows)
            for c in cuts[1:]:
                blocks = [combine(x, y, c) for x, y in zip(blocks[::2], blocks[1::2])]
            if not blocks[0]:
                break
            path = tuple(flatten(blocks[0][0][2]))
            if observe is not None:
                observe(version, path)
            used.update(path)
            cycles.extend(directed(pairs, path))
        result.append(cycles)
    return result


def pack(b, h, bits, pairs, stats, observe=None, limit=None, witness=None):
    used = [set() for _ in range(1 << sum(bits))]
    cycles = [[] for _ in used]
    try:
        for tag, path in compile_paths(b, h, bits, pairs, stats, limit):
            if observe is not None:
                observe(tag, path)
            if used[tag].isdisjoint(path):
                used[tag].update(path)
                cycles[tag].extend(directed(pairs, path))
    except Overflow:
        stats['fallback'] = True
        return fallback(b, h, bits, pairs, witness)
    return cycles
