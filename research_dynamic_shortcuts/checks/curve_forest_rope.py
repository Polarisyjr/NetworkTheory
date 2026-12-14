"""Persistent interval paths on a changing Euler tour. Full scans only for checks/handles."""
from collections import Counter, defaultdict
from random import Random

stats = Counter()
weights, ends = {}, {}


def height(t):
    return t.h if t else 0


def size(t):
    return t.n if t else 0


class Node:
    def __init__(self, l=None, r=None, token=None, outer=False):
        self.l, self.r, self.outer = l, r, outer
        self.token = token
        stats['tour_nodes' if outer else 'path_nodes'] += 1
        if token:
            e, self.x, self.y = token
            self.h, self.n = 1, 1
            self.length = weights[e]
            if outer:
                self.path = Node(token=token) if e else None
            return
        assert l.y == r.x and l.outer == r.outer == outer
        self.x, self.y = l.x, r.y
        self.h, self.n = 1+max(l.h, r.h), l.n+r.n
        self.length = l.length+r.length
        if outer:
            self.path = reduce_pair(l.path, r.path)


def make(l, r):
    if not l or not r:
        return l or r
    return Node(l, r, outer=l.outer)


def balance(a, b):
    if a.h > b.h+1:
        if a.l.h >= a.r.h:
            return make(a.l, make(a.r, b))
        return make(make(a.l, a.r.l), make(a.r.r, b))
    if b.h > a.h+1:
        if b.r.h >= b.l.h:
            return make(make(a, b.l), b.r)
        return make(make(a, b.l.l), make(b.l.r, b.r))
    return make(a, b)


def join(a, b):
    if not a or not b:
        return a or b
    if a.h > b.h+1:
        return balance(a.l, join(a.r, b))
    if b.h > a.h+1:
        return balance(join(a, b.l), b.r)
    return make(a, b)


def split(t, k):
    assert 0 <= k <= size(t)
    if k == 0:
        return None, t
    if k == t.n:
        return t, None
    if k <= t.l.n:
        a, b = split(t.l, k)
        return a, join(b, t.r)
    a, b = split(t.r, k-t.l.n)
    return join(t.l, a), b


def vertex(t, k):
    if k == 0:
        return t.x
    if k == t.n:
        return t.y
    return vertex(t.l, k) if k <= t.l.n else vertex(t.r, k-t.l.n)


def reduce_pair(a, b):
    if not a or not b:
        return a or b
    lo, hi = 0, min(a.n, b.n)+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if vertex(a, a.n-mid) == vertex(b, mid):
            lo = mid
        else:
            hi = mid
    stats['trimmed_pairs'] += lo
    return join(split(a, a.n-lo)[0], split(b, lo)[1])


def tokens(t):
    if not t:
        return []
    return [t.token] if t.token else tokens(t.l)+tokens(t.r)


def nodes(t):
    if t:
        yield t
        yield from nodes(t.l)
        yield from nodes(t.r)


def rotate(t, pos):
    a, b = split(t, pos)
    return join(b, a)


def link(a, b, u, v, e):
    a = rotate(a, tokens(a).index((0, u, u)))
    b = rotate(b, tokens(b).index((0, v, v)))
    ab = Node(token=(e, u, v), outer=True)
    ba = Node(token=(e, v, u), outer=True)
    return join(join(a, ab), join(b, ba))


def cut(t, e):
    i, j = [i for i, a in enumerate(tokens(t)) if a[0] == e]
    a, b = split(t, i)
    _, b = split(b, 1)
    mid, b = split(b, j-i-1)
    _, b = split(b, 1)
    return mid, join(b, a)


def intervals(t, l, r):
    if l == 0 and r == t.n:
        return [t]
    if l >= r:
        return []
    n = t.l.n
    a = intervals(t.l, l, min(r, n)) if l < n else []
    b = intervals(t.r, max(l-n, 0), r-n) if r > n else []
    return a+b


def route(t, u, v, pos):
    i, j = pos[u], pos[v]
    parts = intervals(t, i, j) if i < j else intervals(t, i, t.n)+intervals(t, 0, j)
    runs = []
    for a in parts:
        b = a.path
        if not b:
            continue
        start = 0
        while runs and start < b.n:
            prev, l, r = runs[-1]
            lo, hi = 0, min(r-l, b.n-start)+1
            while lo+1 < hi:
                k = (lo+hi)//2
                if vertex(prev, r-k) == vertex(b, start+k):
                    lo = k
                else:
                    hi = k
            if not lo:
                break
            runs.pop()
            if r-lo > l:
                runs.append((prev, l, r-lo))
            start += lo
        if start < b.n:
            runs.append((b, start, b.n))
    answer = [q for a, l, r in runs for q in intervals(a, l, r)]
    before = sum(size(a.path) for a in parts)
    stats['proper_trims'] += sum(a.n for a in answer) < before
    stats['max_tokens'] = max(stats['max_tokens'], len(answer))
    return answer


def verify(forest, live, rng):
    refs = set()
    use = Counter()
    for t in forest:
        assert not t.path
        for a in nodes(t):
            assert abs(height(a.l)-height(a.r)) <= 1
            seq = tokens(a.path)
            assert len(seq) == len(set(x for _, x, _ in seq))
            assert all(e in live and set(ends[e]) == {x, y} for e, x, y in seq)
            if seq:
                assert a.x == seq[0][1] and a.y == seq[-1][2]
                assert a.y not in {x for _, x, _ in seq}
            else:
                assert a.x == a.y
            for b in nodes(a.path):
                assert abs(height(b.l)-height(b.r)) <= 1
                if b not in refs:
                    use.update(e for e, _, _ in tokens(b))
                    refs.add(b)
    assert set(use) == live
    stats['peak_use'] = max(stats['peak_use'], max(use.values(), default=0))
    for t in forest:
        pos = {x: i for i, (e, x, _) in enumerate(tokens(t)) if not e}
        if len(pos) < 2:
            continue
        g = defaultdict(list)
        for e, x, y in tokens(t):
            if e:
                g[x].append((e, y))
        for _ in range(15):
            x, y = rng.sample(sorted(pos), 2)
            prev, stack = {x: None}, [x]
            while stack:
                u = stack.pop()
                for e, v in g[u]:
                    if v not in prev:
                        prev[v] = e, u, v
                        stack.append(v)
            ans = route(t, x, y, pos)
            z, path = y, []
            while z != x:
                path.append(prev[z])
                z = prev[z][1]
            assert [q for a in ans for q in tokens(a)] == path[::-1]
            assert sum(a.length for a in ans) == sum(weights[e] for e, _, _ in path)
            assert set(ans) <= refs
            stats['pairs'] += 1
    stats['snapshots'] += 1
    return refs


def run(seed, n):
    rng = Random(seed)
    weights.clear()
    weights[0] = 0
    forest = [Node(token=(0, x, x), outer=True) for x in range(n)]
    live, refs = set(), set()
    for step in range(4*n):
        old = refs
        if len(forest) == 1 or (len(forest) < 5 and rng.random() < .37):
            e = rng.choice(sorted(live))
            root = next(t for t in forest if any(a == e for a, _, _ in tokens(t)))
            forest.remove(root)
            forest.extend(cut(root, e))
            live.remove(e)
            stats['cuts'] += 1
        else:
            a, b = rng.sample(forest, 2)
            forest.remove(a)
            forest.remove(b)
            x, y = [rng.choice([u for e, u, _ in tokens(t) if not e]) for t in (a, b)]
            e = step+1
            weights[e], ends[e] = rng.choice([1, 2, 5, 10**8]), (x, y)
            forest.append(link(a, b, x, y, e))
            live.add(e)
            stats['links'] += 1
        refs = verify(forest, live, rng)
        stats['stable_ids'] += len(refs & old)
        stats['peak_id_edits'] = max(stats['peak_id_edits'], len(refs ^ old))


if __name__ == '__main__':
    for s in range(6):
        run(s, 40)
    assert stats['proper_trims'] and stats['stable_ids']
    print('two AVL levels; direct tree path comparison; weights 1..10^8')
    for k in sorted(stats):
        print(k, stats[k])
