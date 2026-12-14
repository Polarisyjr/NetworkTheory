"""Exact push accounting on live Euler interval IDs, with repeated and empty projections."""
from collections import Counter
from random import Random

from curve_forest_rope import Node, cut, ends, link, nodes, route, tokens, weights


def test():
    rng = Random(825)
    n = 45
    weights[0] = 0
    roots = [Node(token=(0, x, x), outer=True) for x in range(n)]
    physical = {x: rng.randrange(9) for x in range(n)}
    image = {}
    pending, written, comparison = Counter(), Counter(), Counter()
    bill = Counter()
    threshold = 230
    live, ids = set(), set()

    def project(token):
        e, x, y = token
        if weights[e] == 0:
            return None, 0
        return image[e], (1 if physical[x] < physical[y] else -1)

    def push(t, value, force=False):
        if not t.length:
            return
        pending[t] += value
        if not force and t.length*abs(pending[t]) < threshold:
            return
        value = pending.pop(t)
        if not value:
            return
        bill['flush' if force else 'regular'] += 1
        if t.token:
            a, s = project(t.token)
            written[a] += s*value
        else:
            push(t.l, value)
            push(t.r, value)

    def retire(new):
        nonlocal ids
        # Height gives a parent-before-child order. Equal-height IDs are independent.
        for old in sorted(ids-new, key=lambda v: (-v.h, tuple(tokens(v)))):
            push(old, 0, True)
        ids = new
        assert set(pending) <= ids

    def check():
        actual = written.copy()
        for t, x in pending.items():
            assert t.length and t.length*abs(x) < threshold
            for token in tokens(t):
                a, s = project(token)
                if s:
                    actual[a] += s*x
        assert all(actual[a] == comparison[a] for a in set(comparison) | set(actual))
        bill['snapshots'] += 1

    for step in range(560):
        if len(roots) == 1 or (len(roots) <= 6 and rng.random() < .39):
            e = rng.choice(sorted(live))
            tree = next(t for t in roots if any(k == e for k, _, _ in tokens(t)))
            roots.remove(tree)
            roots.extend(cut(tree, e))
            live.remove(e)
        else:
            a, b = rng.sample(roots, 2)
            x, y = [rng.choice([u for k, u, _ in tokens(t) if not k]) for t in (a, b)]
            roots.remove(a)
            roots.remove(b)
            e = step+1
            ends[e] = (x, y)
            u, v = image[e] = tuple(sorted((physical[x], physical[y])))
            weights[e] = 0 if u == v else 1 + (5*u+v) % 13
            bill['empty_links'] += u == v
            roots.append(link(a, b, x, y, e))
            live.add(e)
        retire({b for root in roots for a in nodes(root) for b in nodes(a.path)})
        check()
        for _ in range(4):
            t = rng.choice([t for t in roots if t.n > 1])
            pos = {u: i for i, (e, u, _) in enumerate(tokens(t)) if not e}
            x, y = rng.sample(sorted(pos), 2)
            amount = rng.choice([-7, -3, 2, 6, 11])
            seen = set()
            for part in route(t, x, y, pos):
                assert part in ids
                push(part, amount)
                bill['mass'] += abs(amount)*part.length
                for token in tokens(part):
                    a, s = project(token)
                    if s:
                        bill['repeated'] += a in seen
                        comparison[a] += amount*s
                        seen.add(a)
        check()
    retire(set())
    check()
    assert not pending
    assert bill['regular'] and bill['flush'] and bill['empty_links'] and bill['repeated']
    assert bill['regular']*threshold <= bill['mass']*n
    print('integer pushes on persistent AVL paths with noninjective projection')
    for k in sorted(bill):
        print(k, bill[k])


if __name__ == '__main__':
    test()
