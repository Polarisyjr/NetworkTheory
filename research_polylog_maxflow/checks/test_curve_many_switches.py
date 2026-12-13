"""Independent forward search, exact overlap counts and rounded bit budgets."""
from collections import defaultdict
from random import Random

from curve_many_switches import layout, pack, plan


def separate(b, h, bits, pairs, version):
    _, ends, cuts = layout(b, h, bits)
    tests = defaultdict(list)
    for i in range(1, h+1):
        for r in range(1 << i, len(ends), 1 << i):
            # Transitive closure of the equalities along this level.
            tests[ends[r]].append((0, (1 << cuts[i])-1))
    adj = []
    base = 0
    for s in bits:
        a = defaultdict(list)
        start = base + (version % (1 << s)) * (2 << b)
        for j in range(start, start+(2 << b)):
            a[pairs[j][0]].append(j)
        base += 2 << (b+s)
        version >>= s
        adj.append(a)

    def search(x, y, ids):
        j = len(ids)
        if j == len(bits):
            yield ids
            return
        if (j, y) in dead:
            return
        found = False
        for eid in adj[j][y]:
            z = pairs[eid][1]
            if (x ^ z) & masks[j+1]:
                continue
            for path in search(x, z, ids+(eid,)):
                found = True
                yield path
        if not found:
            dead.add((j, y))

    masks = [max((m for _, m in tests[j]), default=0) for j in range(len(bits)+1)]
    for x in range(1 << b):
        dead = set()
        yield from search(x, x, ())


def examples():
    rng = Random(4917)
    h = 3
    total = versions = selected = singles = 0
    for b, v in [(6,0), (7,1), (6,2), (8,3), (9,3)]:
        w, k, _ = plan(b, h, v)
        for style in range(3):
            bits = [0]*k
            if style == 0:
                bits[w-1:w-1+v] = [1]*v
            elif style == 1:
                for j in rng.sample(range(k), v):
                    bits[j] = 1
            else:
                bits[-1] = min(w-1, v)
                bits[0] = v-bits[-1]
            n = 1 << b
            pairs = []
            for s in bits:
                layer = [(rng.randrange(n), rng.randrange(n)) for _ in range(2*n)]
                pairs.extend(layer)
                for option in range(1, 1 << s):
                    if style == 2:
                        pairs.extend(layer)
                    elif style == 1:
                        pairs.extend((x, rng.randrange(n)) for x, _ in layer)
                    else:
                        pairs.extend((rng.randrange(n), rng.randrange(n)) for _ in layer)
            stats = {}
            actual = defaultdict(list)
            result = pack(b, h, bits, pairs, stats, lambda t, p: actual[t].append(p))
            for t, cycles in enumerate(result):
                assert sorted(actual[t]) == sorted(separate(b, h, bits, pairs, t))
                used = set()
                for cycle in cycles:
                    labels = set()
                    for j, (eid, sign) in enumerate(cycle):
                        x, y = pairs[eid]
                        assert eid not in used and sign == 1 and x not in labels
                        assert pairs[cycle[j-1][0]][1] == x
                        labels.add(x)
                        used.add(eid)
                greedy = set()
                for path in actual[t]:
                    if greedy.isdisjoint(path):
                        greedy.update(path)
                assert greedy == used
                total += len(actual[t])
                versions += 1
                selected += len(used)//k
                singles += len(cycles)
            if b == 6 and v == 2:
                chosen = defaultdict(list)
                check = {}
                extra = pack(b, h, bits, pairs, check, limit=1,
                             witness=lambda t, p: chosen[t].append(p))
                assert check['fallback']
                for t, cycles in enumerate(extra):
                    used = set()
                    for path in chosen[t]:
                        assert path in actual[t] and used.isdisjoint(path)
                        used.update(path)
                    assert all(not used.isdisjoint(path) for path in actual[t])
                    assert sorted(used) == sorted(i for c in cycles for i, _ in c)
            if b >= 8 and style == 0:
                print('b,v,k', b, v, k, 'levels', stats['levels'],
                      'accepted', [sum(map(len, c))//k for c in result])
    print('versions candidates trails cycles', versions, total, selected, singles)


def overlaps():
    count = wrap = 0
    h = 3
    for b, v in [(6,2), (8,3), (12,3), (11,4)]:
        w, k, _ = plan(b, h, v)
        e = (h+1)*w-b-v
        for bits in [[1]*v+[0]*(k-v), [0]*(w-1)+[1]*v+[0]*(k-v-w+1),
                     [v-1]+[0]*(k-2)+[1]]:
            p = max(bits)
            pos, ends, cuts = layout(b, h, bits)
            for i in range(1, h+1):
                for j in range(0, 1 << h, 1 << i):
                    d = pos[ends[j+(1 << i)]]-pos[ends[j]]
                    logwidth = d-sum((cuts[t]-cuts[t-1]) << (i-t) for t in range(1,i+1))
                    assert logwidth <= w+p
                    if i == h:
                        assert logwidth == v
            for start in range(k):
                length = 0
                touched = {start}
                for l in range(1, k):
                    length += 1+bits[(start+l-1)%k]
                    touched.add((start+l)%k)
                    exact = bound = -l
                    for i in range(1, h):
                        delta = cuts[i]-cuts[i-1]
                        r = len(touched.intersection(ends[:-1:1 << i]))
                        exact += delta*max(0, r-1)
                        bound += delta*((length+p)//(w << i))
                    assert exact <= bound <= p+e
                    count += 1
                    wrap += int(length+p >= w << h)
    print('circular runs, including rounding across root', count, wrap)


def parameters():
    count = 0
    for b in [1 << r for r in range(12, 26)]:
        h = b.bit_length()-1+(b.bit_length()-1).bit_length()-1-8
        for v in [0, b//(2*h), (b+h-1)//h]:
            w, k, cuts = plan(b, h, v)
            assert (h+1)*(w-1) < b+v <= (h+1)*w
            assert b-cuts[-2] >= w-2*h >= 6*k.bit_length()
            assert 2*(k+v) <= b*b
            if v == (b+h-1)//h:
                assert v == w
            count += 1
    print('large parameter choices', count)


if __name__ == '__main__':
    parameters()
    overlaps()
    examples()
