"""Check orthogonality, parity switches, random restrictions, and decoding."""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random

from curve_row_weight import rows, pack
from curve_slot_span import additive, contrasts, private, root_slots, slot_view
from test_curve_row_weight import verify
from test_curve_slot_probes import rank


def exhaustive():
    n = 4
    total = n**(2*n)
    pairs = list(combinations(range(2*n), 2))
    grams = Counter()
    by_view = defaultdict(Counter)
    switch = {}
    outcomes = Counter()
    single = Counter()
    for labels in product(range(n), repeat=2*n):
        g = contrasts(labels)
        # Either coarse bucket loses two slots, leaving the other with six.
        # Check orthogonality separately below when several blocks coexist.
        for a in g:
            for b in g:
                grams[a, b] += g[a]*g[b]
            for k in range(2*n):
                if k not in a and (k+1) % (2*n) not in a:
                    by_view[a, k][slot_view(labels,k),slot_view(labels,(k+1)%(2*n))] += g[a]
        # A nonlinear single-slot rule, followed by a global XOR.
        def code(i):
            y, bucket = slot_view(labels,i)
            return (i*y+len(bucket)*(1+sum(bucket))) & 1
        bits = [code(i) for i in range(2*n)]
        true = sum(labels[i] == labels[j] for i,j in combinations(range(4),2)) % 2
        wrong = (sum(bits) ^ true) & 1
        active = 0
        for (s,t), sign in g.items():
            key = s,t,labels[s]
            delta = bits[s] ^ bits[t] ^ int(t < 4)
            if key not in switch:
                switch[key] = {}
            old = switch[key].setdefault(sign, delta)
            assert old == delta
            single[key,sign,wrong] += 1
            active += 1
        outcomes[active,wrong] += 1
    mass = total//128
    assert all(grams[a,b] == mass*(a == b) for a in pairs for b in pairs)
    assert all(not any(c.values()) for c in by_view.values())
    flipped = 0
    for key, vals in switch.items():
        if vals[-1] != vals[1]:
            flipped += 1
            assert sum(single[key,b,0] for b in [-1,1]) == sum(
                       single[key,b,1] for b in [-1,1])
    assert 0 < flipped < len(switch)
    print('terminal arrays, local views, toggled error coefficients',
          total, len(by_view), flipped)


def blocks():
    # Freeze four two-slot buckets and exhaust their fair bits. A feature
    # may depend nonlinearly on any specified set of observed slots.
    pairs = [(0, 2), (1, 4), (3, 7), (5, 6)]
    signals = []
    for signs in product((0,1), repeat=4):
        labels = [0]*8
        for j,(s,t) in enumerate(pairs):
            labels[s] = 2*j
            labels[t] = 2*j+signs[j]
        g = contrasts(labels)
        signals.append(([g[p] for p in pairs], labels))
    for a,b in product(range(4), repeat=2):
        assert sum(g[a]*g[b] for g,_ in signals) == 16*(a == b)
    for mask in range(256):
        vals = [sum((1+sum(slot_view(labels,i)[1]))*(i+1) for i in range(8)
                    if (mask >> i) & 1)**3 % 17 for _,labels in signals]
        coeff = [sum(v*g[a] for v,(g,_) in zip(vals,signals)) for a in range(4)]
        for c,(s,t) in zip(coeff,pairs):
            if not ((mask >> s) & 1 or (mask >> t) & 1):
                assert c == 0
        assert sum(c*c for c in coeff) <= 16*sum(v*v for v in vals)
    print('joint nonlinear slot masks', 256)


def restrictions():
    rng = Random(8128)
    for n,d in [(32,2),(256,3),(1024,4),(4096,5)]:
        g = [[rng.randrange(n) for _ in range(2*n)] for _ in range(d)]
        bits, real = additive(g)
        assert bits == rows(g)
        prefix = g[:-1]
        ours = private(prefix)
        assert len(set(p for line in ours for p in line)) == sum(map(len,ours))
        views = [set() for _ in g[-1]]
        for x in range(n):
            odd, sides = root_slots(prefix, x)
            for s in odd:
                views[s].add(x)
            if sides:
                assert real[x] == sum(g[-1][s] == g[-1][t] for s,t in combinations(odd,2))
                assert all((s in sides[0]) != (t in sides[0]) for s,t in ours[x])
            for s,t in ours[x]:
                assert x in views[s] and x in views[t]
        selected = 0
        for _ in range(20):
            w = {i for i in range(2*n) if not rng.getrandbits(d)}
            hits = [x for x in range(n) if any(s in w and t in w for s,t in ours[x])]
            assert len(hits) <= sum(len(views[s]) for s in w)
            if n <= 256:
                assert rank([1<<x for x in hits]) == len(hits)
            selected += len(hits)
        print('n,d,private pairs,roots sampled 20 times', n, d, sum(map(len,ours)), selected)


def integrate():
    n,d = 1024,4
    rng = Random(808)
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*80)]
    stats = {}
    cycles = pack(n,pairs,rng,lambda g: additive(g)[0],d,stats=stats)
    used = verify(pairs,cycles)
    assert used and len(used) == stats['accepted']*2*d
    print('queries, accepted, covered', stats['queries'], stats['accepted'], len(used))


if __name__ == '__main__':
    exhaustive()
    blocks()
    restrictions()
    integrate()
