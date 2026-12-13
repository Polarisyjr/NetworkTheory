"""Recompute all triangular probes, chain links, and disjoint packings."""
from collections import Counter
from itertools import combinations, product
from random import Random

from curve_row_weight import pack, rows
from curve_slot_probes import bits, chains, evaluate, predict, probe, slot_order
from test_curve_row_weight import verify


def brute(labels, keys):
    n = len(labels)//2
    order = slot_order(n)
    pre, post = [0]*(2*n), [0]*(2*n)
    for a, b in combinations(order, 2):
        if labels[a] == labels[b]:
            pre[b] ^= keys[a]
            post[a] ^= keys[b]
    return pre, post


def exhaustive():
    total = splits = recovered = 0
    for labels in product(range(2), repeat=6):
        for keys in product(range(2), repeat=6):
            answers = probe(labels, keys)
            assert answers == brute(labels, keys)
            part = chains(keys, *answers)
            for i, j in combinations(range(6), 2):
                if part[i] == part[j]:
                    assert labels[i] == labels[j]
                    recovered += 1
                elif labels[i] == labels[j]:
                    splits += 1
            total += 1
    # A single mask bit has no nontrivial state for nonzero totals.
    assert recovered and splits
    print('two-label masks, linked pairs, lost pairs', total, recovered, splits)


def switches():
    # Two isolated cross pairs. Identical colors on corresponding ends are
    # sufficient and necessary for an invisible exchange for these slots.
    labels = list(range(12))
    labels[1], labels[3] = labels[0], labels[2]
    swapped = list(labels)
    swapped[1], swapped[3] = swapped[3], swapped[1]
    count = 0
    for a in product(range(4), repeat=4):
        keys = a+(0,)*8
        same = probe(labels, keys) == probe(swapped, keys)
        assert same == (a[0] == a[2] and a[1] == a[3])
        count += same
    # Root 0 reaches parents 0 and 1. Redefine matched pairs so only
    # the designated pair lies inside the four active slots.
    labels = list(range(12))
    labels[3], labels[7] = labels[0], labels[4]
    swapped = list(labels)
    swapped[3], swapped[7] = swapped[7], swapped[3]
    prefix = [list(range(6))*2]
    assert evaluate(prefix, labels)[0] == 1 and evaluate(prefix, swapped)[0] == 0
    keys = [1,3,2,0,1,1,1,0,2,1,0,1]
    assert probe(labels, keys) == probe(swapped, keys)
    print('invisible swaps, flipped root', count, 0)


def parity():
    # Any nonempty discrepancy graph. Check the parity error on both
    # possible offsets against the proof's isolated-pair lower bound.
    n = 4
    edges = list(combinations(range(5), 2))
    hist = Counter()
    for labels in product(range(n), repeat=5):
        hist[sum((labels[i] == labels[j]) << r
                 for r, (i, j) in enumerate(edges))] += 1
    for h in range(1, 1 << len(edges)):
        bad = sum(z for val, z in hist.items() if bin(val & h).count('1') % 2)
        m = bin(h).count('1')
        assert min(bad, n**5-bad) * 16384*n >= n**5*min(m,n)
    print('nonempty parity graphs', (1 << len(edges))-1)


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def global_readout():
    rng = Random(831)
    for n in range(4, 25):
        k = 3
        keys = [rng.getrandbits(k) for i in range(2*n)]
        coeff = [([rng.getrandbits(k) for i in keys],
                  [rng.getrandbits(k) for i in keys]) for _ in range(n)]
        combined = [0]*n
        for a, b in coeff:
            # Rows using all pre and post answers, restricted to cross pairs.
            for i in range(n):
                for j in range(n):
                    left, right = 2*i, 2*j+1
                    t = (b[left] & keys[right]) ^ (a[right] & keys[left])
                    combined[i] ^= (bin(t).count('1') & 1) << j
        assert rank(combined) <= 2*k
        for i in range(n):
            j = rng.randrange(n)
            labels = list(range(2*n))
            labels[2*j+1] = labels[2*i]
            pre, post = probe(labels, keys)
            v = sum(bin(x & y).count('1') for a, b in coeff
                    for data, masks in [(a, pre), (b, post)] for x, y in zip(data, masks))
            assert v % 2 == (combined[i] >> j) & 1
    print('global affine readout sizes', 21)


def experiments():
    rng = Random(3951)
    for n, d in [(96, 3), (768, 4), (2048, 5)]:
        trials = 16
        summary = []
        w = bits(n, d)
        assert 4**(w-9) < n*d <= 4**(w-8)
        graphs = [[[rng.randrange(n) for _ in range(2*n)] for _ in range(d)]
                  for trial in range(trials)]
        truth = [rows(g) for g in graphs]
        for width in (w-10, w-8, w):
            errors = lost = 0
            for g, target in zip(graphs, truth):
                stats = {}
                result = predict(g, rng, width, stats)
                errors += sum(x != y for x, y in zip(result, target))
                lost += stats['pieces'] - len(set(g[-1]))
            summary.append((width, lost, errors))
        print('n d and (bits, extra parts, errors)', n, d, summary)

    n, d = 2048, 4
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*100)]
    stats = {}
    cycles = pack(n, pairs, rng, lambda g: predict(g, rng), d, stats=stats)
    used = verify(pairs, cycles)
    assert used and len(used) == stats['accepted']*2*d
    print('queries, trails, covered', stats['queries'], stats['accepted'], len(used))


if __name__ == '__main__':
    exhaustive()
    switches()
    parity()
    global_readout()
    experiments()
