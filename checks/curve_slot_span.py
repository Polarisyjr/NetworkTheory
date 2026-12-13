"""Isolated slot contrasts and a linear-size-in-incidences exact baseline."""
from collections import Counter, defaultdict
from itertools import combinations
from curve_pair_index import leaves


def root_slots(prefix, x):
    """Return odd slot indices and the first-step halves for clean prefixes."""
    lo, hi = set(), set()
    odd = set()
    clean = True
    mask = 1 << len(prefix)
    for slot, word in leaves(prefix, x, 0):
        if slot in odd:
            clean = False
        odd.symmetric_difference_update([slot])
        (hi if word & mask else lo).add(slot)
    return odd, (lo, hi) if clean else None


def additive(graph, take=None, stats=None):
    """Compute q by XOR. The real readout counts equal pairs on clean roots."""
    n = len(graph[-1])//2
    prefix = graph[:-1]
    labels = graph[-1]
    bits = [0]*n
    reals = [0]*n
    cost = 0
    for x in range(n) if take is None else take:
        odd, halves = root_slots(prefix, x)
        seen = Counter()
        for slot in odd:
            y = labels[slot]
            # This summand uses only slot's equality row and the prefix.
            bits[x] ^= seen[y] & 1
            if halves:
                reals[x] += seen[y]
            seen[y] += 1
        cost += len(odd)
    if stats is not None:
        stats['incidences'] = cost
    return bits, reals


def private(prefix):
    """For testing only. Construct the cross pairs belonging to one clean root."""
    n = len(prefix[0])//2
    counts = Counter()
    halves = []
    for x in range(n):
        odd, sides = root_slots(prefix, x)
        halves.append(sides)
        if sides:
            counts.update(combinations(sorted(odd), 2))
    return [[(min(s,t), max(s,t)) for s in sides[0] for t in sides[1]
             if counts[min(s,t), max(s,t)] == 1] if sides else []
            for sides in halves]


def contrasts(labels):
    buckets = defaultdict(list)
    for slot, y in enumerate(labels):
        buckets[y//2].append(slot)
    return {(s,t): 1 if labels[s] == labels[t] else -1
            for group in buckets.values() if len(group) == 2 for s,t in [group]}


def slot_view(labels, slot):
    return labels[slot], tuple(j for j,y in enumerate(labels) if y == labels[slot])
