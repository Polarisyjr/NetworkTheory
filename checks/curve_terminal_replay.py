"""Build a union of short witnesses, then replay only deletions on its physical edges."""
from random import Random
from collections import Counter

import curve_terminal_subgraph as small
import curve_decremental_trees as trees


stats = Counter()


def run(seed):
    rng = Random(seed)
    small.V = trees.vertices
    small.edges.clear()
    for e, pair in enumerate(sorted(trees.edges)):
        small.edges[e] = (*pair, 1)
    live = set(small.edges)
    terminal = set(rng.sample(sorted(trees.vertices), 5))
    layers, retained, union, history = {}, set(), set(), []
    for tick in range(1 << trees.depth):
        if tick and tick % 4 == 1:
            terminal.add(rng.choice(sorted(trees.vertices-terminal)))
        elif tick:
            live.remove(rng.choice(sorted(live)))
        if tick % 6 == 0:
            retained.clear()
            layers.clear()
        retained.intersection_update(live)
        for i in range(small.DEPTH+1):
            if i not in layers or (tick % 6) % (1 << max(small.P-i, 0)) == 0:
                layers[i] = small.Layer()
            group = terminal if not i else small.ends(layers[i-1].z)
            layers[i].repair(live, group, retained, 24)
        assert not layers[small.DEPTH].z
        if tick:
            stats['later_edges'] += len(retained-union)
        union |= retained
        history.append((set(live), set(terminal), set(retained)))
    stats['omitted'] += len(trees.edges)-len(union)
    replay = []
    old = union
    for live, terminal, seen in history:
        current = union & live
        assert seen <= current <= old
        old = current
        def pairs(ids):
            return {small.edges[e][:2] for e in ids}
        # For the component model the large-radius ball is the whole component.
        def signature(ids):
            return {frozenset(group & terminal) for group in trees.parts(trees.vertices, pairs(ids))
                    if group & terminal}
        assert signature(live) == signature(current)
        stats['extra_during_replay'] += len(current-seen)
        replay.append((pairs(current), terminal))
    trees.run(seed, False, replay)


for seed in range(12):
    run(seed)
assert stats['later_edges'] and stats['extra_during_replay'] and stats['omitted']
print('12 predeclared deletion and arrival histories on 36-vertex ladders')
for k in sorted(stats):
    print(k, stats[k])
for k in ('snapshots', 'links_checked', 'cut_copies'):
    print(k, trees.stats[k])
