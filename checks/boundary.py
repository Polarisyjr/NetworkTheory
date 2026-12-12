"""M154-155. One current basis, first-cut records, one-pass color queries."""
from collections import defaultdict
from blocks import Blocks, replay


def marked_edges(dc, labels, stats):
    # Lower two bits are reserved for the HDT incidence marks. A vertex
    # keeps its color bits while off-tree edges move to higher levels.
    tree = dc.f[0]
    base = labels.forest
    low = min(labels.values())
    bits = (max(labels.values())-low).bit_length()
    if not bits:
        return set()
    mask = (1 << bits)-1
    todo = []
    for part, value in labels.items():
        v = part.v
        node = tree.node[v]
        assert node.flags < 4
        c = value-low
        node.mark(node.flags | ((c | ((mask ^ c) << bits)) << 2))
        todo.append(v)
    found = {}

    def color(u):
        return labels[base.node[u].root()]

    while todo:
        root = tree.node[todo.pop()].root()
        packed = root.any >> 2
        mixed = (packed & mask) & (packed >> bits)
        stats['probes'] += 1
        if not mixed:
            continue
        flag = (mixed & -mixed) << 2
        u = root.witness(flag).v
        v = root.witness(flag << bits).v
        edge = tree.crossing(u, v, color)
        assert edge[0] == 'real' and edge not in found
        # Only endpoints of the just deleted edge need to be requeued.
        found[edge] = dc.delete(edge)
        todo.extend(found[edge])
    for part in labels:
        node = tree.node[part.v]
        node.mark(node.flags & 3)
    for key, ends in found.items():
        dc.insert(key, *ends)
    stats['marks'] += len(labels)
    return {e for _, e in found}


class Window:
    def __init__(self, anchor):
        self.anchor = anchor
        self.dead = {}
        self.born = set()
        self.changed = set()

    def cut(self, name, u, v, old):
        if name in self.born:
            # May have been cut and re-linked many times under this name.
            self.born.remove(name)
        else:
            assert name not in self.dead
            self.dead[name] = (u, v, old)


class Boundary(Blocks):
    replay_history = False

    def __init__(self, n, tree, edges, scales, steps, tol, rng):
        super().__init__(n, tree, edges, scales, steps, tol, rng)
        self.windows = [Window(0) for _ in range(self.levels)]

    def record(self, op):
        kind, name = op[:2]
        if kind == 'edit':
            # An edit on the exact left boundary defines the new base weight.
            for j, window in enumerate(self.windows):
                if self.time % (1 << j):
                    if name in self.edges:
                        window.changed.add(name)
                    else:
                        window.changed.discard(name)
            return
        if kind == 'cut':
            x, y = self.current.edges[name]
            u, v = x.v, y.v
            z = self.current.node[u].value()-self.current.node[v].value()
            for window in self.windows:
                window.cut(name, u, v, z)
        elif kind == 'link':
            for window in self.windows:
                assert name not in window.born
                window.born.add(name)
        else:
            assert kind == 'add'
        replay(self.current, op)

    def displacements(self, window):
        # Contract the surviving edges in the initial basis. Its deleted
        # edges form a tree on the remaining parts, even if keys were reused.
        current = self.current
        for name in window.born:
            current.cut(name)
        adj = defaultdict(list)
        for u, v, old in window.dead.values():
            a, b = current.node[u], current.node[v]
            x, y = a.root(), b.root()
            assert x is not y
            diff = (a.value()-b.value())-old
            adj[x].append((y, -diff))
            adj[y].append((x, diff))
        root = current.node[0].root()
        result = {root: current.node[0].value()-window.anchor}
        stack = [root]
        while stack:
            x = stack.pop()
            for y, change in adj[x]:
                trial = result[x]+change
                if y not in result:
                    result[y] = trial
                    stack.append(y)
                else:
                    assert result[y] == trial
        assert len(window.born) == len(window.dead) == len(result)-1
        return result

    def enumerate_cut(self, dc, labels):
        return marked_edges(dc, labels, self.stats)

    def finish(self, level):
        w = self.windows[level]
        diffs = self.displacements(w)
        self.stats['blocks'] += 1
        self.stats['pieces'] += len(diffs)
        self.stats['exclude'] += len(w.changed)
        self.stats['boundary'] += len(w.dead)
        hits = self.query(w.born, w.changed, diffs)
        self.windows[level] = Window(self.current.node[0].value())
        return hits
