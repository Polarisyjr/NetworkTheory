"""Check physical trees, retained walks and zero-length links. Recompute sets by scanning."""
from collections import Counter, defaultdict, deque
from random import Random

stats = Counter()
n, depth = 36, 5
vertices = set(range(n))
edges = {(i, i+2) for i in range(n-2)} | {(i, i+1) for i in range(0, n, 2)}


def search(nodes, graph, x):
    nbr = defaultdict(list)
    for a, b in graph:
        if a in nodes and b in nodes:
            nbr[a].append(b)
            nbr[b].append(a)
    q, par = deque([x]), {}
    while q:
        u = q.popleft()
        for y in sorted(nbr[u]):
            if y != x and y not in par:
                par[y] = u
                q.append(y)
    return par


def parts(nodes, graph):
    todo = set(nodes)
    while todo:
        x = min(todo)
        piece = set(search(todo, graph, x)) | {x}
        todo -= piece
        yield piece


def path(par, x, y):
    seq = []
    while y != x:
        z = par[y]
        seq.append(tuple(sorted((y, z))))
        y = z
    return seq


class Tree:
    def __init__(self, name, inputs, walks):
        self.name = name
        self.active = set(inputs)
        root = min(inputs)
        v = set(inputs).union(*walks)
        par = search(v, walks, root)
        self.edges = set().union(*(path(par, root, x) for x in inputs))
        self.v = set(inputs).union(*self.edges)
        self.reps = {root}

    def refresh(self, live, current):
        b = self.name
        before = len(self.edges)
        self.edges &= live
        cuts = before - len(self.edges)
        stats['cut_copies'] += cuts
        old = self.reps
        self.active &= {x for c, x in current if c == b}
        self.reps = set()
        for piece in parts(self.v, self.edges):
            valid = self.active & piece
            if valid:
                self.reps.add(min((old & valid) or valid))
                stats['swapped'] += bool(piece & old) and not (old & valid)
            else:
                stats['ghost_pieces'] += 1
        return cuts


class Layer:
    def __init__(self, trees, current):
        self.trees = trees
        self.inputs = current
        self.out = None

    def advance(self, live, current):
        through, out = current.copy(), set()
        cuts = 0
        for a in self.trees:
            cuts += a.refresh(live, current)
            through -= {(a.name, x) for x in a.active}
            out.update((a.name, x) for x in a.reps)
        out |= through
        if self.out is not None:
            assert len(out-self.out) <= len(current ^ self.inputs)+cuts
            assert len(self.out-out) <= len(self.inputs-current)
        self.through, self.inputs, self.out = through, current, out
        return out


def verify(blocks, terminals, live, layers, forced):
    # This materializes every physical and empty edge, including retired fragments.
    physical, forest, parent = {}, [], {}

    def add(key, x):
        assert key not in physical
        physical[key], parent[key] = x, key

    def root(k):
        while k != parent[k]:
            k = parent[k]
        return k

    def connect(x, y):
        a, b = root(x), root(y)
        assert a != b, 'cycle'
        parent[a] = b
        u, v = sorted((physical[x], physical[y]))
        assert u == v or (u, v) in live
        forest.append((x, y))

    for j in range(depth+2):
        for x in terminals:
            add((j, x), x)
    for j in range(depth+1):
        if j >= len(layers):
            through = layers[-1].out
        else:
            layer = layers[j]
            through = layer.through
            for a in layer.trees:
                for x in a.v:
                    add((j, a.name, x), x)
                for x, y in a.edges:
                    connect((j, a.name, x), (j, a.name, y))
                for x in a.active:
                    connect((j, x), (j, a.name, x))
                for x in a.reps:
                    connect((j, a.name, x), (j+1, x))
        for _, x in through:
            connect((j, x), (j+1, x))

    groups = defaultdict(set)
    for x in terminals:
        groups[root((0, x))].add(x)
    assert set(map(frozenset, groups.values())) == {
        frozenset(b & terminals) for b in blocks.values() if b & terminals}
    for r in groups:
        assert sum(root((depth+1, x)) == r for x in terminals) == 1
    if not forced:
        for comp in parts(vertices, live):
            assert len({root((0, x)) for x in comp & terminals}) <= 1
    stats['max_vertex_copies'] = max(stats['max_vertex_copies'], max(Counter(physical.values()).values()))
    stats['snapshots'] += 1
    stats['links_checked'] += len(forest)


def run(seed, forced, history=None):
    rng = Random(seed)
    blocks = {0: vertices}
    terminals = set(rng.sample(sorted(vertices), 19))
    layers, live = [], set(edges)
    for tick in range(1 << depth):
        j = 0 if not tick else depth-((tick & -tick).bit_length()-1)
        layers = layers[:j]
        while len(layers) < j:
            layers.append(Layer([], set()))
        if history is not None:
            live, terminals = history[tick]
        elif tick and terminals != vertices and rng.random() < .45:
            terminals.add(rng.choice(sorted(vertices-terminals)))
        elif tick:
            use = Counter(e for layer in layers for a in layer.trees for e in a.edges)
            live.remove(max(sorted(live), key=lambda e: (use[e], rng.random())))
        saved = {}
        force = forced and tick in (0, 6, 12, 18)
        while True:
            current = {(b, x) for b, nodes in blocks.items() for x in nodes & terminals}
            for layer in layers:
                current = layer.advance(live, current)
            requests = set()
            for b in blocks:
                group = sorted(x for c, x in current if c == b)
                if len(group) < 2:
                    continue
                bits = (len(group)-1).bit_length()
                slots = [group[i % len(group)] for i in range(1 << bits)]
                for i, x in enumerate(slots):
                    for k in range(bits):
                        y = slots[i ^ (1 << k)]
                        if x != y:
                            requests.add((b, min(x, y), max(x, y)))
            saved = {key: seq for key, seq in saved.items() if key in requests}
            for b, x, y in sorted(requests-set(saved)):
                par = search(blocks[b], live, x)
                if y not in par:
                    small = set(par) | {x}
                    stats['failed'] += 1
                    break
                saved[b, x, y] = path(par, x, y)
            else:
                # Force an extra split through an already routed path.
                choices = [(b, x, y) for (b, x, y), seq in saved.items() if len(seq) >= 2]
                if not (force and choices):
                    break
                force = False
                b, x, y = rng.choice(sorted(choices))
                small = set(saved[b, x, y][0]) - {y}
                stats['forced'] += 1
            if 2*len(small) > len(blocks[b]):
                small = blocks[b]-small
            blocks[b] = blocks[b]-small
            blocks[len(blocks)] = small
        trees, overlap = [], Counter()
        for b, v in blocks.items():
            inputs = {x for c, x in current if c == b}
            if len(inputs) >= 2:
                walks = set().union(*(seq for (name, _, _), seq in saved.items() if name == b))
                stats['outside_steps'] += sum(x not in v or y not in v for x, y in walks)
                a = Tree(b, inputs, walks)
                overlap.update(a.v)
                trees.append(a)
        assert max(overlap.values(), default=0) <= 1+n.bit_length()
        layers.append(Layer(trees, current))
        out = layers[-1].advance(live, current)
        assert len(out) == len({c for c, x in current})
        verify(blocks, terminals, live, layers, forced)


if __name__ == '__main__':
    for k in range(18):
        run(k, False)
        run(k, True)
    assert all(stats[k] for k in ('failed', 'outside_steps', 'swapped', 'ghost_pieces', 'cut_copies'))
    print('36 ladder vertices; component coverage and extra forced splits')
    for k in sorted(stats):
        print(k, stats[k])
