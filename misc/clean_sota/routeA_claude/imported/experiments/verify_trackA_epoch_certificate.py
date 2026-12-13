"""Construct and verify one length-bucket certificate given refinement atoms and a deletion pool."""
import random


def build_certificate(atom_count, edges, deletion_pool):
    # Signed paths use one-based edge IDs. Input edges have fixed oriented atom endpoints.
    adjacency = [[] for _ in range(atom_count)]
    witnesses = [None] * len(edges)
    selected = set(deletion_pool)
    for edge_id, (u, v, _) in enumerate(edges):
        if edge_id in deletion_pool:
            witnesses[edge_id] = (edge_id + 1,)
        else:
            adjacency[u].append((v, edge_id + 1))
            adjacency[v].append((u, -(edge_id + 1)))

    alive = [True] * atom_count
    for root in range(atom_count):
        if not alive[root]:
            continue
        parent = {root: None}
        layer = [root]
        interior = []
        while True:
            interior.extend(layer)
            boundary = []
            for u in layer:
                for v, step in adjacency[u]:
                    if alive[v] and v not in parent:
                        parent[v] = (u, step)
                        boundary.append(v)
            if len(parent) <= 2 * len(interior):
                break
            layer = boundary

        for item in parent.values():
            if item is not None:
                selected.add(abs(item[1]) - 1)

        def climb(u):
            steps = []
            while parent[u] is not None:
                u, step = parent[u]
                steps.append(-step)
            return steps

        for u in interior:
            for v, step in adjacency[u]:
                edge_id = abs(step) - 1
                if witnesses[edge_id] is not None:
                    continue
                tail, head, _ = edges[edge_id]
                first, second = climb(tail), climb(head)
                while first and second and first[-1] == second[-1]:
                    first.pop()
                    second.pop()
                witnesses[edge_id] = tuple(first + [-e for e in reversed(second)])
        for u in interior:
            alive[u] = False
    return selected, witnesses


def verify(edges, live, owner, selected, witnesses):
    for edge_id in live:
        u, v, length = edges[edge_id]
        current = owner[u]
        total = 0
        path = witnesses[edge_id]
        assert path is not None
        for step in path:
            i = abs(step) - 1
            assert i in selected and i in live
            x, y, weight = edges[i]
            if step < 0:
                x, y = y, x
            assert current == owner[x]
            current = owner[y]
            total += weight
        assert current == owner[v]
        assert total <= 4 * (len(owner).bit_length() + 1) * length


def exercise():
    rng = random.Random(3913)
    for n in (1, 2, 8, 16, 32, 64):
        for trial in range(8):
            edges = [(u, v, rng.choice((1, 2))) for u in range(n) for v in range(n)
                     if rng.randrange(3) != 0]
            # A path-only input also exercises components separated by the deletion pool.
            if trial == 0:
                edges = [(i, i + 1, 1 + i % 2) for i in range(n - 1)]
            pool = set(rng.sample(range(len(edges)), min(n, len(edges))))
            selected, witnesses = build_certificate(n, edges, pool)
            assert len(selected) <= 2*n + len(pool)
            live = set(range(len(edges)))
            owner = [0] * n
            verify(edges, live, owner, selected, witnesses)
            fresh = 1
            while len(set(owner)) < n or pool:
                groups = {}
                for atom, label in enumerate(owner):
                    groups.setdefault(label, []).append(atom)
                splittable = [g for g in groups.values() if len(g) > 1]
                if pool and (not splittable or rng.randrange(2) == 0):
                    # Attack a published surviving edge. The pool is fixed, order is free.
                    target = rng.choice(sorted(pool & selected))
                    live.remove(target)
                    pool.remove(target)
                else:
                    group = rng.choice(splittable)
                    for atom in rng.sample(group, len(group)//2):
                        owner[atom] = fresh
                    fresh += 1
                verify(edges, live, owner, selected, witnesses)
    print("48 certificate traces passed size, stretch, live-edge, and projected endpoint checks")


if __name__ == "__main__":
    exercise()
