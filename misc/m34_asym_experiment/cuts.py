"""Upper bounds from all contiguous internal intervals of a chosen vertex order."""
from m34 import pack, order, sweep, check


class RangeMin:
    """Inclusive range-add/range-min. Ancestor offsets stay at ancestors."""
    def __init__(self, n):
        self.n = n
        self.lo = [0]*(4*n)
        self.add = [0]*(4*n)

    def visit(self, i, j, delta=None):
        assert 0 <= i <= j < self.n
        def rec(k, l, r):
            if i <= l and r <= j:
                if delta is not None:
                    self.add[k] += delta
                    self.lo[k] += delta
                return self.lo[k]
            m = (l+r)//2
            z = []
            if i <= m:
                z.append(rec(2*k, l, m))
            if j > m:
                z.append(rec(2*k+1, m+1, r))
            if delta is not None:
                self.lo[k] = self.add[k] + min(self.lo[2*k], self.lo[2*k+1])
            return self.add[k] + min(z)
        return rec(1, 0, self.n-1)


def preorder(n, edges):
    adj = [[] for _ in range(n)]
    for u, v, c in edges:
        if c:
            adj[u].append(v)
    seen = {0, n-1}
    result = []
    for root in [0]+list(range(1, n-1)):
        todo = list(reversed(adj[0])) if root == 0 else [root]
        while todo:
            u = todo.pop()
            if u not in seen:
                seen.add(u)
                result.append(u)
                todo.extend(reversed(adj[u]))
    return result


def interval(n, edges, seq):
    """Bound an entering arc uv by min out([pos(v),j]) over intervals excluding u."""
    d = n-2
    if not d:
        return edges[:]
    pos = {u:i for i, u in enumerate(seq)}
    assert set(pos) == set(range(1, n-1)) and len(seq) == d
    inc = [[] for _ in seq]
    out = [[] for _ in seq]
    for e, (u, v, c) in enumerate(edges):
        if u != v:
            if u in pos:
                out[pos[u]].append((pos.get(v, d), c))
            if v in pos:
                inc[pos[v]].append((pos.get(u, d), c, e))
    tree = RangeMin(d)
    result = edges[:]
    for i in reversed(range(d)):
        # For each j>=i the leaf previously represented out([i+1,j]).
        for v, c in out[i]:
            if v < i:
                tree.visit(i, d-1, c)
            elif v > i:
                tree.visit(i, v-1, c)
        for u, c, _ in inc[i]:
            if i < u < d:
                tree.visit(u, d-1, -c)
        for u, c, e in inc[i]:
            bound = tree.visit(i, d-1 if u < i else u-1)
            assert bound >= 0
            a, b, _ = edges[e]
            result[e] = a, b, min(c, bound)
    return result


def both(n, edges):
    first = interval(n, edges, preorder(n, edges))
    rev = [(v, u, c) for u, v, c in first]
    # Start the reversed DFS at the old sink.
    mapping = [n-1]+list(range(1, n-1))+[0]
    back = [(mapping[u], mapping[v], c) for u, v, c in rev]
    final = interval(n, back, preorder(n, back))
    return [(mapping[v], mapping[u], c) for u, v, c in final]


def cut_oracle(n, graph, H):
    edges = graph[:-1]
    seq = order(n, edges)
    rank = {u:i for i,u in enumerate(seq)}
    dag = [(u, v, c if rank[u]<rank[v] else 0) for u,v,c in edges]
    reduced = both(n, dag)
    best = None
    for g in (dag, reduced):
        for rev in (False, True):
            x, _ = sweep(n, g, seq, rev)
            F = check(n, edges, x)
            if F >= H and (best is None or F > best[-1]):
                best = pack(n,graph,x)
    return best
