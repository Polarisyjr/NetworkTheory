"""Verify compressed coalescence on batches. The first-hit oracle scans raw points here."""
from collections import Counter, defaultdict, deque
from random import Random

class Batch:
    def __init__(self, paths, rng):
        self.paths = paths
        self.rng = rng
        self.stats = Counter()
        self.stats['paths'] = len(paths)
        self.stats['steps'] = sum(len(w)-1 for w in paths)
        self.pos = [{x:i for i,x in enumerate(w)} for w in paths]
        assert all(len(d) == len(w) for d,w in zip(self.pos,paths))
        self.marked = set()
        self.owners = defaultdict(set)
        self.traffic = Counter()
        self.covered = set()

    def toggle(self, i):
        adding = i not in self.marked
        self.marked.symmetric_difference_update([i])
        for x in self.paths[i]:
            if adding:
                self.owners[x].add(i)
            else:
                self.owners[x].remove(i)
        self.stats['mark_scan'] += len(self.paths[i])
        self.stats['toggles'] += 1

    def hit(self, i, a, b):
        self.stats['calls'] += 1
        step = 1 if a <= b else -1
        for j in range(a,b+step,step):
            self.stats['probe_scan'] += 1
            x = self.paths[i][j]
            if self.owners[x]:
                return j,x,min(self.owners[x])
        return None

    def blocks(self, todo):
        assert not self.marked
        for i in sorted(todo):
            self.toggle(i)
        jobs, rest = [], set()
        while self.marked:
            r = min(self.marked)
            self.toggle(r)
            pivot, depth, fringe = {r:self.paths[r][0]}, {r:0}, [r]
            while True:
                after = []
                for i in fringe:
                    while True:
                        got = self.hit(i,0,len(self.paths[i])-1)
                        if got is None:
                            break
                        _,x,u = got
                        self.toggle(u)
                        after.append(u)
                        pivot[u],depth[u] = x,depth[i]+1
                if len(after) <= len(depth)-len(after):
                    rest.update(after)
                    for i in after:
                        del pivot[i],depth[i]
                    jobs.append((r,depth,pivot))
                    break
                fringe = after
        assert 2*len(rest) <= len(todo)
        return jobs,rest

    def assemble(self, r,depth,pivot):
        k = len(depth)
        stats = self.stats
        stats['jobs'] += 1
        stats['radius'] = max(stats['radius'], max(depth.values()))
        tree_root = pivot[r]
        order = sorted(depth)
        self.rng.shuffle(order)
        order.sort(key=depth.get)
        rank = {i:j for j,i in enumerate(order)}
        starts = sorted({x for i in order for x in (self.paths[i][0],self.paths[i][-1])})
        # Find the minimum rank covering each start by parallel binary search.
        at = {x:i for i in order for x in (self.paths[i][0],self.paths[i][-1])}
        def owners(keys):
            lo = {x:-1 for x in keys}
            hi = {x:rank[at[x]] for x in keys}
            while True:
                queries = sorted(((lo[x]+hi[x])//2,x) for x in keys if hi[x]-lo[x]>1)
                if not queries:
                    return {x:order[hi[x]] for x in keys}
                j = 0
                for mid,x in queries:
                    while j <= mid:
                        self.toggle(order[j])
                        j += 1
                    i = at[x]
                    if self.hit(i,self.pos[i][x],self.pos[i][x]) is None:
                        lo[x] = mid
                    else:
                        hi[x] = mid
                for i in order[:j]:
                    self.toggle(i)
        todo = {x:x for x in starts if x != tree_root}
        pieces = defaultdict(list)
        span = defaultdict(list)
        while todo:
            sel = owners(set(todo.values()))
            nxt = {}
            j = 0
            for terminal,x in sorted(todo.items(), key=lambda t:rank[sel[t[1]]]):
                i = sel[x]
                while j < rank[i]:
                    self.toggle(order[j])
                    j += 1
                a,b = self.pos[i][x], self.pos[i][pivot[i]]
                got = self.hit(i,a,b)
                if got:
                    b,y,_ = got
                    at[y] = i
                else:
                    assert i == r
                    y = tree_root
                assert a != b
                pieces[terminal].append((i,a,b))
                span[i].append((min(a,b),max(a,b)))
                if y != tree_root:
                    nxt[terminal] = y
            for i in order[:j]:
                self.toggle(i)
            todo = nxt
        # Emit the union on each original path, cutting at all segment endpoints.
        compressed = []
        for i, intervals in span.items():
            events = Counter()
            for a,b in intervals:
                events[a] += 1
                events[b] -= 1
            previous,total = None,0
            for j in sorted(events):
                if total:
                    compressed.append((i,previous,j))
                total += events[j]
                previous = j
            assert not total
        # The rest is expanded verification, independent of the priority search.
        stats['compressed'] += len(compressed)
        stats['max_runs'] = max(stats['max_runs'], max(map(len,pieces.values()), default=0))
        assert len(compressed) <= 2*sum(map(len,pieces.values()))
        allowners = {}
        for i in order:
            for x in self.paths[i]:
                allowners.setdefault(x,i)
        true_arcs, emitted = set(),set()
        for terminal in starts:
            x = terminal
            chain = [x]
            for i,a,b in pieces[terminal]:
                assert self.paths[i][a] == x
                step = 1 if b>a else -1
                for t in range(a,b,step):
                    assert allowners[x] == i
                    assert step*(self.pos[i][pivot[i]]-t) > 0
                    y = self.paths[i][t+step]
                    true_arcs.add(tuple(sorted((x,y))))
                    x = y
                    chain.append(x)
            assert x == tree_root and len(chain) == len(set(chain))
        vertices, interior = {tree_root},set()
        for i,a,b in compressed:
            row = self.paths[i][a:b+1]
            assert not interior.intersection(row) and not vertices.intersection(row[1:-1])
            vertices.update(row)
            interior.update(row[1:-1])
            for x,y in zip(row,row[1:]):
                edge = tuple(sorted((x,y)))
                assert edge not in emitted
                emitted.add(edge)
        assert not interior.intersection(starts)
        assert true_arcs == emitted and len(vertices)==len(emitted)+1
        self.traffic.update(emitted)
        stats['retained_steps'] += len(emitted)
        self.covered.update(order)
        return vertices

    def run(self):
        todo = set(range(len(self.paths)))
        while todo:
            jobs,todo = self.blocks(todo)
            self.stats['rounds'] += 1
            used = set()
            for data in jobs:
                nodes = self.assemble(*data)
                assert used.isdisjoint(nodes)
                used.update(nodes)
        assert self.covered == set(range(len(self.paths)))
        self.stats['peak_load'] = max(self.traffic.values(),default=0)
        assert self.stats['peak_load'] <= self.stats['rounds'] <= len(self.paths).bit_length()
        return dict(sorted(self.stats.items()))


def grid(n,rng):
    out = []
    for _ in range(96):
        a,b = rng.sample(range(n**3),2)
        path = [a]
        axes = [1,n,n*n]
        rng.shuffle(axes)
        for s in axes:
            while a//s%n != b//s%n:
                a += s if a//s%n < b//s%n else -s
                path.append(a)
        assert a == b
        out.append(path)
    return out


if __name__ == '__main__':
    rng = Random(906)
    cases = {
        'grid':grid(6,rng),
        'shared':[[-j-1]+list(range(512))+[1000+j] for j in range(80)],
        'crossing': [[-j-1]+rng.sample(range(96),64)+[1000+j] for j in range(80)],
        'chain': [list(range(3*i,3*i+4)) for i in range(95)],
        'branching': [[i//2,i] for i in range(1,128)]
    }
    for name,paths in cases.items():
        print(name,Batch(paths,rng).run())
