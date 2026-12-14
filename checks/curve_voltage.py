"""Compare lazy modular lift queries with exact ratios. Shortcuts use recomputed shortest paths."""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from heapq import heappush, heappop
from random import Random

from curve_cycle_chain import adjacency, check, ends, gain, length, rev, shortest
from curve_broken_cycles import cycles

stats = Counter()
H, B = 3, 6
mod = 16*B
radii = [1 << j for j in range(8)]
# For these examples every label has at most seven physical steps, with
# potential-free gradient at most 9 per step. The vertex potentials telescope.
magnitudes = [1 << j for j in range(9)]


def brackets(x):
    return 1 << (x-1).bit_length()


def lifted_query(entries, x, G, rng):
    # One implicit BFS replaces the separate distance queries for the shift targets.
    adj = defaultdict(list)
    for w, (u, v, z) in entries.items():
        q = round(F(4*B*z, G))
        stats['wrapped'] += abs(q) >= mod
        adj[u].append((v, q, w))
        adj[v].append((u, -q, tuple(rev(w))))
    seen, queue = {(x,0)}, deque([(x,0,())])
    while queue:
        u, k, path = queue.popleft()
        if len(path) == H:
            continue
        for v, q, w in adj[u]:
            j = (k+q)%mod
            if (v,j) in seen:
                continue
            seen.add((v,j))
            p = path+(w,)
            if v == x and 3*B <= j <= 9*B:
                # Sometimes simulate a longer legal answer, keeping the two lift endpoints.
                if rng.randrange(2):
                    p += (tuple(rev(w)), w)
                    stats['detours'] += 1
                assert len(p) <= B
                return p
            queue.append((v,j,p))
    return None


class Detector:
    def __init__(self):
        self.table = {r:{} for r in radii}
        self.queue = []
        self.active = set()
        self.last = None

    def replace(self, new):
        # Equal handles have immutable attributes. Changed physical edges get fresh IDs.
        for r, rows in new.items():
            for w in rows.keys() & self.table[r].keys():
                assert rows[w] == self.table[r][w]
            stats['deletions'] += len(self.table[r].keys()-rows.keys())
            for w in sorted(rows.keys()-self.table[r].keys()):
                x, _, _ = rows[w]
                for G in magnitudes:
                    key = (-F(G,r), r, G, x)
                    if key not in self.active:
                        heappush(self.queue, key)
                        self.active.add(key)
                        stats['added'] += 1
            self.table[r] = rows

    def find(self, g, y, rng):
        stats['queries'] += 1
        while self.queue:
            key = self.queue[0]
            _, r, G, x = key
            p = lifted_query(self.table[r], x, G, rng)
            stats['tested'] += 1
            if p is None:
                heappop(self.queue)
                self.active.remove(key)
                stats['failed'] += 1
                continue
            w = [i for part in p for i in part]
            check(g, w, x, x)
            assert length(g, w) <= r*B
            assert 2*abs(gain(y, w)) >= G
            if self.last:
                stats['same_ticket_new_walk'] += self.last[0] == key and self.last[1] != w
            self.last = key, w
            stats['success'] += 1
            return F(abs(gain(y,w)),length(g,w)), F(G,r), w
        return F(0), F(0), []


def snapshot(g, y):
    adj = adjacency(g, g)
    paths = {(u,v): shortest(adj,g,u,v) for u in range(8) for v in range(u+1,8)}
    labels = [(i,) for i in g]+[tuple(w) for w in paths.values() if w]
    table = {r:{} for r in radii}
    for w in labels:
        u, v = ends(g,w[0])[0], ends(g,w[-1])[1]
        for r in radii:
            if length(g,w) <= r:
                table[r][w] = (u,v,gain(y,w))
    best, top = F(0), F(0)
    for c in cycles(g):
        value = abs(gain(y, c))
        best = max(best, F(value, length(g,c)))
        projected = 0

        def split(seg, full=False):
            nonlocal projected, top
            x, z = ends(g,seg[0])[0], ends(g,seg[-1])[1]
            back = [] if full else (paths[x,z] if x < z else rev(paths[z,x]))
            if len(seg) == 1:
                parts = [seg]
            else:
                j = len(seg)//2
                parts = [split(seg[:j]),split(seg[j:])]
            if back:
                parts.append(rev(back))
            r = brackets(length(g,seg))
            assert len(parts) <= H
            for part in parts:
                assert tuple(part) in table[r] or tuple(rev(part)) in table[r]
            w = sum(parts, [])
            check(g,w,x,x)
            delta = gain(y,w)
            projected += delta
            if delta:
                G = 1 << (abs(delta).bit_length()-1)
                assert G in magnitudes
                top = max(top,F(G,r))
            stats['pieces'] += 1
            return back

        split(c,True)
        assert projected == gain(y,c)
        stats['cycles'] += 1
    return table, best, top


def grid(seed):
    rng = Random(seed)
    phi = [rng.randrange(-100000,100000) for _ in range(8)]
    g, y, serial = {}, {}, 0
    def insert(u,v,cost,delta):
        nonlocal serial
        serial += 1
        g[serial] = u,v,cost
        y[serial] = phi[v]-phi[u]+delta
    for x in range(8):
        for s in (1,2,4):
            if x & s == 0:
                insert(x,x+s,1,0)
    engine, previous = Detector(), []
    for tick in range(16):
        if tick:
            if tick%4 == 1:
                u,v = rng.sample(range(8),2)
                insert(u,v,rng.randint(1,6),rng.randint(1,9))
            else:
                e = abs(rng.choice(previous)) if previous else rng.choice(sorted(g))
                u,v,cost = g.pop(e)
                y.pop(e)
                if tick%4 != 2:
                    insert(u,v,rng.randint(1,6),rng.randint(-9,9))
                else:
                    stats['pure_delete'] += 1
        table, best, top = snapshot(g,y)
        engine.replace(table)
        for _ in range(2):
            result, priority, previous = engine.find(g,y,rng)
            assert priority >= top
            assert result <= best and 2*B*result >= priority
            assert 4*(1+ceil_log(len(g)))*top >= best
            stats['zero'] += not best
        stats['states'] += 1
    assert stats['tested'] <= stats['added']+stats['queries']


def ceil_log(n):
    return (n-1).bit_length()


if __name__ == '__main__':
    for seed in range(6):
        grid(seed)
    assert all(stats[k] for k in ('zero','success','wrapped','same_ticket_new_walk','detours'))
    assert stats['tested'] == stats['failed']+stats['success']
    for k in sorted(stats):
        print(k, stats[k])
