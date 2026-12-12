"""M128 small reference. Exhaustive queue selection, signed excess, exact bills."""
from collections import Counter


class TwoWay:
    def __init__(self, degrees, edges, b, c, height=None):
        self.d, self.edges, self.b, self.c = degrees, edges, b, c
        assert b < c
        self.limit = height or 8*c*(1+sum(degrees).bit_length())
        self.live = set(range(len(degrees)))
        self.arcs = set(range(len(edges)))
        self.inc = [[] for _ in degrees]
        for i, (u, v) in enumerate(edges):
            self.inc[u].append((i, v, 1))
            self.inc[v].append((i, u, -1))
        assert all(len(r) <= d for r, d in zip(self.inc, degrees))
        self.f = [0]*len(edges)
        self.q = [0]*len(degrees)
        self.h = [0]*len(degrees)
        self.up = [False]*len(degrees)
        self.stats = Counter()

    def change(self, u, delta):
        self.q[u] += delta
        self.stats['variation'] += abs(delta)
        self.stats['negative'] += delta < 0

    def erase(self, e):
        assert e in self.arcs
        self.stats['deletes'] += 1
        u, v = self.edges[e]
        self.arcs.remove(e)
        self.change(u, self.b+self.f[e])
        self.change(v, self.b-self.f[e])
        return self.settle()

    def settle(self):
        q, d, h = self.q, self.d, self.h
        trimmed = []
        while True:
            u = next((i for i in self.live if h[i] and q[i] < d[i]), None)
            pull = u is not None
            if not pull:
                u = next((i for i in self.live if q[i] > 2*d[i]), None)
                if u is None:
                    return trimmed
                if h[u] == self.limit:
                    trimmed.append(self.trim())
                    continue
            step = -1 if pull else 1
            for i, v, s in self.inc[u]:
                if (i in self.arcs and h[u] == h[v]+step
                        and step*s*self.f[i] < self.c):
                    self.f[i] += step*s
                    q[u] -= step
                    q[v] += step
                    self.stats['pull' if pull else 'push'] += 1
                    break
            else:
                if not pull and not self.up[u]:
                    self.stats['starts'] += d[u]
                self.up[u] = not pull
                h[u] += step
                self.stats['down' if pull else 'up'] += d[u]
                assert 0 <= h[u] <= self.limit

    def trim(self):
        band = Counter()
        for i in self.live:
            band[self.h[i]] += self.d[i]
        vol = 0
        for t in range(self.limit, 0, -1):
            vol += band[t]
            if 8*self.c*band[t] <= vol:
                break
        else:
            raise AssertionError('diagnostic height too small')
        S = {u for u in self.live if self.h[u] >= t}
        a = sum(len(self.inc[u])-sum(i in self.arcs for i, _, _ in self.inc[u]) for u in S)
        assert all(self.q[u] >= self.d[u] for u in S)
        self.live -= S
        cross, internal = set(), set()
        for u in S:
            for i, v, s in self.inc[u]:
                if i in self.arcs:
                    self.arcs.remove(i)
                    if v in self.live:
                        if self.h[u] > self.h[v]+1:
                            assert s*self.f[i] == self.c
                        self.change(v, self.b-s*self.f[i])
                        cross.add(i)
                    else:
                        internal.add(i)
        assert 3*vol+4*self.c*len(cross) <= 4*self.b*a
        self.stats.update(volume=vol, boundary=len(cross), ports=a, trims=1)
        return S, internal, cross

    def audit(self):
        b, c, d, z = self.b, self.c, self.d, self.stats
        assert all(abs(f) <= c for f in self.f)
        for u in self.live:
            lost = len(self.inc[u])
            sent = 0
            for i, v, s in self.inc[u]:
                if i in self.arcs:
                    lost -= 1
                    sent += s*self.f[i]
                    assert v in self.live
                    assert s*self.f[i] == c or self.h[u] <= self.h[v]+1
            assert self.q[u] == b*lost-sent <= 2*d[u]
            assert not self.h[u] or self.q[u] >= d[u]
        assert z['ports'] <= 2*z['deletes']+z['boundary']
        assert 3*z['volume']+4*(c-b)*z['boundary'] <= 8*b*z['deletes']
        assert z['variation'] <= (b+c)*(2*z['deletes']+z['boundary'])
        assert z['down'] <= z['up'] <= self.limit*z['starts']
        assert z['starts'] <= 2*z['variation']
        assert z['pull']+z['push'] <= self.limit*z['variation']+(b+2*c)*z['up']
