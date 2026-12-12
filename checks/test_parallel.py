"""M134. Exact core graph, two representative leaves, exact padding budgets."""
from itertools import product
from local_rooted import LocalRooted


def run(d, r, instance=False):
    k, P0 = d**8, d**18
    n = [k**(2*d-i)*(k*P0)**2 for i in range(d+1)]
    j = [s//(k*P0) for s in n[:-1]]
    M = [n[0]//(2*d)] + [s//1024 for s in j]
    q = [n[0]**2*d**t for t in range(d+1)]
    beta = 4*d
    P, H, T, p = [], [], [], []
    for i in range(d):
        N = 2+(r+1)*(2*d+1-i)+M[i]
        m = (r+1)*((3+2*d)*(d+1)-i)+(d+2)*M[i]
        assert m+N <= n[i] and j[i] < m
        D = 4*(2*N*(m+1)*r*beta*q[-1]).bit_length()
        P.append(8*(6+32*(4*m).bit_length()*D)*D)
        p.append(m)
        T.append((m*P[i]+j[i]-1)//j[i])
        H.append(1 << (2*T[i]-1).bit_length())
        assert H[i] <= n[0] and H[i]*j[i] <= 8*P[i]*m
    A = [2*w+sum(beta*w//h for h in H) for w in q]
    B = [(1+beta)*w+sum(beta*w//h for h in H) for w in q]
    assert 4*A[0] <= 9*q[0]
    src, dst, leaf, keep = 0, 1, 2, 3

    def v(b, t):
        if not t:
            return src
        return dst if t == d+1 else 4+b*(2*d+1)+t-1

    def a(b, t):
        return 4+b*(2*d+1)+d+t

    G = {}
    for b in range(r+1):
        scale = 1 if b else r
        for t, w in enumerate(q):
            g = w*scale
            G[b, t] = v(b, t), v(b, t+1), g
            for side in (0, 1):
                x = v(b, t+side)
                G[b, t, side] = x, a(b, t), g*(beta if side else 1)
                for i, h in enumerate(H):
                    G[b, t, side, i] = x, a(b, t), beta*g//h
    for u in (leaf, keep):
        for t, w in enumerate([n[0]//h for h in H]+[n[0], 1]):
            G[u, t, 'pad'] = dst, u, w
    assert sum(w for x, y, w in G.values() if src in (x, y)) == 2*r*A[0]
    if instance:
        return G, 2*r*A[0]
    for i in range(d):
        nodes = sorted({u for x, y, _ in G.values() for u in (x, y)})
        assert len(G)+(M[i]-2)*(d+2) == p[i]
        pos = {u: l for l, u in enumerate(nodes)}
        E = {e: (pos[x], pos[y], w) for e, (x, y, w) in G.items()}
        spine = [(b, t) for b in range(r+1) for t in range(i, d+1)
                 if b == 0 or t != i+1]
        marked = [(b, t, int(t > i), i) for b in range(r+1) for t in range(d+1)]
        marked.append((keep, i, 'pad'))
        ids = spine+[(leaf, d, 'pad')]+marked
        f = LocalRooted(len(nodes), [E[e][:2] for e in ids], E.values())
        assert len(f.order) == len(nodes) == len(ids)+1
        for e in ids:
            x, y, w = E[e]
            load = f.cap[x if f.par[x] == y else y]
            if e in marked:
                assert T[i]*w < H[i]*w <= load <= 2*H[i]*w
            else:
                assert load <= 8*d*w and 32*d <= P[i]
            if len(e) == 2:
                b, t = e
                base = B[i] if t == i else A[t]
                assert load == (1 if b else r)*(base+A[i+1])
        z = (r+1)*(d+1)+M[i+1]
        assert 512*z <= j[i] and 8*H[i]*z <= P[i]*p[i]
        f.mark(pos[v(0, i+2)])
        for e in marked:
            for x in E[e][:2]:
                f.mark(x)
        rep = {u: nodes[f.rep[pos[u]]] for u in nodes}
        moved = {v(b, i+1): src for b in range(r+1)}
        moved[leaf] = dst
        assert all(rep[u] == moved.get(u, u) for u in nodes)
        for b in range(r+1):
            u = pos[v(b, i+1)]
            assert f.par[u] == src and u not in f.cut
        G = {e: (rep[x], rep[y], w) for e, (x, y, w) in G.items() if rep[x] != rep[y]}
        if i+1 < d:
            for t in range(d+2):
                G[leaf, t, 'pad'] = dst, leaf, G[keep, t, 'pad'][2]
    # Minimize all top s-t cuts with at most r/2 crossings among fixed
    # prefix edges alone. Helpers can be optimized independently.
    dp = {0: 0}
    for b in range(r+1):
        next_dp = {}
        for assignment in product((0, 1), repeat=d):
            seq = (1,)+assignment+(0,)
            used = assignment.count(0)
            width = (1 if b else r)*sum(A[t] for t in range(d+1) if seq[t] != seq[t+1])
            for old, cost in dp.items():
                total = old+used
                if total <= r//2:
                    next_dp[total] = min(next_dp.get(total, cost+width), cost+width)
        dp = next_dp
    assert 2*min(dp.values()) >= r*q[d]
    print('prefix', d, 'ordinary branches', r, 'crossing budget', r//2,
          'floor(minimum/top)', min(dp.values())//(2*r*A[0]))


if __name__ == "__main__":
    for depth, branches in ((4, 4), (4, 16), (8, 8), (8, 16)):
        run(depth, branches)
