"""Dyadic algebra of port balancing, cubical filling and forest lifting."""
from itertools import combinations
from random import Random
from collections import deque
import numpy as np

rng = Random(128736)


def incidence(n, edges):
    d = np.zeros((n, len(edges)))
    for j, (x, y) in enumerate(edges):
        d[x, j] += 1
        d[y, j] -= 1
    return d


def cube(q, fill=True):
    n = 1 << q
    vs = np.arange(n)
    edges = [(x, x ^ (1 << i)) for i in range(q) for x in range(n) if x < x ^ (1 << i)]
    idx = {e: k for k, e in enumerate(edges)}
    d = incidence(n, edges)
    j = np.zeros((len(edges), n))
    avg = np.eye(n)
    for i in range(q):
        for v in vs:
            w = v ^ (1 << i)
            j[idx[min(v,w),max(v,w)]] += (.5 if v < w else -.5)*avg[v]
        avg = (avg + avg[vs ^ (1 << i)])/2
    assert np.array_equal(d @ j, np.eye(n)-1/n)
    if not fill:
        return edges, j
    faces = [(x, a, b) for a, b in combinations(range(q), 2)
             for x in vs if not x & ((1 << a) | (1 << b))]
    boundary = np.zeros((len(edges), len(faces)))
    z = np.zeros((len(faces), len(edges)))
    avg = np.eye(len(edges))
    for i in range(q):
        bit = 1 << i
        for l, (x, a, b) in enumerate(faces):
            u, v, w = x ^ (1 << a), x ^ (1 << b), x ^ (1 << a) ^ (1 << b)
            boundary[idx[x,u],l] = boundary[idx[u,w],l] = 1
            boundary[idx[x,v],l] = boundary[idx[v,w],l] = -1
            if i == a:
                z[l] += (avg[idx[u,w]] - avg[idx[x,v]])/2
            if i == b:
                z[l] += (avg[idx[x,u]] - avg[idx[v,w]])/2
        nxt = avg.copy()
        for k, (x,y) in enumerate(edges):
            u,v = x ^ bit,y ^ bit
            nxt[k] += (1 if u < v else -1)*avg[idx[min(u,v),max(u,v)]]
        avg = nxt/2
    assert not np.any(d @ boundary)
    # Exact, including the vertex correction for noncirculations.
    assert np.array_equal(boundary @ z + j @ d, np.eye(len(edges)))
    assert np.abs(z).sum(1).max() <= q and np.abs(z).sum(0).max() <= q
    return edges, idx, boundary, z


def trees(n, edges, root=0):
    adj = [[] for _ in range(n)]
    for i, (x, y) in enumerate(edges):
        adj[x].append((i, y, 1))
        adj[y].append((i, x,-1))
    to_root = np.zeros((len(edges), n))
    seen = {root}
    todo = deque([root])
    while todo:
        x = todo.popleft()
        for i,y,s in adj[x]:
            if y in seen:
                continue
            to_root[:,y] = to_root[:,x]
            to_root[i,y] -= s
            seen.add(y)
            todo.append(y)
    assert len(seen) == n
    return to_root


def trial(n, edges):
    m = len(edges)
    d = incidence(n, edges)
    deg = np.abs(d).sum(1).astype(int).tolist()
    ports, local, xl = [], [], []
    for u,k in enumerate(deg):
        sub, j = cube((k-1).bit_length(), False)
        start = len(ports)
        ports += [u]*j.shape[1]
        local += [(x+start,y+start) for x,y in sub]
        xl.append((start, j))
    ptr = [a for a,_ in xl]
    xe = []
    for u,v in edges:
        xe.append((ptr[u],ptr[v]))
        ptr[u] += 1
        ptr[v] += 1
    xe += local
    dx = incidence(len(ports), xe)
    r = np.eye(m,len(xe))
    lift = r.T.copy()
    k = m
    for start, j in xl:
        end = k+j.shape[0]
        lift[k:end] = -j @ dx[start:start+j.shape[1],:m]
        k = end
    q = (len(ports)-1).bit_length()
    ce, idx, boundary, z = cube(q)
    proj = ports + ports[:(1 << q)-len(ports)]
    t = np.zeros((len(ce),len(xe)))
    for col,(x,y) in enumerate(xe):
        mid = rng.randrange(1 << q)
        for u,s in [(x,1),(y,-1)]:
            for i in range(q):
                if (u ^ mid) & (1 << i):
                    v = u ^ (1 << i)
                    t[idx[min(u,v),max(u,v)], col] += s if u < v else -s
                    u = v
    target = [(proj[a],proj[b]) for a,b in ce]
    # Choose different roots. A common root would kill all square columns.
    choices = [trees(n, edges, u) for u in range(n)]
    s = np.zeros((m,len(ce)))
    for col,(u,v) in enumerate(target):
        h = rng.choice(choices)
        s[:,col] = h[:,u]-h[:,v]
    c = np.hstack((r-s@t,s@boundary))
    h = np.vstack((lift,z@t@lift))
    rem = choices[0] @ d
    cyc = np.eye(m)-rem
    assert not np.any(dx @ lift @ cyc)
    assert not np.any(d @ c)
    assert np.array_equal(c @ h @ cyc,cyc)
    # Use one actual edge per port, with zero or more tree edges to its root.
    attach = [rng.randint(0,2) for _ in range(len(ports))]
    arms = np.zeros((sum(attach),len(ports)))
    k = 0
    for col,count in enumerate(attach):
        arms[k:k+count,col] = 1
        k += count
    rooted = arms @ dx[:,:m]
    up = np.vstack((np.eye(m),rooted))
    keep = np.vstack((rem,rooted@(rem-np.eye(m))))
    raw = np.eye(up.shape[0],m)
    assert np.array_equal(raw-keep,up @ c @ h @ cyc)
    assert not np.any(keep[:m][~np.any(choices[0],axis=1)])
    vals = np.linalg.eigvalsh(c @ c.T)
    low = vals[n-1]
    bound = np.abs(h).sum(1).max()*np.abs(h).sum(0).max()
    assert low*bound >= 1-1e-8
    return q, len(xe), c.shape[1], np.count_nonzero((s @ boundary).any(axis=0)), low


for n in (6,9,12):
    edges = [(i,(i+1)%n) for i in range(n)] + [(0,i) for i in range(1,n)]
    edges += [tuple(rng.sample(range(n),2)) for _ in range(n//2)]
    runs = [trial(n,edges) for _ in range(5)]
    print("vertices", n, "edges", len(edges), "cube dimension", runs[0][0],
          "records", runs[0][2], "min nonzero square columns", min(r[3] for r in runs),
          "min positive eigenvalue %.6f" % min(r[4] for r in runs))
print("cube identity, port balance, cycle reconstruction, retained edges and spectral checks passed")
