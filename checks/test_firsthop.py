"""M135. Run the actual cone oracle and all rounded MWU updates on a small core."""
from cones import cones, loads, parameters
from test_parallel import run


def exercise(d, r, divisor):
    G, demand = run(d, r, instance=True)
    ids = list(G)
    E = list(G.values())
    n = max(max(a, b) for a, b, _ in E)+1
    p = len(ids)
    j = p//divisor
    _, _, P = parameters(n, E)
    T = (P*p+j-1)//j
    h = (2*p-1).bit_length()
    rounds = 1 << (((T*h+P-1)//P)-1).bit_length()
    B = 4*d+6
    assert 4*h*(B+1) <= P and rounds*(2*B+2) <= T
    w = [T]*p
    cap = {}
    for a, b, c in E:
        cap[a, b] = max(c, cap.get((a, b), 0))
    highest = 0
    maxcap = max(c for a,b,c in E)
    for i in range(rounds):
        tree, _ = cones(n, E, w)
        load = loads(n, E, tree)
        assert len(tree) == n-1
        adj = [[] for _ in range(n)]
        W = sum(w)
        assert sum((p*w[e]+W)*load[e]*(maxcap//E[e][2])
                   for e in tree) <= P*W*p*maxcap
        for e in tree:
            a, b, c = E[e]
            assert cap[a, b] == c
            if 0 in (a, b):
                assert ids[e][0] == 0
            adj[a].append((b, e))
            adj[b].append((a, e))
            highest = max(highest, (load[e]+c-1)//c)
            assert load[e] <= B*c < T*c
            den = T*c
            w[e] += (w[e]*load[e]+den-1)//den
        assert max(w) <= T+(i+1)*(2*B+2) <= 2*T
        parent, bfs = {0: None}, [0]
        for v in bfs:
            for u, e in adj[v]:
                if u not in parent:
                    bfs.append(u)
                    parent[u] = v, e
        v = 1
        while parent[v][0] != 0:
            v = parent[v][0]
        assert (4*d+6)*demand > 2*load[parent[v][1]]
    print('depth', d, 'branches', r, 'rounds', rounds, 'max ceil load ratio', highest)


for branches, divisor in ((8, 2), (8, 4), (16, 2)):
    exercise(8, branches, divisor)
