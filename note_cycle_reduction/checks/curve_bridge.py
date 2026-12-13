"""Independent stationary walks, endpoint-only packing, and lifts."""
from collections import Counter,defaultdict


def draw(n,edges,amount,length,rng):
    adj = [[] for _ in range(n)]
    ports = []
    labels = [[] for _ in range(n)]
    for i,(u,v,_) in enumerate(edges):
        for x,y,s in ((u,v,1),(v,u,-1)):
            labels[x].append(len(ports))
            ports.append(x)
            adj[x].append((y,i,s))
    pairs,paths = [],[]
    for i in range(amount):
        a = rng.randrange(len(ports))
        u = ports[a]
        path = []
        for _ in range(length):
            if rng.getrandbits(1):
                u,e,s = rng.choice(adj[u])
                path.append((e,s))
        pairs.append((a,rng.choice(labels[u])))
        paths.append(path)
    return pairs,paths


def pack(ports,pairs,limit):
    """Test oracle only. Repeated BFS can take quadratic work."""
    adj = [set() for _ in range(ports)]
    for i,(u,v) in enumerate(pairs):
        adj[u].add((i,v,1))
        adj[v].add((i,u,-1))
    result = []
    for i,(u,v) in enumerate(pairs):
        if (i,v,1) not in adj[u]:
            continue
        adj[u].remove((i,v,1))
        adj[v].remove((i,u,-1))
        seen = {v:None}
        todo = [(v,1)]
        for x,k in todo:
            if u in seen or k==limit:
                break
            for e,y,s in sorted(adj[x]):
                if y not in seen:
                    seen[y] = (x,e,s)
                    todo.append((y,k+1))
        if u in seen:
            path = []
            while u!=v:
                x,e,s = seen[u]
                adj[x].remove((e,u,s))
                adj[u].remove((e,x,-s))
                path.append((e,s))
                u = x
            result.append([(i,1)]+path[::-1])
    return result


def lift(edges,paths,packing):
    cols = []
    used = set()
    for path in packing:
        c = Counter()
        balance = defaultdict(int)
        for j,k in path:
            assert j not in used
            used.add(j)
            for i,w in paths[j]:
                c[i] += w*k
                a,b,_ = edges[i]
                balance[a] += w*k
                balance[b] -= w*k
        assert not any(balance.values())
        cols.append({i:w for i,w in c.items() if w})
    return cols
