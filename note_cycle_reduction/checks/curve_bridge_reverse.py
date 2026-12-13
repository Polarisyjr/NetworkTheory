"""Extract short edge-disjoint cycles from sparse signed circulations."""


def extract(edges,cols,h):
    assert h >= 1
    used = set()
    result = []
    for c in cols:
        if not c:
            continue
        e = max(c,key=lambda i:abs(c[i]))
        mass = sum(abs(w) for i,w in c.items() if i in used)
        if h*(abs(c[e])-mass) <= sum(map(abs,c.values())):
            continue
        adj = {}
        for i,w in c.items():
            if not w or i in used:
                continue
            a,b,_ = edges[i]
            if w<0:
                a,b = b,a
            if i==e:
                goal,start = a,b
            else:
                adj.setdefault(a,[]).append((b,i))
        parent = {start:None}
        queue = [(start,0)]
        for x,d in queue:
            if goal in parent or d==h-1:
                break
            for y,i in adj.get(x,()):
                if y not in parent:
                    parent[y] = x,i
                    queue.append((y,d+1))
        assert goal in parent
        trail = []
        x = goal
        while x!=start:
            x,i = parent[x]
            trail.append(i)
        cycle = [e]+trail[::-1]
        result.append(cycle)
        used.update(cycle)
    return result
