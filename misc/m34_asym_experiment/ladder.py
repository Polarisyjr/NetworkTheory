"""An actual sequence of costly steps, plus a second order that escapes this example."""
from collections import deque
from m34 import pack, check, order, solve, sweep
from bridge import series_oracle


def ladder(k):
    # Vertex 1+i is the end of path i. Unit private paths have lengths 1+3i.
    edges = []
    nxt = k+1
    for i in range(k):
        path = [0]+list(range(nxt,nxt+3*i))+[1+i]
        edges.extend((u,v,1) for u,v in zip(path,path[1:]))
        nxt += 3*i
    for i in range(k-1):
        edges.extend([(1+i,2+i,k+1),(2+i,1+i,k+1)])
    edges.extend((i+1,nxt,1) for i in range(k))
    return nxt+1,edges


def suffix(n,edges):
    pred = [[] for _ in range(n)]
    for u,v,c in edges:
        if c and v and u != n-1:
            pred[v].append(u)
    dist = [None]*n
    dist[-1] = 0
    queue = deque([n-1])
    while queue:
        v = queue.popleft()
        if v == 0:
            continue
        for u in pred[v]:
            if dist[u] is None:
                dist[u] = dist[v]+1
                queue.append(u)
    dag = [(u,v,c if (dist[u] is not None and dist[v] is not None and
                      (u == 0 or dist[u] == dist[v]+1) and v) else 0) for u,v,c in edges]
    return dag


def two_orders(n,graph,H):
    edges = graph[:-1]
    dag = suffix(n,edges)
    best = series_oracle(n,graph,H)
    seq = order(n,dag)
    for rev in (False, True):
        x,_ = sweep(n,dag,seq,rev)
        value = check(n,edges,x)
        if value >= H and (best is None or value > best[-1]):
            best = pack(n,graph,x)
    return best


def double(k):
    n,edges = ladder(k)
    t = 2*n-2
    return t+1, edges+[(t-v,t-u,c) for u,v,c in edges]


def unpaired(n,graph,H):
    # Try just the unpaired arcs before doing any work on the full graph.
    pairs = {(u,v) for u,v,c in graph[:-1] if c}
    dag = [(u,v,0 if (v,u) in pairs else c) for u,v,c in graph[:-1]]
    seq = order(n,dag)
    x,_ = sweep(n,dag,seq)
    value = check(n,graph[:-1],x)
    return pack(n,graph,x) if value >= H else two_orders(n,graph,H)


def demo():
    for k in (4,8,16,32):
        n,edges = ladder(k)
        a,sa = solve(n,edges,series_oracle)
        b,sb = solve(n,edges,two_orders)
        assert a and b and a[0]==b[0]==k
        assert sa['steps']==k and sb['steps']==1
        print('ladder', k, 'arcs',len(edges),'accepted steps',
              sa['steps'],sb['steps'],'calls',sa['calls'],sb['calls'])


    for k in (4,8,16,32):
        n,edges = double(k)
        a,sa = solve(n,edges,two_orders)
        b,sb = solve(n,edges,unpaired)
        print('double', k, 'arcs',len(edges),'accepted steps',
              sa['steps'],sb['steps'],'calls',sa['calls'],sb['calls'])
        assert a and b and a[0]==b[0]==k
        assert sa['steps']==k and sb['steps']==1


if __name__ == '__main__':
    demo()
