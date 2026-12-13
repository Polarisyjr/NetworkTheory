"""Many centers on disjoint interiors. Candidate and structural control cases."""
from m34 import check, solve
from center import via_center, center_oracle


def by_component(n, graph, H):
    edges = graph[:-1]
    adj = [[] for _ in range(n)]
    for i,(u,v,c) in enumerate(edges):
        if c and u and v != n-1 and u != n-1 and v:
            adj[u].append(v)
            adj[v].append(u)
    label = [-1]*n
    groups = []
    for root in range(1,n-1):
        if label[root] != -1:
            continue
        vertices = [root]
        label[root] = len(groups)
        for u in vertices:
            for v in adj[u]:
                if label[v] == -1:
                    label[v] = len(groups)
                    vertices.append(v)
        groups.append((vertices,[]))
    out = [0]*len(edges)
    total = 0
    K = graph[-1][2]
    for i,(u,v,c) in enumerate(edges):
        if not c or v == 0 or u == n-1:
            continue
        if u == 0 and v == n-1:
            out[i] = min(K-total,c)
            total += out[i]
        else:
            groups[label[u or v]][1].append(i)
    for vs,ids in groups:
        if total == K:
            break
        if not ids:
            continue
        rank = {v:i for i,v in enumerate([0]+vs+[n-1])}
        small = [(rank[edges[i][0]],rank[edges[i][1]],edges[i][2]) for i in ids]
        size = len(vs)+2
        x = via_center(size,small+[(size-1,0,K-total)],1)
        if x is None:
            continue
        for i,z in zip(ids,x):
            out[i] = z
        total += x[-1]
    assert check(n,edges,out)==total
    return out+[total] if total>=H else None


def parallel_oracle(n,graph,H):
    x = by_component(n,graph,H)
    return x if x is not None else center_oracle(n,graph,H)


def copies(k, linked=False):
    from stress import paired
    n,ed = paired(k,True)
    t = 1+k*(n-2)
    all_edges = []
    for j in range(k):
        def v(i):
            return 0 if not i else t if i == n-1 else i+j*(n-2)
        # Each accepted integer step adds at least one and changes a physical
        # arc by at most the initial scale k^2. Horizontal links never vanish.
        all_edges.extend((v(a),v(b),k**4+1 if c>1 else c) for a,b,c in ed)
        if linked and j:
            center = v((n-1)//2)
            other = center-(n-2)
            all_edges.extend([(center,other,1),(other,center,1)])
    return t+1,all_edges


def run():
    from random import Random
    from test_m34 import cut
    rng = Random(340031)
    solved = 0
    for _ in range(180):
        n = rng.randrange(2,9)
        edges = [(rng.randrange(n),rng.randrange(n),rng.randrange(10))
                 for _ in range(rng.randrange(1,22))]
        result,_ = solve(n,edges,parallel_oracle)
        if result:
            assert result[0] == cut(n,edges)
            solved += 1
    print('parallel checked',solved,'of 180')
    for k in (2,4,8):
        n,ed = copies(k)
        a,sa = solve(n,ed,center_oracle)
        b,sb = solve(n,ed,parallel_oracle)
        assert a and b and a[0]==b[0]==k*k
        assert sa['steps'] >= k and sb['steps'] == 1
        print('copies',k,'arcs',len(ed),'flow',b[0],'steps',sa['steps'],sb['steps'])


    for k in (2,4,8):
        n,ed = copies(k,linked=True)
        result,stats = solve(n,ed,parallel_oracle)
        assert result and result[0] == k*k
        assert (k+4)*stats['steps'] >= k*k
        print('linked',k,'arcs',len(ed),'flow',result[0],'steps',stats['steps'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
