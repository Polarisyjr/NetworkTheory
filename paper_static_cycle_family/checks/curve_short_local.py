"""Small exact tests of the reduction. BFS tables here need not have low load."""
from collections import Counter, defaultdict, deque
from heapq import heappop, heappush
from random import Random
from curve_broken_cycles import cycles, flow
from curve_cycle_chain import adjacency, add, check, ends, length, rev, shortest

rng = Random(7123)


def partition(g,r):
    adj = adjacency(g,g)
    q = []
    for x in adj:
        k = 0
        while rng.randrange(32) and k<800:
            k += 1
        heappush(q,(-r*k,x,x,0))
    owner,trees = {},defaultdict(set)
    while q:
        d,c,x,j = heappop(q)
        if x in owner:
            continue
        owner[x] = c
        if j:
            trees[c].add(abs(j))
        for i in adj[x]:
            heappush(q,(d+8*g[abs(i)][2],c,ends(g,i)[1],i))
    return owner,trees


def expand(lift,w):
    return [j for i in w for j in (lift[i] if i>0 else rev(lift[-i]))]


def same(x,y):
    assert all(x[i]==y[i] for i in set(x)|set(y))


def shortcuts(g,tree,X,lift,scale):
    adj = adjacency(g,tree)
    first,visit = {},[]
    def dfs(x,parent):
        first[x] = len(visit)
        visit.append(x)
        for i in adj[x]:
            if abs(i)!=parent:
                dfs(ends(g,i)[1],abs(i))
                visit.append(x)
    dfs(min(adj),0)
    intervals,uses = {},Counter()
    def build(a,b,h):
        u,v = visit[a],visit[b]
        intervals[a,b] = []
        if u!=v:
            w = shortest(adj,g,u,v)
            assert length(g,w)<=200*scale
            i = len(X)+1
            X[i],lift[i],intervals[a,b] = (u,v,1),w,[i]
            uses.update((h,abs(e)) for e in w)
        if b-a>1:
            mid = (a+b)//2
            build(a,mid,h+1)
            build(mid,b,h+1)
    n = len(visit)-1
    build(0,n,0)
    assert max(uses.values())<=2
    def query(a,b,l=0,r=n):
        if a>=r or b<=l:
            return []
        if a<=l and r<=b:
            return intervals[l,r]
        mid = (l+r)//2
        return query(a,b,l,mid)+query(a,b,mid,r)
    for u in adj:
        for v in adj:
            a,b = first[u],first[v]
            w = query(a,b) if a<=b else rev(query(b,a))
            check(X,w,u,v)
            same(flow(expand(lift,w)),flow(shortest(adj,g,u,v)))
            yield (u,v),w


def ports(X,lift):
    z,project,leaf = {},{},{}
    def build(ids):
        x = len(nodes)
        nodes.append(x)
        if len(ids)==1:
            leaf[ids[0]] = x
        else:
            k = len(ids)//2
            for half in (ids[:k],ids[k:]):
                v = build(half)
                i = len(z)+1
                z[i],project[i] = (x,v,1),[]
        return x
    nodes = []
    for ids in adjacency(X,X).values():
        build(ids)
    tree = adjacency(z,z)
    edge = {}
    for j in X:
        i = len(z)+1
        z[i],project[i] = (leaf[j],leaf[-j],1),lift[j]
        edge[j],edge[-j] = i,-i
    assert max(map(len,adjacency(z,z).values()))<=3
    assert len(set(frozenset((a,b)) for a,b,l in z.values()))==len(z)
    def walk(w):
        out = []
        for k,j in enumerate(w):
            out.append(edge[j])
            out.extend(shortest(tree,z,leaf[-j],leaf[w[(k+1)%len(w)]]))
        if w:
            check(z,out,leaf[w[0]],leaf[w[0]])
        same(flow(expand(project,out)),flow(expand(lift,w)))
        return out
    return z,project,walk


def local(z,project,H):
    owners,_ = partition(z,H)
    blocks = defaultdict(set)
    for i,(u,v,l) in z.items():
        if owners[u]==owners[v]:
            blocks[owners[u]].add(i)
    table = {}
    for root,edges in blocks.items():
        adj = adjacency(z,edges)
        q,seen,tree = deque([root]),{root},set()
        while q:
            x = q.popleft()
            for j in adj[x]:
                v = ends(z,j)[1]
                if v not in seen:
                    seen.add(v)
                    tree.add(abs(j))
                    q.append(v)
        assert seen==set(adj)
        t = adjacency(z,tree)
        for i in edges-tree:
            u,v,_ = z[i]
            table[i] = [i]+shortest(t,z,v,u)
    return owners,table


def trial(g):
    adj = adjacency(g,g)
    simple = list(cycles(g))
    X,lift = {},{}
    by_scale = defaultdict(list)
    def split(k,w,top=False):
        r = 1<<(length(g,w)-1).bit_length()
        u,v = ends(g,w[0])[0],ends(g,w[-1])[1]
        if len(w)==1:
            sub = [raw[w[0]]]
        else:
            mid = len(w)//2
            sub = split(k,w[:mid])+split(k,w[mid:])
        path = [] if top else paths[r][u,v]
        by_scale[r].append((k,sub+rev(path)))
        return path
    raw,paths,graphs = {},{},{}
    for j,(a,b,l) in g.items():
        raw[j],raw[-j] = j,-j
        X[j],lift[j] = (a,b,1),[j]
    pairs = {(u,v):length(g,shortest(adj,g,u,v)) for u in adj for v in adj}
    for b in range((sum(e[2] for e in g.values())-1).bit_length()+1):
        r = 2**b
        paths[r] = {}
        for _ in range(100):
            owner,trees = partition(g,r)
            for tree in trees.values():
                paths[r].update(shortcuts(g,tree,X,lift,r))
            if all(u==v or d>r or (u,v) in paths[r] for (u,v),d in pairs.items()):
                break
        else:
            raise AssertionError('pair cover')
        graphs[r] = {i:e for i,e in X.items() if i not in g or g[i][2]<=r}
    for k,w in enumerate(simple):
        split(k,w,True)
    restored = [Counter() for _ in simple]
    charged = [0]*len(simple)
    loads,physical = Counter(),Counter()
    segments = longest = 0
    for r,graph in graphs.items():
        if not graph:
            continue
        z,project,walk = ports(graph,lift)
        pending = [(k,walk(w)) for k,w in by_scale[r] if w]
        H = max([len(w) for k,w in pending]+[1])
        longest = max(longest,H)
        for _ in range(60):
            owner,table = local(z,project,H)
            usage = Counter(abs(i) for w in table.values() for i in w)
            for i,w in project.items():
                for j in w:
                    loads[abs(j)] += usage[i]
            for w in table.values():
                physical.update(map(abs,expand(project,w)))
            todo = []
            for k,w in pending:
                if len({owner[ends(z,i)[0]] for i in w})>1:
                    todo.append((k,w))
                    continue
                segments += 1
                x,out = flow(w),Counter()
                for i,a in x.items():
                    if i in table and a:
                        add(out,table[i],a)
                        lifted = expand(project,table[i])
                        add(restored[k],lifted,a)
                        charged[k] += length(g,lifted)*abs(a)
                same(x,out)
            pending = todo
            if not pending:
                break
        assert not pending
    same(loads,physical)
    for k,w in enumerate(simple):
        same(restored[k],flow(w))
        assert charged[k]>=length(g,w)
    print('cycles',len(simple),'segments',segments,'max local steps',longest,
          'BFS table peak physical load',max(physical.values()))


if __name__=='__main__':
    cube = [(i,i+j) for i in range(8) for j in (1,2,4) if not i&j]
    for edges,limit in [(cube,1),(cube,100),(cube+[(1,0),(0,7)],512)]:
        trial({i:(u,v,rng.randint(1,limit)) for i,(u,v) in enumerate(edges,1)})
    print('tree intervals, port projection, BFS coefficients and signed lifting passed')
