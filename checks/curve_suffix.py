"""Forest packing with the second endpoint still uniform in a public cell."""
from collections import defaultdict
from curve_requests import route


def weighted_cut(parent,weight,cap):
    # Parent IDs are smaller than child IDs. Isolate a selected vertex, and
    # discard its incident chords as well as its incident forest edges.
    tail = list(weight)
    cut = set()
    for v in reversed(range(len(parent))):
        if tail[v]>cap:
            cut.add(v)
        elif parent[v] is not None:
            assert parent[v]<v
            tail[parent[v]] += tail[v]
    return cut


def old_trees(old,lo,hi,u,count):
    adj = defaultdict(list)
    for e,(x,y) in enumerate(old):
        if lo<=x<hi and lo<=y<hi:
            adj[x].append((e,y))
    label,parent = {},{}
    root = lo
    for i in range(count):
        while root in label:
            root += 1
        if root>=hi:
            return None
        label[root] = i
        parent[root] = None
        nodes = [root]
        for j in range(1,u):
            x = nodes[(j-1)//2]
            while adj[x]:
                e,y = adj[x].pop()
                if y not in label:
                    break
            else:
                return None
            nodes.append(y)
            label[y] = i
            parent[y] = (x,e,-1)
    return label,parent


def public_rows(chords,offset,left,right,u):
    # The only operation on a hidden head is to compute its public cell.
    seen = set()
    rows = []
    for i,(x,y) in enumerate(chords,offset):
        color = right[y]//(u*u) if y in right else None
        if x in left and color is not None and x not in seen:
            seen.add(x)
            rows.append((x,color,i))
    return rows


def paired(rows,left):
    wait = {}
    records = []
    for x,c,e in rows:
        i = left[x]
        if (i,c) in wait:
            records.append((i,c,wait.pop((i,c)),e))
        else:
            wait[i,c] = e
    return records


def binary_groups(rows,u):
    by_color = defaultdict(list)
    groups = []
    for x,c,e in rows:
        by_color[c].append((x,e))
        if len(by_color[c])==u:
            groups.append(by_color.pop(c))
    return groups


def link_groups(left_n,old,groups,rng,rate,settings=None):
    # Two disjoint pools for the two child indices. Requests in each pool
    # are a partial permutation fixed before routing.
    links = [dict() for _ in groups]
    for side in range(2):
        pool = [(e,(x,y)) for e,(x,y) in enumerate(old)
                if x<left_n and y<left_n and e%2==side]
        which = [(i,j) for i,g in enumerate(groups) for j in range(1,len(g))
                 if (j-1)%2==side]
        asks = [(groups[i][(j-1)//2][0],groups[i][j][0]) for i,j in which]
        if not asks:
            continue
        answers,_ = route(left_n,[p for e,p in pool],asks,rng,settings)
        if answers is None:
            return None
        for (i,j),answer in zip(which,answers):
            links[i][j] = [pool[a][0] for a in answer]
    return thin(old,groups,links,rng,rate)


def thin(old,groups,links,rng,rate):
    # Sample entire groups. Flag any vertex used by more than one live group.
    owner = {}
    active = [i for i in range(len(groups)) if not rng.randrange(rate)]
    for i in active:
        for route_ids in links[i].values():
            for e in route_ids:
                for x in old[e]:
                    if owner.setdefault(x,i)!=i:
                        owner[x] = -1
    parent,records = {},[]
    for i in active:
        adj = defaultdict(list)
        for path in links[i].values():
            for e in path:
                x,y = old[e]
                if owner[x]==owner[y]==i:
                    adj[x].append((y,e,-1))
                    adj[y].append((x,e,1))
        root = groups[i][0][0]
        if owner.get(root)!=i:
            continue
        cap = (len(groups[i]).bit_length()-1)*max(map(len,links[i].values()))
        queue = [(root,0)]
        parent[root] = None
        for x,h in queue:
            if h<cap:
                for y,e,s in adj[x]:
                    if y not in parent:
                        parent[y] = x,e,s
                        queue.append((y,h+1))
        kept = [e for x,e in groups[i] if x in parent and owner.get(x)==i]
        if 2*len(kept)>=len(groups[i]):
            records.append(kept)
    return parent,records


def tree_path(parent,x,y):
    left,at = [],{x:0}
    while parent[x] is not None:
        x,e,s = parent[x]
        left.append((e,s))
        at[x] = len(left)
    right = []
    while y not in at:
        y,e,s = parent[y]
        right.append((e,-s))
    return left[:at[y]]+right[::-1]


def finish_pairs(pairs,records,right,parent,rng):
    # A record uses two fresh edges with a common left tree. Their second
    # endpoints can be read only now. Pair matching ordered fine tree IDs.
    bins = defaultdict(list)
    for i,c,e,f in records:
        a,b = right[pairs[e][1]],right[pairs[f][1]]
        if a!=b:
            bins[a,b].append((i,e,f))
    used_l,used_r,out = set(),set(),[]
    order = list(bins.items())
    rng.shuffle(order)
    for (a,b),bucket in order:
        if len(bucket)!=2 or a in used_r or b in used_r:
            continue
        (i,e,f),(j,g,h) = bucket
        if i==j or i in used_l or j in used_l:
            continue
        used_l.update((i,j))
        used_r.update((a,b))
        x,y = pairs[e]
        z,w = pairs[f]
        X,Y = pairs[g]
        Z,W = pairs[h]
        out.append([(e,1)]+tree_path(parent,y,Y)+[(g,-1)]
                   +tree_path(parent,X,Z)+[(h,1)]+tree_path(parent,W,w)
                   +[(f,-1)]+tree_path(parent,z,x))
    return out


def finish_groups(pairs,records,right,parent):
    used = set()
    out = []
    for record in records:
        seen = {}
        for e in record:
            x,y = pairs[e]
            i = right[y]
            if i in seen and i not in used:
                f = seen[i]
                z,w = pairs[f]
                out.append([(e,1)]+tree_path(parent,y,w)+[(f,-1)]
                           +tree_path(parent,z,x))
                used.add(i)
                break
            seen[i] = e
    return out


def solve(n,pairs,half,u,mode,rng,rate=1,settings=None):
    g = n//(8*u**3)
    assert u>=4 and g>=1 and mode in ('pair','group')
    old = pairs[:half]
    trees = old_trees(old,n//2,n,u,g*u*u)
    if trees is None:
        return [],{}
    right,parent = trees
    if mode=='pair':
        trees = old_trees(old,0,n//2,u,g*u*u)
        if trees is None:
            return [],{}
        left,up = trees
    else:
        left = range(g*u**3)
    rows = public_rows(pairs[half:],half,left,right,u)
    if mode=='pair':
        records = paired(rows,left)
    else:
        groups = binary_groups(rows,u)
        ans = link_groups(n//2,old,groups,rng,rate,settings)
        if ans is None:
            return [],{}
        up,records = ans
    stats = dict(colors=g,rows=len(rows),records=len(records))
    parent.update(up)
    if mode=='pair':
        return finish_pairs(pairs,records,right,parent,rng),stats
    return finish_groups(pairs,records,right,parent),stats


def advised(n,old,starts,coarse,hints,width,limit):
    """Only read offsets of a specified prefix of new edges. BFS is for existence."""
    adj = defaultdict(list)
    for e,(x,y) in enumerate(old):
        adj[x].append((y,e,-1))
        adj[y].append((x,e,1))
    used = set()
    out = []
    for j,hint in enumerate(hints):
        x = starts[j]
        y = coarse[j]*width+hint
        assert 0<=y<n
        if x in used or y in used:
            continue
        parent = {x:None}
        queue = [(x,0)]
        for z,h in queue:
            if y in parent:
                break
            if h<limit:
                for v,e,s in adj[z]:
                    if v not in used and v not in parent:
                        parent[v] = z,e,s
                        queue.append((v,h+1))
        if y in parent:
            c = [(len(old)+j,1)]+tree_path(parent,y,x)
            out.append(c)
            used.add(x)
            while y!=x:
                used.add(y)
                y = parent[y][0]
    return out
