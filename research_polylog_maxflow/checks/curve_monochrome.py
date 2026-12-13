"""Project random edges to colors, then extract disjoint physical trees."""
from collections import defaultdict
from curve_suffix import old_trees,public_rows,finish_groups


def schedule(bits,h):
    # The last step can resolve twice as many bits by allowing collisions.
    assert 1<=h<=bits
    w = (bits+h)//(h+1)
    last = min(2*w,bits-h+1)
    remaining = bits-last
    digits = [remaining*(j+1)//(h-1)-remaining*j//(h-1) for j in range(h-1)]
    assert all(1<=x<=w for x in digits)
    return [1<<x for x in digits+[last]]


def quotas(fans,blocks,batch,slack):
    # slack is an integer denominator, at least 1.
    assert slack>=1
    z = [blocks*batch]
    for _ in fans[:-1]:
        t = z[-1]
        z.append(2*t+(2*t+slack-1)//slack)
    return z[::-1]


def parameters(n,bits,h):
    a = (n+1).bit_length()
    fans = schedule(bits,h)
    width = 1<<((bits+h)//(h+1))
    blocks = 256*a
    return fans,blocks,64*width*h*h,h,32*a


def reverse(p):
    return tuple(-j for j in p[::-1])


def merge(left,right):
    x,y,p = left
    z,v,q = right
    assert x==z
    return y,v,reverse(p)+q


def request_step(rows,n,child,count,rng):
    # Read x and the child index of y. Never inspect the position inside it.
    bins = defaultdict(list)
    for x,y,p in rows:
        bins[x,y//child].append((x,y,p))
    ans = []
    for j in range(n//child):
        for _ in range(count*child):
            x = rng.randrange(n)
            pool = bins[x,j]
            if len(pool)<2:
                return None
            ans.append(merge(pool.pop(),pool.pop()))
    return ans


def collide(rows,n,child,blocks,batch,degree,rng):
    # One random subset of up to s distinct midpoints per color and block.
    result = [[] for _ in range(n//child)]
    assert len(rows)==n*blocks*batch
    for b in range(blocks):
        bins = defaultdict(list)
        for i in range(b*n*batch,(b+1)*n*batch):
            x,y,p = rows[i]
            bins[x,y//child].append((x,y,p))
        available = defaultdict(list)
        for x,j in bins:
            if len(bins[x,j])>=2:
                available[j].append(x)
        for j,xs in available.items():
            take = min(child,len(xs),degree*child-len(result[j]))
            for x in rng.sample(xs,take):
                a = bins[x,j]
                result[j].append(merge(a[0],a[1]))
    if any(len(group)!=degree*child for group in result):
        return None
    return result


def project(rows,s,rng,settings):
    """Terminal indices are consecutive, s per color. Paths have signed edge IDs."""
    fans,blocks,batch,slack,degree = settings
    t = quotas(fans,blocks,batch,slack)
    width = s
    for r in fans:
        width *= r
    assert len(rows)==width*t[0]
    groups = [rows]
    for r,count in zip(fans[:-1],t[1:]):
        child = width//r
        out = []
        for j,group in enumerate(groups):
            offset = j*width
            local = ((x-offset,y-offset,p) for x,y,p in group)
            merged = request_step(local,width,child,count,rng)
            if merged is None:
                return None
            merged = [(x+offset,y+offset,p) for x,y,p in merged]
            out.extend(merged[i:i+count*child] for i in range(0,len(merged),count*child))
        width,groups = child,out
    result = []
    for j,group in enumerate(groups):
        offset = j*width
        local = [(x-offset,y-offset,p) for x,y,p in group]
        part = collide(local,width,s,blocks,batch,degree,rng)
        if part is None:
            return None
        result.extend([[(x+offset,y+offset,p) for x,y,p in color] for color in part])
    return result


def walk_rows(n,old,terminals,count,length,rng):
    """Symmetric lazy chain on [0,n), real edge IDs index the whole old pool."""
    adj = [[] for _ in range(n)]
    for i,(x,y) in enumerate(old,1):
        if x<n and y<n and x!=y:
            adj[x].append((y,i))
            adj[y].append((x,-i))
    bound = max(1,2*max(map(len,adj)))
    pos = {x:i for i,x in enumerate(terminals)}
    assert len(pos)==len(terminals)
    needed = count*len(terminals)
    rows = []
    for _ in range(4*count*n):
        i = rng.randrange(len(terminals))
        x = terminals[i]
        path = []
        for _ in range(length):
            j = rng.randrange(bound)
            if j<len(adj[x]):
                x,e = adj[x][j]
                path.append(e)
        if x in pos:
            rows.append((i,pos[x],tuple(path)))
            if len(rows)==needed:
                return rows
    return None


def split(groups,u):
    # Disjoint connected pieces in BFS trees. A piece contributes u marks.
    parts = []
    for color in groups:
        adj = defaultdict(list)
        for x,y,p in color:
            adj[x].append((y,p))
            adj[y].append((x,reverse(p)))
        seen = set()
        for start in adj:
            if start in seen:
                continue
            seen.add(start)
            children = defaultdict(list)
            order = [start]
            for x in order:
                for y,p in adj[x]:
                    if y not in seen:
                        order.append(y)
                        seen.add(y)
                        children[x].append((y,p))
            rem = {}
            for x in reversed(order):
                labels,paths = [x],[]
                for y,p in children[x]:
                    if y in rem:
                        nodes,links = rem.pop(y)
                        labels.extend(nodes)
                        paths.append(p)
                        paths.extend(links)
                if len(labels)>=u:
                    parts.append((x,labels[:u],paths))
                else:
                    rem[x] = labels,paths
    return parts


def extract(old,terminals,groups,u,rng,rate,radius):
    parts = split(groups,u)
    active = [i for i in range(len(parts)) if not rng.randrange(rate)]
    owner = {}
    def occurrences(i):
        for path in parts[i][2]:
            for e in path:
                yield abs(e)-1
    for i in active:
        for e in occurrences(i):
            for v in old[e]:
                if owner.setdefault(v,i)!=i:
                    owner[v] = -1
    parent,kept = {},[]
    for i in active:
        root,marks,_ = parts[i]
        root = terminals[root]
        if owner.get(root)!=i:
            continue
        adj = defaultdict(list)
        for e in occurrences(i):
            x,y = old[e]
            if owner[x]==owner[y]==i:
                adj[x].append((y,e,-1))
                adj[y].append((x,e,1))
        parent[root] = None
        queue = [(root,0)]
        for x,h in queue:
            if h<radius:
                for y,e,s in adj[x]:
                    if y not in parent:
                        parent[y] = x,e,s
                        queue.append((y,h+1))
        good = [z for z in marks if terminals[z] in parent and owner.get(terminals[z])==i]
        if len(good)*2>=u:
            kept.append(good)
    return parent,kept,len(parts)


def solve(n,pairs,half,u,rng,settings,length,rate,radius):
    fans,blocks,batch,slack,degree = settings
    g = 1
    for r in fans:
        g *= r
    assert 2<=g<=n//(8*u**3)
    old = pairs[:half]
    tree = old_trees(old,n//2,n,u,g*u*u)
    if tree is None:
        return [],{}
    right,parent = tree
    s = u**3//2
    m = g*u**3
    bins = [[] for _ in range(g)]
    for x,c,e in public_rows(pairs[half:],half,range(m),right,u):
        if len(bins[c])<s:
            bins[c].append((x,e))
    terminals,ids = [],[]
    for c,group in enumerate(bins):
        if len(group)<s:
            group = [(m+c*s+j,None) for j in range(s)]
        for x,e in group:
            terminals.append(x)
            ids.append(e)
    amount = quotas(fans,blocks,batch,slack)[0]
    rows = walk_rows(n//2,old,terminals,amount,length,rng)
    if rows is None:
        return [],{}
    groups = project(rows,s,rng,settings)
    if groups is None:
        return [],{}
    up,kept,size = extract(old,terminals,groups,u,rng,rate,radius)
    parent.update(up)
    records = [[ids[j] for j in group] for group in kept if ids[group[0]] is not None]
    stats = (len(rows),sum(map(len,groups)),size,len(kept),len(records))
    return finish_groups(pairs,records,right,parent),stats
