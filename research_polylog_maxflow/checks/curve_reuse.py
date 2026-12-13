"""Same-color paths with one shared interior and fresh boundary layers."""
from collections import Counter, defaultdict
from curve_block_stream import TooWide, capped, extend, flatten, join
from curve_monochrome import extract
from curve_suffix import old_trees, public_rows, finish_groups


def plan(bits,h):
    assert h>=3
    w = (bits+h)//(h+1)
    extra = w*(h+1)-bits
    cuts = [i*w for i in range(h)]+[bits]
    cuts[-2] += extra
    assert cuts==sorted(cuts)
    return w,cuts


def stream(n,pairs,layers,w,cuts,shift,stats,cap=2):
    """Terminal color is vertex modulo G. Omit both private coordinates."""
    g = 1<<cuts[-1]
    assert n%g==0 and len(layers)==w<<(len(cuts)-1)
    stacks = []
    limit = cap*n
    stats.update(peak=0,rows=0,found=0)
    for j in range(len(layers)//w):
        stack = []
        for i in (reversed(range(j*w,(j+1)*w)) if j%2 else range(j*w,(j+1)*w)):
            adj = defaultdict(list)
            for e in layers[i]:
                x,y = pairs[e]
                if i==0:
                    x = (x%g)^shift
                if i==len(layers)-1:
                    y = (y%g)^shift
                if j%2:
                    x,y = y,x
                adj[x].append((y,e))
            stack.append(adj)
        stacks.append(stack)
    for bucket in range(1<<w):
        tables = []
        for j,stack in enumerate(stacks):
            # The two extreme blocks start at a color, not a full vertex.
            bound = g if j in (0,len(stacks)-1) else n
            rows = ((v,v,None) for v in range(bucket,bound,1<<w))
            for adj in stack:
                rows = capped(extend(rows,adj,j%2),limit,stats)
            tables.append(rows)
        for c in cuts[1:-1]:
            tables = [capped(join(a,b,c),limit,stats)
                      for a,b in zip(tables[::2],tables[1::2])]
        for x,y,tree in join(*tables,cuts[-1]):
            assert x==y
            if stats['found']>=limit:
                raise TooWide
            stats['found'] += 1
            yield x^shift,tuple(flatten(tree))


def choose(paths,bound):
    used = Counter()
    for c,path in paths:
        if used[path[0]] or used[path[-1]] or any(used[e]>=bound for e in path[1:-1]):
            continue
        used.update(path)
        yield c,path


def sample(n,pairs,bits,h,shifts,degree,cap=2,partial=False):
    """First k-2 layers are shared. Next two layers per round are private."""
    w,cuts = plan(bits,h)
    k = w<<h
    g = 1<<bits
    s = n//g
    target = degree*s
    assert n==s*g and len(pairs)==2*n*(k-2+2*len(shifts))
    layers = [range(j,j+2*n) for j in range(0,len(pairs),2*n)]
    refs = [[] for _ in range(g)]
    stats = []

    def scan(j,info):
        shift = shifts[j]
        i = k-2+2*j
        order = [layers[i]]+layers[:k-2]+[layers[i+1]]
        return choose(stream(n,pairs,order,w,cuts,shift,info,cap),k*k)

    for j in range(len(shifts)):
        info = {}
        stats.append(info)
        try:
            selected = [c for c,path in scan(j,info)]
        except TooWide:
            info['overflow'] = True
            continue
        info['chosen'] = len(selected)
        for rank,c in enumerate(selected):
            if len(refs[c])<target:
                refs[c].append((j,rank))
        if all(len(group)==target for group in refs):
            break
    if not partial and any(len(group)<target for group in refs):
        return None,stats

    # Replay in original order. Only requested output paths are materialized.
    want = defaultdict(dict)
    for c,group in enumerate(refs):
        if len(group)==target:
            for j,rank in group:
                want[j][rank] = c
    paths = [[] for _ in range(g)]
    for j in sorted(want):
        for rank,(c,path) in enumerate(scan(j,{})):
            if rank in want[j]:
                assert want[j][rank]==c
                paths[c].append(path)
    return paths,stats


def shallow(groups,s,rng,threshold=1<<18):
    # Keep one bounded-radius BFS tree per successful color.
    g = len(groups)
    trees = []
    # Use a guaranteed upper bound on twice log_{5/4} s plus 2.
    radius = 8*s.bit_length()+2
    for c,group in enumerate(groups):
        if not group:
            trees.append([])
            continue
        adj = defaultdict(list)
        for x,y,p in group:
            adj[x].append((y,p))
            adj[y].append((x,tuple(-e for e in reversed(p))))
        root = c+g*rng.randrange(s)
        seen = {root}
        tree = []
        queue = [(root,0)]
        for x,d in queue:
            if d==radius or len(adj[x])>threshold:
                continue
            for y,p in adj[x]:
                if y not in seen and len(adj[y])<=threshold:
                    seen.add(y)
                    queue.append((y,d+1))
                    tree.append((x,y,p))
        trees.append(tree if 8*len(seen)>=7*s else [])
    return trees


def reveal(pairs,paths,ids):
    return [[(pairs[p[0]][0],pairs[p[-1]][1],tuple(ids[e]+1 for e in p))
             for p in group] for group in paths]


def solve(n,pairs,half,u,bits,h,shifts,degree,rng,rate,radius,cap=2,few=False):
    g = 1<<bits
    s = u**3//2
    m = g*u**3
    assert m<=n//8
    old = pairs[:half]
    tree = old_trees(old,n//2,n,u,g*u*u)
    if tree is None:
        return [],{}
    right,parent = tree
    bins = [[] for _ in range(g)]
    for x,c,e in public_rows(pairs[half:],half,range(m),right,u):
        if len(bins[c])<s:
            bins[c].append((x,e))
    for c,group in enumerate(bins):
        if len(group)<s:
            bins[c] = [(m+c*s+j,None) for j in range(s)]
    terminals,ids = zip(*(bins[c][j] for j in range(s) for c in range(g)))
    pos = {x:i for i,x in enumerate(terminals)}
    w,_ = plan(bits,h)
    need = 2*g*s*((w<<h)-2+2*len(shifts))
    rows,original = [],[]
    for e,(x,y) in enumerate(old):
        if x in pos and y in pos:
            rows.append((pos[x],pos[y]))
            original.append(e)
            if len(rows)==need:
                break
    if len(rows)<need:
        return [],{'short':len(rows)}
    paths,stats = sample(g*s,rows,bits,h,shifts,degree,cap,few)
    if paths is None:
        return [],{'rounds':len(stats)}
    groups = reveal(rows,paths,original)
    if few:
        groups = shallow(groups,s,rng)
    up,kept,size = extract(old,terminals,groups,u,rng,rate,radius)
    parent.update(up)
    records = [[ids[j] for j in group] for group in kept if ids[group[0]] is not None]
    return finish_groups(pairs,records,right,parent),(need,len(stats),size,len(kept),len(records))
