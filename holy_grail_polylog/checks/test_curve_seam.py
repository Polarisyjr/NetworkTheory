"""Compare the shared seam index with literal expansion and all pairs."""
from itertools import combinations
from random import Random
from curve_seam import Reduced,reverse,fold_records,unpack,Windows,independent,forest_pack
from curve_fold import circle


def free(path):
    out = []
    for e in path:
        if out and out[-1]==-e:
            out.pop()
        else:
            out.append(e)
    return tuple(out)


def validate(arms,vertex):
    chosen = arms.pack(vertex)
    used = set()

    def ids(path):
        if vertex:
            return {v for e in path for v in arms.ends(e)}
        return {abs(e) for e in path}

    for c in chosen:
        assert 1<=len(c)<=arms.limit
        assert len(set(map(abs,c)))==len(c)
        assert len({arms.ends(e)[0] for e in c})==len(c)
        assert all(arms.ends(c[i-1])[1]==arms.ends(e)[0] for i,e in enumerate(c))
        assert used.isdisjoint(ids(c))
        used.update(ids(c))
    assert all(ids([e]) & used for e in arms.loops)
    for bucket in arms.by_pair.values():
        clean = [p for p in bucket if ids(p).isdisjoint(used)]
        for p,q in combinations(clean,2):
            assert len(p)+len(q)>arms.limit
    return chosen


def literal():
    trials = records = count = 0
    for seed in range(40):
        rng = Random(seed)
        n = 7
        edges = [(i,(i+1)%n) for i in range(n)]
        edges.extend((rng.randrange(n),rng.randrange(n)) for _ in range(15))
        limit = rng.randrange(2,9)
        o = Reduced(edges,limit,seed)
        bank = [(x,y,o.leaf(i),(i,)) for i,(x,y) in enumerate(edges,1)]
        # Form a DAG on signed records, including joins with reverse copies.
        for _ in range(160):
            x,y,a,p = rng.choice(bank)
            if rng.randrange(2):
                x,y,a,p = y,x,-a,reverse(p)
            options = [(v,b,q) for u,v,b,q in bank if u==y]
            options.extend((u,-b,reverse(q)) for u,v,b,q in bank if v==y)
            z,b,q = rng.choice(options)
            c = o.join(a,b)
            w = free(p+q)
            assert o.length(c)==len(w) and o.first(c,len(w))==w
            assert o.first(-c,len(w))==reverse(w)
            bank.append((x,z,c,w))
        expected = set()
        loops = set()
        for _,_,_,w in bank:
            for i in range(len(w)):
                seen = {o.arms.ends(w[i])[0]}
                for j in range(i,min(len(w),i+limit-1)):
                    e = w[j]
                    a,b = o.arms.ends(e)
                    if i==j and a==b:
                        loops.add(abs(e))
                    if b in seen:
                        break
                    seen.add(b)
                    p = w[i:j+1]
                    expected.add(p if o.arms.ends(p[0])[0]<b else reverse(p))
        assert o.arms.loops==loops
        assert {z for paths in o.arms.by_pair.values() for z in paths}==expected
        for mode in (False,True):
            count += len(validate(o.arms,mode))
        records += len(bank)
        trials += 1
    print('literal trials, gates, selected in both modes',trials,records,count)


def long_seam():
    edges = [(0,1),(1,2),(0,2),(1,3),(3,4),(4,1)]
    o = Reduced(edges,3,17)
    a,b,c,x,y,z = map(o.leaf,range(1,7))
    u = o.chain([x,y,z])
    v = o.join(x,o.join(y,z))
    # Build the same huge word two ways, no handle equality.
    for _ in range(62):
        u = o.join(u,u)
    for _ in range(31):
        v = o.chain([v]*4)
    p = o.join(o.join(a,u),o.join(-v,b))
    assert o.first(p,10)==(1,2) and o.length(p)==2
    root = o.join(p,-c)
    assert o.first(root,10)==(1,2,-3)
    assert o.removed==6<<62
    assert len(validate(o.arms,False))==2
    print('hidden triangle, expanded, reduced, nodes',o.removed+3,o.length(root),len(o.parts)-1)


def crossings():
    # Four paths that never meet in a recorded join, including two sharing
    # their start and finish edges. A parallel pair is not a reversal.
    o = Reduced([(0,1),(1,2),(2,3),(1,4),(4,3),(3,5),(6,7),(6,7)],4)
    for path in [(1,2,3,6),(1,4,5,6),(7,),(8,)]:
        o.chain(map(o.leaf,path))
    assert sorted(map(len,validate(o.arms,False)))==[2,4]
    print('unpaired intervals and parallel edges',2)


def verify_windows(w,vertex):
    cycles = w.pack(vertex)
    taken = set()
    def ends(e):
        a,b = w.edges[abs(e)-1]
        return (a,b) if e>0 else (b,a)
    def ids(e):
        return set(ends(e)) if vertex else {abs(e)}
    for c in cycles:
        assert 1<=len(c)<=2*w.width
        assert len(set(map(abs,c)))==len(c)
        assert len({ends(e)[0] for e in c})==len(c)
        assert all(ends(c[i-1])[1]==ends(e)[0] for i,e in enumerate(c))
        assert all(taken.isdisjoint(ids(e)) for e in c)
        for e in c:
            taken.update(ids(e))
    # Enumerate simple paths on the surviving support, independent of the packer.
    by_pair = {}
    for bag in w.bags:
        adj = {}
        for e in bag:
            if not taken.isdisjoint(ids(e)):
                continue
            x,y = ends(e)
            adj.setdefault(x,[]).append((e,y))
            adj.setdefault(y,[]).append((-e,x))
        for x in adj:
            todo = [(x,(),{x})]
            while todo:
                u,p,seen = todo.pop()
                for e,v in adj[u]:
                    if p and e==-p[-1]:
                        continue
                    assert v not in seen
                    q = p+(e,)
                    if x<v and len(q)<2*w.width:
                        for old in by_pair.get((x,v),set()):
                            assert q==old or len(old)+len(q)>2*w.width
                        by_pair.setdefault((x,v),set()).add(q)
                    todo.append((v,q,seen|{v}))
    return len(cycles)


def windows():
    total = checks = 0
    for seed in range(20):
        rng = Random(seed)
        n = 9
        edges = [(i,(i+1)%n) for i in range(n)]
        edges.extend((rng.randrange(n),rng.randrange(n)) for _ in range(11))
        width = 1+seed%5
        w = Windows(edges,width)
        bank = {}
        for i,(x,y) in enumerate(edges,1):
            w.leaf(i,i)
            bank[i] = x,y,(i,)
        for _ in range(40):
            i = rng.choice(list(bank))
            x,y,p = bank[i]
            opts = [(j,v,q) for j,(u,v,q) in bank.items() if u==y]
            opts.extend((-j,u,reverse(q)) for j,(u,v,q) in bank.items() if v==y)
            j,z,q = rng.choice(opts)
            if len(p)+len(q)>75:
                continue
            k = len(bank)+1
            w.join(i,j,k)
            bank[k] = x,z,p+q
        for k,(_,_,p) in bank.items():
            assert w.boundary[k]==tuple(dict.fromkeys(map(abs,p)))[:width]
            assert w.boundary[-k]==tuple(dict.fromkeys(map(abs,p[::-1])))[:width]
            for i in range(len(p)):
                bag = set()
                for e in p[i:]:
                    bag.add(abs(e))
                    if len(bag)>width:
                        break
                    assert any(bag.issubset(u) for u in w.bags)
                    checks += 1
        for mode in (False,True):
            total += verify_windows(w,mode)
    print('covered literal windows, selected in both modes',checks,total)


def hidden_support():
    # A triangle with long excursions around distinct tree edges on both sides.
    edges = [(0,1),(1,2),(2,0),(1,3),(2,4)]
    w = Windows(edges,4)
    for e in range(1,6):
        w.leaf(e,e)
    w.join(4,-4,6)
    w.join(5,-5,7)
    for i in range(8,150):
        w.join(i-2,i-2,i)
    w.join(1,148,150)
    w.join(150,2,151)
    w.join(151,149,152)
    w.join(152,3,153)
    assert verify_windows(w,False)==1
    assert verify_windows(w,True)==1
    print('deterministic support, gates, length, cycles',153,(1<<73)+3,1)



def exposure():
    # Cells have sizes 2,1,1. Given the public starts, each second endpoint
    # is uniform on three out of four vertices.
    block = [0,0,1,2]
    from itertools import product
    cases = 0
    for r in range(1,7):
        starts = [block[(3*j+1)%4] for j in range(r)]
        pools = [[block[v] for v in range(4) if v!=j%4] for j in range(r)]
        for signs in product((0,1),repeat=r):
            # 0 means known -> unknown. Count joins with at least one unknown.
            k = sum(not (signs[j-1]==1 and s==0) for j,s in enumerate(signs))
            assert k>=(r+1)//2
            hits = 0
            for values in product(*pools):
                z = [(starts[j],values[j])[::1-2*s] for j,s in enumerate(signs)]
                hits += all(z[j-1][1]==e[0] for j,e in enumerate(z))
            assert hits*3**k<=3**r*2**k
            cases += 1
    print('conditional endpoint checks',cases)



def forest_trials():
    checked = cross = total = 0
    for seed in range(90):
        rng = Random(seed)
        n = 8
        edges = [(i,rng.randrange(i)) for i in range(1,n) if rng.randrange(5)]
        forest = set(range(1,len(edges)+1))
        edges += [(rng.randrange(n),rng.randrange(n)) for _ in range(10)]
        limit = rng.randrange(2,7)
        keys = sorted(set(range(1,len(edges)+1))-forest)
        bags = [set(rng.sample(keys,rng.randrange(1,4))) for _ in range(5)]
        adj = [[] for _ in range(n)]
        for e,(u,v) in enumerate(edges,1):
            adj[u].append((v,e))
            adj[v].append((u,-e))

        def ends(e):
            return edges[abs(e)-1][::1 if e>0 else -1]

        def covered(keys):
            return any(set(keys).issubset(b) for b in bags)

        def eligible(c):
            f = [abs(e) for e in c if abs(e) not in forest]
            for j in range(len(f)):
                p = f[j:]+f[:j]
                if any(covered(p[:i]) and covered(p[i:]) for i in range(len(f)+1)):
                    return True
            return False

        witnesses = []
        for x in range(n):
            q = [(x,(),{x})]
            for y,p,seen in q:
                for z,e in adj[y]:
                    if -e in p:
                        continue
                    c = p+(e,)
                    if z==x and eligible(c):
                        witnesses.append(c)
                        checked += 1
                        if not covered({abs(e) for e in c}-forest):
                            cross += 1
                    if z>x and z not in seen and len(c)<limit:
                        q.append((z,c,seen|{z}))
        for mode in (False,True):
            def ids(c):
                return {ends(t)[0] for t in c} if mode else set(map(abs,c))
            used = set()
            for c in forest_pack(n,edges,forest,bags,limit,mode):
                assert 1<=len(c)<=2*limit
                assert len(set(map(abs,c)))==len({ends(e)[0] for e in c})==len(c)
                assert all(ends(c[i-1])[1]==ends(e)[0] for i,e in enumerate(c))
                assert ids(c).isdisjoint(used)
                used.update(ids(c))
                total += 1
            assert all(not ids(c).isdisjoint(used) for c in witnesses)
    print('forest directed witnesses, cross only, selected',checked,cross,total)
    # Arbitrarily long attachments, a cycle whose two bridges share no endpoints.
    n = 8192
    edges = [(i,i+1) for i in range(n-1)]
    edges += [(42,8000),(8003,43)]
    c, = forest_pack(n,edges,range(1,n),[(n,),(n+1,)],6)
    assert len(c)==6
    print('long tree, two chords, length',n,len(c))



def ring():
    rng = Random(43)
    n = 1024
    p = list(range(n))
    rng.shuffle(p)
    mate = [0]*n
    for i,x in enumerate(p):
        mate[x] = p[i^1]
    t,label,reserved = circle(mate,8,4,3,rng)
    assert t
    paths = [t.route(label[mate[x]],label[x],rng) for x in reserved]
    o,gates,roots,port = fold_records(t,label,mate,6,paths,reserved,11)
    unreduced = reduced = 0
    for r,p in zip(roots,paths):
        w = tuple(s*port[k] for k,s in t.expand(p))
        assert o.first(r,len(w))==free(w)
        unreduced += len(w)
        reduced += o.length(r)
    chosen = validate(o.arms,True)
    cycles = unpack(mate,port,chosen)
    taken = set()
    for c in cycles:
        assert len(c)==len(set(c)) and taken.isdisjoint(c)
        assert all((label[x]==label[c[i-1]] and abs(x-c[i-1])==1)
                   or mate[x]==c[i-1] for i,x in enumerate(c))
        taken.update(c)
    assert cycles
    print('fold queries, actual, freely reduced',len(paths),unreduced,reduced)
    print('fold gates, distinct arms, box cycles, covered circle points',
          len(gates),sum(map(len,o.arms.by_pair.values())),len(chosen),len(taken))


if __name__=='__main__':
    literal()
    long_seam()
    crossings()
    windows()
    hidden_support()
    exposure()
    forest_trials()
    ring()
    n = 4096
    rng = Random(432)
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(48*n)]
    cycles,stats = independent(n,pairs,rng,3,8,4,3)
    assert cycles
    used = set()
    for c in cycles:
        z = []
        for i,(e,s) in enumerate(c):
            assert s in (1,-1) and 0<=e<len(pairs)
            u,v = pairs[e][::s]
            f,t = c[i-1]
            assert pairs[f][::t][1]==u
            assert u not in used
            used.add(u)
            z.append(e)
        assert len(set(z))==len(z) and len(c)>=2
    print('original input',n,sorted(stats.items()))
    print('simple cycles, actual coverage, max length',len(cycles),len(used),max(map(len,cycles)))
