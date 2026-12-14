"""Check actual integer fillings on nested masks, plus saturation and Beneš tests."""
from collections import Counter, defaultdict, deque
from random import Random
from curve_cycle_chain import adjacency, add, check, ends, rev, shortest
from curve_broken_cycles import cycles, flow


def benes(perm):
    n = len(perm)
    if n == 1:
        return [[0]]
    inv = {y:x for x,y in enumerate(perm)}
    colors = {}
    for x in range(n):
        if x in colors:
            continue
        colors[x] = 0
        stack = [x]
        while stack:
            u = stack.pop()
            for v in (u^1,inv[perm[u]^1]):
                if v not in colors:
                    colors[v] = 1-colors[u]
                    stack.append(v)
                assert colors[u]!=colors[v]
    paths = [None]*n
    for bit in range(2):
        ids = [i for i in range(n) if colors[i]==bit]
        small = benes([perm[i]//2 for i in ids])
        for i,W in zip(ids,small):
            path = [2*v+bit for v in W]
            if path[0]!=i:
                path.insert(0,i)
            if path[-1]!=perm[i]:
                path.append(perm[i])
            paths[i] = path
    used = Counter()
    for i,path in enumerate(paths):
        assert path[0]==i and path[-1]==perm[i] and len(path)<=2*(n.bit_length()-1)+1
        for u,v in zip(path,path[1:]):
            assert (u^v)&((u^v)-1)==0 and u!=v
            used[min(u,v),max(u,v)] += 1
    assert max(used.values(),default=0)<=4
    return paths


def ball(g,adj,u,limit):
    seen = {u:0}
    stack = deque([u])
    while stack:
        x = stack.popleft()
        if seen[x]>=limit:
            continue
        for j in adj[x]:
            y = ends(g,j)[1]
            if y not in seen:
                seen[y] = seen[x]+1
                stack.append(y)
    return set(seen)


def cover(g,edges,T,r):
    adj = adjacency(g,edges)
    target = {x:ball(g,adj,x,r)&T for x in T}
    pending = set(T)
    while pending:
        start = len(pending)
        eligible = pending.copy()
        left = set(edges)
        while eligible:
            x = min(eligible)
            temp = adjacency(g,left)
            j = 0
            while True:
                inner = ball(g,temp,x,j*r)&eligible
                outer = ball(g,temp,x,(j+2)*r)&eligible
                if len(outer)<=2*len(inner):
                    break
                j += 2
            block = ball(g,temp,x,(j+1)*r)
            assert all(target[a]<=block for a in inner)
            left = {i for i in left if not set(g[i][:2])&block}
            pending -= inner
            eligible -= outer
            yield block&T
        assert len(pending)*2<=start


def pack(g,edges,pairs,B,L):
    paths = {}
    cuts = []
    while pairs:
        loads = Counter()
        adj = adjacency(g,edges)
        rem = []
        for a,b in pairs:
            w = shortest(adj,g,a,b)
            if w is None or len(w)>L:
                rem.append((a,b))
                continue
            paths[a,b] = w
            for i in w:
                j = abs(i)
                loads[j] += 1
                if loads[j]==B:
                    u,v,_ = g[j]
                    adj[u].remove(j)
                    adj[v].remove(-j)
        if len(rem)*2>len(pairs):
            cuts = {e for e in loads if loads[e]==B}
            assert len(cuts)*B<=L*len(rem)
            assert all(b not in ball(g,adj,a,L) for a,b in rem)
            return {},cuts
        pairs = rem
    return paths,cuts


def batches(items,undirected=False):
    groups = []
    for item,u,v in items:
        if undirected and u==v:
            continue
        for left,right,group in groups:
            if u not in left and v not in right:
                break
        else:
            left,right,group = set(),set(),[]
            groups.append((left,right,group))
        left.add(u)
        right.add(v)
        if undirected:
            left.add(v)
            right.add(u)
        group.append((item,u,v))
    return [g for l,r,g in groups]


def steps(x,y):
    while x!=y:
        a = x^y
        z = x^(a&-a)
        yield x,z
        x = z


class Cut(Exception):
    pass


class Cube:
    def __init__(self,block):
        self.d = (len(block)-1).bit_length()
        self.n = 1<<self.d
        self.verts = (sorted(block)*2)[:self.n]
        self.main = {v:i for i,v in enumerate(sorted(block))}
        self.lift = {}
    def physical(self,bypair):
        for x in range(self.n):
            for i in range(self.d):
                y = x^(1<<i)
                if x>y:
                    continue
                u,v = self.verts[x],self.verts[y]
                w = bypair[self,x,y] if u!=v else []
                self.lift[x,y],self.lift[y,x] = w,rev(w)
        self.faces = {}
        for x in range(self.n):
            for i in range(self.d):
                for j in range(i+1,self.d):
                    a,b = 1<<i,1<<j
                    if not x&(a|b):
                        path = [x,x^a,x^a^b,x^b,x]
                        self.faces[x,a,b] = self.unfold(list(zip(path,path[1:])))

    def unfold(self,path):
        return [i for edge in path for i in self.lift[edge]]

    def compare(self,objects):
        self.link = {}
        self.records = {}
        items = [(a,self.main[u],self.main[v]) for a,(u,v,w) in objects.items()
                 if u in self.main and v in self.main]
        for batch in batches(items):
            dest = {x:y for a,x,y in batch}
            unused = iter(sorted(set(range(self.n))-set(dest.values())))
            paths = benes([dest[x] if x in dest else next(unused) for x in range(self.n)])
            for a,x,y in batch:
                p = list(zip(paths[x],paths[x][1:]))
                self.link[a] = p
                self.records[a] = objects[a][2]+rev(self.unfold(p))

    def fill(self,walk,result,counts):
        path = []
        for i in walk:
            add(result,self.records[abs(i)],1 if i>0 else -1)
            counts['comparisons'] += 1
            p = self.link[abs(i)]
            path.extend(p if i>0 else [(y,x) for x,y in reversed(p)])
        assert all(x==path[j-1][1] for j,(x,y) in enumerate(path))
        for j in range(self.d):
            a = 1<<j
            nxt = []
            for x,y in path:
                u,v = x&~a,y&~a
                if u==v:
                    continue
                if x&a:
                    b = x^y
                    face = self.faces[min(u,v),min(a,b),max(a,b)]
                    sign = (1 if u<v else -1)*(1 if a<b else -1)
                    add(result,face,sign)
                    counts['faces'] += 1
                nxt.append((u,v))
            path = nxt
        assert not path


def trial(g,S,targets,h,threshold=None):
    T = [{x for j in s for x in g[j][:2]} for s in S]
    assert S[0]==set(g) and not S[-1]
    p = (len(g)+len(T[0])+2).bit_length()
    D = 2*(2*p+1)*h
    L = 8*p*2*(2*p+1)*(D+h)
    B = threshold or (256*p*L)
    small,big = [],[]
    for i,s in enumerate(S[:-1]):
        assert S[i+1]<=s
        allowed = set(g)-S[i+1]
        tiny = [Cube(block) for block in cover(g,set(g)-s,T[i],h)]
        large = [Cube(block) for block in cover(g,allowed,T[i],h+D)]
        pairs = [((c,x,x^(1<<j)),c.verts[x],c.verts[x^(1<<j)])
                 for c in tiny+large for x in range(c.n) for j in range(c.d) if not x>>j&1]
        bypair = {}
        for b in batches(pairs,True):
            paths,cuts = pack(g,allowed,[(u,v) for _,u,v in b],B,L)
            if cuts:
                raise Cut(i,cuts)
            for key,u,v in b:
                bypair[key] = paths[u,v]
        for c in tiny+large:
            c.physical(bypair)
        small.append(tiny)
        big.append(large)
    return verify_fill(g,S,targets,h,small,big)


def verify_fill(g,S,targets,h,small,big):
    counts = Counter()
    all_items = {j:(u,v,[j]) for j,(u,v,l) in g.items()}
    idx = max(all_items, default=0)
    for tiny in small:
        for c in tiny:
            c.ids = {}
            for (x,y),w in c.lift.items():
                if x<y:
                    idx += 1
                    all_items[idx] = c.verts[x],c.verts[y],w
                    c.ids[x,y],c.ids[y,x] = idx,-idx
    small.append([])
    for i,large in enumerate(big):
        ids = S[i]-S[i+1]
        for c in small[i]+small[i+1]:
            ids.update(abs(a) for a in c.ids.values())
        for c in large:
            c.compare({j:all_items[j] for j in sorted(ids)})
            for w in list(c.records.values())+list(c.faces.values()):
                if w:
                    v = ends(g,w[0])[0]
                    check(g,w,v,v)
            counts['stored'] += len(c.records)+len(c.faces)

    def part(seg,i):
        if not seg:
            return []
        keep = [k for k,j in enumerate(seg) if abs(j) in S[i]]
        out = []
        start = 0
        for k in keep+[len(seg)]:
            if k>start:
                u,v = ends(g,seg[start])[0],ends(g,seg[k-1])[1]
                c = next(t for t in small[i] if u in t.main and v in t.main)
                out.extend(c.ids[a,b] for a,b in steps(c.main[u],c.main[v]))
            if k<len(seg):
                out.append(seg[k])
            start = k+1
        return out

    for w in targets:
        assert len(w)<=h
        result = Counter()
        for i,large in enumerate(big):
            coarse = [k for k,a in enumerate(w) if abs(a) in S[i+1]]
            walks = []
            if not coarse:
                if not any(abs(a) in S[i] for a in w):
                    continue
                k = next(k for k,a in enumerate(w) if abs(a) in S[i])
                walks = [part(w[k:]+w[:k],i)]
            else:
                for j,k in enumerate(coarse):
                    t = coarse[(j+1)%len(coarse)]
                    seg = w[k+1:t] if k<t else w[k+1:]+w[:t]
                    walks.append(part(seg,i)+rev(part(seg,i+1)))
            for walk in walks:
                if not walk:
                    continue
                c = next(c for c in large if all(abs(a) in c.link for a in walk))
                c.fill(walk,result,counts)
        orig = flow(w)
        assert all(result[j]==orig[j] for j in g)
        counts['cycles'] += 1
    return counts


def bridge_test():
    edges = [(i,i+1) for i in range(15)]+[(16+i,17+i) for i in range(15)]+[(7,23)]
    g = {i:(a,b,1) for i,(a,b) in enumerate(edges,1)}
    paths,cut = pack(g,set(g),[(x,x+16) for x in range(16)],2,32)
    assert not paths and len(g) in cut
    print('low capacity trial: saturated edges',len(cut),'including bridge')


def adaptive(g,targets,threshold):
    h = max(map(len,targets))
    p = (len(g)+len(adjacency(g,g))+2).bit_length()
    S = [set(g)]+[set() for _ in range(2*p+2)]
    restarts = []
    while True:
        try:
            out = trial(g,S,targets,h,threshold)
            print('threshold',threshold or 'theorem','restarts',restarts,'mask sizes',
                  [len(s) for s in S if s],dict(out))
            return restarts
        except Cut as err:
            i,z = err.args
            assert z and not z&S[i+1] and i+1<len(S)-1
            for r in range(1,i+2):
                S[r].update(z)
            assert all(s>=t for s,t in zip(S,S[1:]))
            restarts.append((i,len(z)))


def main():
    rng = Random(13159)
    bridge_test()
    for q in range(1,10):
        for _ in range(10):
            perm = list(range(1<<q))
            rng.shuffle(perm)
            benes(perm)
    print('90 full permutations passed congestion and dilation checks')
    cube = [(i,i+j) for i in range(8) for j in (1,2,4) if not i&j]
    ladder = [(i,i+2) for i in range(14)]+[(i,i+1) for i in range(0,16,2)]
    joined = ladder+[(x+16,y+16) for x,y in ladder]+[(15,16),(14,17)]
    g = {i:(u,v,1) for i,(u,v) in enumerate(joined,1)}
    targets = list(cycles(g))
    assert not adaptive(g,targets,None)
    assert any(i>0 for i,k in adaptive(g,targets,1))
    for edges in (cube,ladder):
        g = {i:(a,b,1) for i,(a,b) in enumerate(edges,1)}
        result = Counter()
        targets = list(cycles(g))
        for _ in range(12):
            positions = list(g)
            rng.shuffle(positions)
            S = [set(positions[:len(g)>>i]) for i in range(len(g).bit_length()+1)]
            result.update(trial(g,S,targets,max(map(len,targets))))
        print('edges',len(g),'nested masks',12,dict(result))
    for q in range(1,7):
        n = 1<<q
        perm = list(range(n))
        rng.shuffle(perm)
        edges = [(i//2,i) for i in range(2,2*n)]+[(2*n+i//2,2*n+i) for i in range(2,2*n)]
        edges += [(1,2*n+1)]
        edges += [(n+i,3*n+perm[i]) for i in range(n)]
        g = {i:(a,b,1) for i,(a,b) in enumerate(edges,1)}
        tree = adjacency(g,range(1,len(g)-n+1))
        targets = [[j]+shortest(tree,g,g[j][1],g[j][0]) for j in range(len(g)-n+1,len(g)+1)]
        positions = list(g)
        rng.shuffle(positions)
        S = [set(positions[:len(g)>>i]) for i in range(len(g).bit_length()+1)]
        print('leaf pairs',n,dict(trial(g,S,targets,2*q+2)))
    print('all physical signed coordinates agree exactly')


if __name__=='__main__':
    main()
