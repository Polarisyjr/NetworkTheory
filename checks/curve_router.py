"""Adaptive routing on a fixed directed de Bruijn embedding. Integer arithmetic."""
from collections import defaultdict
from curve_requests import simplify,route


def groups(n):
    """Two permutations, each split into two partial physical permutations."""
    N = 1<<(n-1).bit_length()
    out = [[] for _ in range(4)]
    for flip in (0,1):
        at = defaultdict(list)
        adj = defaultdict(list)
        for x in range(N):
            e = 2*x+((x>>(N.bit_length()-2))^flip)
            for key in ((0,x%n),(1,(e%N)%n)):
                for f in at[key]:
                    adj[f].append(e)
                    adj[e].append(f)
                at[key].append(e)
        color = {}
        for x in range(N):
            e = 2*x+((x>>(N.bit_length()-2))^flip)
            if e in color:
                continue
            stack = [(e,0)]
            while stack:
                f,c = stack.pop()
                if f in color:
                    assert color[f]==c
                    continue
                color[f] = c
                out[2*flip+c].append(f)
                stack.extend((g,1-c) for g in adj[f])
    return out


def embed(n,edges,rng,settings=None,split=1):
    N = 1<<(n-1).bit_length()
    paths = [None]*(2*N)
    batches = [g[r::split] for g in groups(n) for r in range(split)]
    for j,ids in enumerate(batches):
        pairs = [((e//2)%n,(e%N)%n) for e in ids]
        assert all(len(set(col))==len(ids) for col in zip(*pairs))
        if not ids:
            continue
        start,end = len(edges)*j//len(batches),len(edges)*(j+1)//len(batches)
        part,z = route(n,edges[start:end],pairs,rng,settings)
        if part is None:
            return None,j,z
        for e,path in zip(ids,part):
            paths[e] = tuple(start+f for f in path)
    return paths,None,None


class Router:
    def __init__(self,a):
        self.a,self.N = a,1<<a
        self.blocked = set()
        self.load = [0]*(2*self.N)
        self.credit = [0]*(2*self.N)
        self.ticks = defaultdict(int)
        self.used = [set(),set()]
        self.hits = [[0]*(4*self.N) for _ in range(a+1)]
        self.price = [[0]*(4*self.N) for _ in range(a+1)]
        for e in range(2*self.N):
            self.reprice(e)

    def add(self,trees,e,delta):
        for i,tree in enumerate(trees):
            x = ((e%(1<<i))<<(self.a+1-i))+(e>>i)+2*self.N
            while x:
                tree[x] += delta
                x //= 2

    def reprice(self,e):
        exponent = 16*self.a+self.load[e]-16*self.credit[e]//self.N
        w = 1<<exponent
        self.add(self.price,e,w-self.price[0][2*self.N+e])

    def ban(self,e):
        if e not in self.blocked:
            self.blocked.add(e)
            self.add(self.hits,e,1)

    def walk(self,s,t):
        for j in reversed(range(self.a)):
            e = 2*s+((t>>j)&1)
            yield e
            s = e%self.N

    def sums(self,trees,s,t,r=0,p=0):
        """Sum over all middle words whose first r bits are p, both legs."""
        left = right = 0
        for i in range(1,self.a+1):
            j = self.a+1-i
            b = min(r,i)
            x = ((1<<j)+s%(1<<j))<<b | (p>>(r-b))
            left += trees[0][x]<<(self.a-r-i+b)
            b = max(0,r+1-i)
            y = ((1<<i)+(t>>(self.a-i)))<<b | (p%(1<<b))
            right += trees[i][y]<<(self.a-r-j+b)
        return left,right

    def advance(self,leg,v):
        assert v not in self.used[leg]
        self.used[leg].add(v)
        for i in range(1,self.a+1):
            j = self.a+1-i
            size = 1<<(j if leg else i)
            key = (leg,i,v>>(self.a-i) if leg else v%(1<<j))
            self.ticks[key] += 1
            time = self.ticks[key]
            width = min(size,64*self.a)
            for r in range(width):
                pos = (width*(time-1)+r)%size
                e = ((pos<<i)+key[2]) if leg else (key[2]<<i)+pos
                prev = max(0,(width*(time-1)+r-size)//width+1)
                self.credit[e] += (time-prev)*(self.N//size)
                self.reprice(e)

    def select(self,s,t):
        """No changes in this method. Prices already include the new credit."""
        F = sum(self.sums(self.price,s,t))
        p = 0
        for r in range(1,self.a+1):
            def score(x):
                return (self.N*sum(self.sums(self.price,s,t,r,x))
                        +2*F*sum(self.sums(self.hits,s,t,r,x)))
            p = min((2*p,2*p+1),key=score)
        return p

    def request(self,s,t):
        if max(self.sums(self.hits,s,t))>self.N//8:
            return None
        self.advance(0,s)
        self.advance(1,t)
        p = self.select(s,t)
        raw = tuple(self.walk(s,p))+tuple(self.walk(p,t))
        assert self.blocked.isdisjoint(raw)
        for e in set(raw):
            self.load[e] += 1
            self.reprice(e)
        return raw


def expand(n,edges,paths,s,t,raw):
    return simplify(edges,s,(f for e in raw for f in paths[e]),t)


def close(n,edges,paths,chords):
    """IDs refer to the concatenation edges + chords. Use a partial permutation."""
    R = Router((n-1).bit_length())
    owner = {f:e for e,part in enumerate(paths) for f in part}
    tails,heads = set(),set()
    cycles = []
    for i,(t,s) in enumerate(chords):
        if s==t or s in heads or t in tails:
            continue
        heads.add(s)
        tails.add(t)
        raw = R.request(s,t)
        if raw is not None:
            path = expand(n,edges,paths,s,t,raw)
            cycles.append((len(edges)+i,)+path)
            for f in path:
                R.ban(owner[f])
    return cycles,len(heads)
