"""Color routing with shared interior, independent first/last records and query masks."""
from collections import Counter,defaultdict
from curve_block_stream import extend, join, flatten
from curve_reuse import plan
from curve_midpoint_bits import halves, compile_index


def draw(n,pairs,bits,h,shifts):
    w,_ = plan(bits,h)
    k = w<<h
    base = 2*n*(k-2)
    tails = [[] for _ in range(n)]
    for e in range(base+2*n*len(shifts),len(pairs)):
        x,y = pairs[e]
        if len(tails[y])<len(shifts):
            tails[y].append(e)
    if any(len(t)<len(shifts) for t in tails):
        return None
    trials = []
    for r,shift in enumerate(shifts):
        start = base+2*n*r
        ids = list(range(start,start+2*n))+list(range(base))+[t[r] for t in tails]
        trials.append((ids,shift))
    return trials


def eager(n,pairs,bits,h,trials,hidden,low,cap=None):
    """One coarse target per request point. Compile all high words at once."""
    visible = 1<<(bits-hidden)
    table = defaultdict(list)
    for ids,shift in trials:
        virtual = [(pairs[e][0]^shift,pairs[e][1]) for e in ids[:2*n]]
        virtual.extend(pairs[e] for e in ids[2*n:-n])
        virtual.extend((pairs[e][0],low[x]^(shift%visible)) for x,e in enumerate(ids[-n:]))
        left,right = halves(n,virtual,bits,h,hidden)
        for (j,a),paths in compile_index(left,right,visible).items():
            x = j-(len(ids)-n)
            c = ((a*visible)^(shift&~(visible-1)))+low[x]
            choices = sorted(tuple(ids[i] for i in p) for _,_,p in paths)
            table[x,c].extend(choices[:cap])
    return dict(table)


class Lazy:
    def __init__(self,n,pairs,bits,h,trial):
        w,cuts = plan(bits,h)
        k = w<<h
        ids,self.shift = trial
        self.cuts = cuts
        self.last = [(pairs[e][0],e) for e in ids[-n:]]
        self.backward = []
        for i in range(k-2,k-w-1,-1):
            adj = defaultdict(list)
            for e in ids[2*n*i:2*n*(i+1)]:
                x,y = pairs[e]
                adj[y].append((x,e))
            self.backward.append(adj)

        tables = []
        for start in range(0,k-w,w):
            rows = [(x,x,None) for x in range(n)]
            for i in range(start,start+w):
                adj = defaultdict(list)
                for e in ids[2*n*i:2*n*(i+1)]:
                    x,y = pairs[e]
                    if i==0:
                        x ^= self.shift
                    adj[x].append((y,e))
                rows = list(extend(rows,adj,False))
            tables.append(rows)
        self.parts = []
        for c in cuts[1:]:
            bucket = defaultdict(list)
            for x,z,p in tables.pop():
                bucket[z,x%(1<<c)].append((x,p))
            self.parts.append(bucket)
            tables = [list(join(l,r,c)) for l,r in zip(tables[::2],tables[1::2])]
        assert not tables

    def query(self,x,c,cap=None,work=None):
        y,e = self.last[x]
        rows = [(y,(e,None))]
        for adj in self.backward:
            more = []
            for z,path in rows:
                for u,j in adj.get(z,()):
                    if work is not None:
                        work -= 1
                        if work<0:
                            return []
                    more.append((u,(j,path)))
            rows = more
        for bits,bucket in zip(self.cuts[1:],self.parts):
            more = []
            for z,path in rows:
                for u,left in bucket.get((z,(c^self.shift)%(1<<bits)),()):
                    if work is not None:
                        work -= 1
                        if work<0:
                            return []
                    more.append((u,(left,path)))
            rows = more
        return sorted(tuple(flatten(p)) for u,p in rows)[:cap]


def partial(requests,table,k):
    """Greedy with increased capacity. The first and last labels are physical."""
    used = Counter()
    chosen = {}
    for x,c in requests:
        for path in table.get((x,c),()):
            if all(used[e]<k*k for e in path):
                chosen[x] = path
                used.update(path)
                break
    return chosen


def batch(requests,table,k):
    answer = {}
    while requests:
        chosen = partial(requests,table,k)
        if not chosen:
            return None
        answer.update(chosen)
        requests = [(x,c) for x,c in requests if x not in chosen]
    return answer


def online(requests,table,bound):
    """Integer exponential prices, doubled after each bound uses."""
    load = Counter()
    answer = {}
    for x,c in requests:
        paths = table.get((x,c),())
        if not paths:
            return None
        path = min(paths,key=lambda p:sum((bound+load[e]%bound)<<(load[e]//bound) for e in p))
        answer[x] = path
        load.update(path)
    return answer

class Dynamic:
    """Each completed birth block feeds a private insertion-only router."""
    def __init__(self,n,table,bound):
        self.n = n
        self.top = (n-1).bit_length()
        self.period = 1<<self.top
        self.table = table
        self.bound = bound
        self.live = {}
        self.answer = {}
        self.stage = {}
        self.birth = [None]*(2*self.period)
        self.loads = {}
        self.time = -1

    def step(self,x=None,c=None):
        self.time += 1
        t = self.time
        todo = []
        if x is not None:
            self.live.pop(x,None)
            self.answer.pop(x,None)
            self.stage.pop(x,None)
            if c is not None:
                self.live[x] = (t,c)
                todo.append((x,-1,t))
        self.birth[t%len(self.birth)] = x if c is not None else None
        for j in range(self.top+1):
            size = 1<<j
            q,r = divmod(t,size)
            if not r:
                self.loads.pop((j,q-1),None)
            if not q:
                continue
            if j==self.top:
                if r<self.n and r in self.live and self.live[r][0]<q*size:
                    todo.append((r,j,q))
            else:
                y = self.birth[(t-size)%len(self.birth)]
                if y in self.live and self.live[y][0]==t-size:
                    todo.append((y,j,q))
        changed = set()
        for y,j,q in todo:
            if self.stage.get(y,(-2,0))>=(j,q):
                continue
            key = (j,q)
            load = Counter() if j<0 else self.loads.setdefault(key,Counter())
            paths = self.table.get((y,self.live[y][1]),())
            if not paths:
                raise ValueError("incomplete routing table")
            b = self.bound
            path = min(paths,key=lambda p:sum((b+load[e]%b)<<(load[e]//b) for e in p))
            load.update(path)
            self.answer[y] = path
            self.stage[y] = key
            changed.add(y)
        return changed

def cycles(n,edges,start,routes):
    """Reserve x->y, use a routed y->x, and greedily keep disjoint supports."""
    used = set()
    for e in range(start,len(edges)):
        x,y = edges[e]
        if x not in routes:
            continue
        p = routes[x]
        if edges[p[0]][0]!=y:
            continue
        stack = [y]
        ids = []
        where = {y:0}
        for j in p:
            src,dst = edges[j]
            assert src==stack[-1] and j<start
            if dst in where:
                del ids[where[dst]:]
                while stack[-1]!=dst:
                    del where[stack.pop()]
            else:
                ids.append(j)
                where[dst] = len(stack)
                stack.append(dst)
        assert stack[-1]==x
        if used.isdisjoint(ids):
            used.update(ids)
            yield [e]+ids
