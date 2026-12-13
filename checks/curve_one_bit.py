"""Recover dyadic cycles from batched scalar predictions using only iid resampling."""
from collections import defaultdict
from curve_block_stream import directed
from curve_reuse import plan


def parameters(bits,h):
    w,cuts = plan(bits,h)
    k = w<<h
    mask = [0]*k
    for i in range(1,h):
        for l in range(0,k,w<<i):
            mask[l] = (1<<cuts[i])-1
    return w,mask


def full_oracle(n,mask,pairs):
    """Slow test oracle. Only exposes the sign of a difference per first id."""
    k = len(mask)
    d = 2*n
    graph = [defaultdict(list) for _ in mask]
    for e,(x,y) in enumerate(pairs):
        graph[e//d][x].append((e,y))
    result = []
    for start,y in pairs[:d]:
        counts = {y:1}
        for l in range(1,k):
            nxt = {}
            for x,c in counts.items():
                if (x^start)&mask[l]:
                    continue
                for e,z in graph[l].get(x,()):
                    sign = -1 if l==k//2 and e%d>=n else 1
                    nxt[z] = nxt.get(z,0)+c*sign
            counts = nxt
            if not counts:
                break
        score = counts.get(start,0)
        result.append(int(score>0)-int(score<0))
    return result


def probe(n,pairs,oracle,rng,R,buckets,samples,denom,threshold):
    """denom sets eta=1/denom. All oracle outputs are shared by the roots."""
    d = 2*n
    k = len(pairs)//d
    assert len(pairs)==k*d and n&(n-1)==0 and 0<R<k//2
    calls = 0

    def estimate(group):
        nonlocal calls
        total = [0]*d
        for _ in range(samples):
            modified = [((rng.randrange(n),rng.randrange(n))
                         if e in group or not rng.randrange(denom) else uv)
                        for e,uv in enumerate(pairs)]
            scores = oracle(modified)
            calls += 1
            assert len(scores)==d
            for f,t in enumerate(scores):
                assert -1<=t<=1
                total[f] += t
        return total

    base = estimate(set())
    def read(group):
        if not group:
            return set()
        avg = estimate(group)
        return {f for f in range(d) if abs(base[f]-avg[f])>samples*threshold}

    lists = [defaultdict(set) for _ in range(d)]
    for l in range(R,k-R+1):
        groups = [set() for _ in range(buckets)]
        for e in range(l*d,(l+1)*d):
            groups[rng.randrange(buckets)].add(e)
        for group in groups:
            active = read(group)
            # No data-dependent omission of bit tests.
            code = [read({e for e in group if (e%d)>>i&1})
                    for i in range(n.bit_length())]
            for f in active:
                e = l*d+sum(1<<i for i,readers in enumerate(code) if f in readers)
                if e in group:
                    lists[f][l].add(e)
    return lists,calls


def visible(n,mask,pairs,lists,R):
    """Only original edge ids may be used here. Visits completable prefixes."""
    k = len(mask)
    d = 2*n
    assert 1<=R<k//2
    forward,back = defaultdict(list),defaultdict(list)
    for e,(x,y) in enumerate(pairs):
        if 0<e//d<R:
            forward[e//d,x].append(e)
        if e//d>k-R:
            back[e//d,y].append(e)
    for f,inside in enumerate(lists):
        x,y = pairs[f]
        choices = dict(inside)
        reached = {y}
        for l in range(1,R):
            choices[l] = {e for z in reached for e in forward.get((l,z),())}
            reached = {pairs[e][1] for e in choices[l]}
        reached = {x}
        for l in range(k-1,k-R,-1):
            choices[l] = {e for z in reached for e in back.get((l,z),())}
            reached = {pairs[e][0] for e in choices[l]}
        step = [defaultdict(list) for _ in mask]
        reached = {x}
        for l in range(k-1,0,-1):
            for e in choices.get(l,()):
                assert e//d==l
                u,v = pairs[e]
                if v in reached and not (u^x)&mask[l]:
                    step[l][u].append(e)
            reached = step[l]
            if not reached:
                break
        if y not in reached or not reached:
            continue
        stack = [((f,),y)]
        while stack:
            path,v = stack.pop()
            if len(path)==k:
                assert v==x
                yield path
            else:
                for e in step[len(path)][v]:
                    stack.append((path+(e,),pairs[e][1]))


def pack(n,mask,pairs,lists,R,rng):
    rows = []
    for p in visible(n,mask,pairs,lists,R):
        rows.append(p)
        if len(rows)>n*n:
            return [],[]
    rng.shuffle(rows)
    selected,cycles = [],[]
    used = set()
    for p in rows:
        if used.isdisjoint(p):
            used.update(p)
            selected.append(p)
            cycles.extend(directed(pairs,p))
    return selected,cycles
