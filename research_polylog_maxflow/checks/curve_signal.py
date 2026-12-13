"""Short lookahead in a layered graph with occasional binary choices."""
from itertools import product
from curve_block_stream import directed
from curve_palette import layers


def prepare(n,pairs,b,L):
    degrees = ([2]+[1]*(L-1))*b
    ids = layers(n,pairs,degrees)
    if ids is None:
        return None
    return [(degree,es,[pairs[e][1] for e in es]) for degree,es in zip(degrees,ids)]


def choices(graph,marks,r):
    """Best sum of marks over r blocks. Ties go to the first edge."""
    n = len(marks[0])
    k = len(graph)
    first = [i for i,(d,_,_) in enumerate(graph) if d==2]
    L = k//len(first)
    assert first==list(range(0,k,L)) and 0<r<len(first)
    policy = {}
    for i in first:
        value = [0]*n
        for offset in range(r*L-1,-1,-1):
            j = (i+offset)%k
            d,_,dest = graph[j]
            row = marks[(j+1)%k]
            v = [x+y for x,y in zip(row,value)]
            if offset==0:
                policy[i] = [int(v[dest[x+1]]>v[dest[x]]) for x in range(0,2*n,2)]
            elif d==1:
                value = [v[x] for x in dest]
            else:
                value = [max(v[dest[x]],v[dest[x+1]]) for x in range(0,2*n,2)]
    return policy


def follow(graph,policy):
    n = len(graph[0][1])//2
    for s in range(n):
        x = s
        path = []
        for i,(d,ids,dest) in enumerate(graph):
            j = d*x+(policy[i][x] if d==2 else 0)
            path.append(ids[j])
            x = dest[j]
        if x==s:
            yield tuple(path)


def recover(graph,pairs,marks,r):
    paths = list(follow(graph,choices(graph,marks,r)))
    return paths,[cycle for path in paths for cycle in directed(pairs,path)]


def truth(graph):
    """Test oracle only. Exhaust all binary words after collapsing deterministic stretches."""
    n = len(graph[0][1])//2
    jump = []
    for d,_,dest in graph:
        if d==2:
            jump.append(dest)
        else:
            jump[-1] = [dest[x] for x in jump[-1]]
    for word in product((0,1),repeat=len(jump)):
        for s in range(n):
            v = s
            for j,row in enumerate(jump):
                v = row[2*v+word[j]]
            if v==s:
                bits = iter(word)
                path = []
                for d,ids,dest in graph:
                    index = d*v+(next(bits) if d==2 else 0)
                    path.append(ids[index])
                    v = dest[index]
                assert v==s
                yield tuple(path)


def diagonal(graph,reps,rng,shared=False):
    """Input-only signed estimates of the number of one-lap returns at each location."""
    k = len(graph)
    n = len(graph[0][1])//2
    out = [[0]*n for _ in range(k)]
    def signs():
        return [1 if rng.getrandbits(1) else -1 for _ in range(n)]
    bank = [signs() for _ in range(reps)] if shared else None
    for i in range(k):
        for j in range(reps):
            z = bank[j] if shared else signs()
            x = z
            for step in range(k-1,-1,-1):
                d,_,dest = graph[(i+step)%k]
                if d==1:
                    x = [x[u] for u in dest]
                else:
                    x = [x[dest[u]]+x[dest[u+1]] for u in range(0,2*n,2)]
            for s in range(n):
                out[i][s] += x[s]*z[s]
    return out
