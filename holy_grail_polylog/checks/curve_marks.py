"""Decode first marked positions with a bound on the product of branching degrees."""
from curve_block_stream import directed


def continuations(g,start,h,marks=None):
    """Stop each branch at its first hit, or traverse full cones when marks=None."""
    stack = [(start,())]
    while stack:
        (i,v),path = stack.pop()
        d,ids,dest = g[i]
        for j in range(v*d,(v+1)*d):
            x = ((i+1)%len(g),dest[j])
            p = path+(ids[j],)
            if marks is None or x in marks:
                yield x,p
            if len(p)<h and (marks is None or x not in marks):
                stack.append((x,p))


def separate(g,pairs,witnesses,h):
    """Reference encoder. This takes known cycles and does not solve discovery."""
    assert 1<=h<len(g)
    used = set()
    for path in witnesses:
        nodes = [(i,pairs[e][0]) for i,e in enumerate(path)]
        keep = True
        cones = set()
        for root in nodes:
            here = {root}
            for x,p in continuations(g,root,h):
                if x in here or x in used:
                    keep = False
                    break
                here.add(x)
            if not keep:
                break
            cones.update(here)
        if keep and used.isdisjoint(cones):
            used.update(cones)
            yield path


def filtered(g,marks,h,horizon):
    raw = {x:list(continuations(g,x,h,marks)) for x in sorted(marks)}
    if not horizon:
        return raw
    # can[j] asks for a chain of first hits of total length at least j.
    can = [set(marks)]
    for j in range(1,horizon+1):
        can.append({x for x,row in raw.items()
                    if any(y in can[max(0,j-len(p))] for y,p in row)})
    return {x:[(y,p) for y,p in row if y in can[max(0,horizon-len(p))]]
            for x,row in raw.items()}


def recover(g,marks,h,budget,horizon=0):
    """No witness or noise labels. Output paths in canonical layer order."""
    k = len(g)
    assert 1<=h<k and budget>=1
    jumps = filtered(g,marks,h,horizon)
    paths = set()
    visits = 0
    for start in jumps:
        stack = [(start,(),1)]
        while stack:
            x,p,weight = stack.pop()
            visits += 1
            if len(p)==k:
                if x==start:
                    i = (k-start[0])%k
                    paths.add(p[i:]+p[:i])
                continue
            u = weight*len(jumps[x])
            if u<=budget:
                for y,q in jumps[x]:
                    if len(p)+len(q)<=k:
                        stack.append((y,p+q,u))
    assert visits<=len(marks)*(k+1)*budget
    return paths,visits


def pack(g,pairs,marks,h,budget,horizon=0):
    paths,visits = recover(g,marks,h,budget,horizon)
    selected = set()
    cycles = []
    for p in sorted(paths):
        if selected.isdisjoint(p):
            selected.update(p)
            cycles.extend(directed(pairs,p))
    return cycles,(len(paths),len(selected),visits)
