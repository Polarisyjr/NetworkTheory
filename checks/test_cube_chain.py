"""M115. One repeated M97 cell, with explicit ports and all Walsh characters."""
from collections import Counter
from random import Random
from itertools import chain


def bases(rng,s,t):
    q = 1<<s
    for _ in range(200):
        rest = set(range(1,q))
        rows = []
        for _ in range(t):
            span,basis = {0},[]
            for _ in range(s):
                candidates = sorted(rest-span)
                if not candidates:
                    break
                v = rng.choice(candidates)
                rest.remove(v)
                basis.append(v)
                span |= {x^v for x in span}
            if len(basis)!=s:
                break
            rows.append(basis)
        if len(rows)!=t:
            continue
        gap = []
        for group in (rows[:t//4],rows[t//4:t//2]):
            dirs = list(chain.from_iterable(group))
            gap.append(min(sum(2*(bin(a&v).count('1')%2) for v in dirs)
                           for a in range(1,q)))
        if min(gap)>=s*t//8:
            return rows,gap
    raise AssertionError('no bases')


def edge(x,y):
    return (x,y) if x<y else (y,x)


def cube(s,basis):
    # Copy labels (x,0),(x,1) occupy neighboring slots. Use all slot edges.
    V = [0]
    for a in basis:
        V += [v^a for v in V]
    assert len(set(V))==1<<s
    ans = Counter()
    for u in range(2<<s):
        for i in range(s+1):
            v = u^(1<<i)
            if v>u and V[u//2]!=V[v//2]:
                ans[edge(V[u//2],V[v//2])] += 1
    return ans


def ports(s,rows):
    q,t = 1<<s,len(rows)
    D = s*t
    # First half of directions is assigned within copies. Orient the
    # remaining even-regular graph in pairs of directions by four-cycles.
    dirs = list(chain.from_iterable(rows))
    assert len(set(dirs))==D
    out = []
    for i,v in enumerate(dirs[:D//2]):
        b = int(i>=D//4)
        for x in range(q):
            if x<x^v:
                out.append((2*x+b,2*(x^v)+b))
    for a,b in zip(dirs[D//2::2],dirs[D//2+1::2]):
        for x in range(q):
            path = [x,x^a,x^a^b,x^b]
            if x==min(path):
                out.extend((2*u,2*v+1) for u,v in zip(path,path[1:]+path[:1]))
    assert len(out)==q*D//2
    copies = Counter(chain.from_iterable(out))
    assert len(copies)==2*q and set(copies.values())=={D//2}
    proj = Counter(edge(x//2,y//2) for x,y in out)
    assert set(proj.values())=={1}
    return proj


def main():
    s,t = 8,16
    rows,gap = bases(Random(115),s,t)
    D,B,q = s*t,2*s*t,1<<s
    simple = ports(s,rows)
    parent = Counter()
    raw_degrees = Counter()
    for j,basis in enumerate(rows):
        child = cube(s,basis)
        assert set(child.values())=={2}
        for (x,y),k in child.items():
            raw_degrees[x*t+j] += k
            raw_degrees[y*t+j] += k
            parent[x,y] += k
    assert len(raw_degrees)==q*t and set(raw_degrees.values())=={2*s}
    assert parent==simple+simple and 2*s*t==B
    # Compute the two legal choices of Delta and the actual cut widths.
    def width(g):
        return sum(k for (x,y),k in g.items() if x==0 or y==0)
    for mult,graph in ((1,parent),(2,simple)):
        delta = sum(graph.values())//q
        assert delta*mult==D and delta&(delta-1)==0
        for row in rows:
            assert delta*mult*width(cube(s,row))==s*mult*width(graph)
    print('dimension, children, block, two gaps',s,t,B,*gap)
    print('vertices, edges before and after coalescing',q,len(parent)*2,len(simple))
    print('singleton ratios at depths 1..6',*(s**i for i in range(1,7)))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
