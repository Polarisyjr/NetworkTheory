"""M117. Check all completed blocks against the explicit color cut and net changes."""
import blocks
from blocks import Blocks
from random import Random
from tour import Connectivity


def audit(dc):
    def visit(x,p):
        if not x:
            return 0,0,0
        assert x.p is p
        a,b,c = visit(x.l,x)
        d,e,f = visit(x.r,x)
        assert abs(a-d)<=1
        assert (x.ht,x.size,x.any)==(1+max(a,d),1+b+e,c|f|x.flags)
        return x.ht,x.size,x.any
    n = len(dc.f[0].node)
    for j,F in enumerate(dc.f):
        roots = {x.root() for x in F.node}
        assert len(roots)+len(F.edges)==n
        for r in roots:
            visit(r,None)
            assert (r.size+2)*(1<<j)<=3*n
            for i in range(r.size):
                u = r.at(i)
                v = r.at((i+1)%r.size)
                if u.edge is None:
                    assert u.v==v.v
                else:
                    assert {u.v,v.v}==set(dc.ends[u.edge])
        for k,(u,v) in dc.ends.items():
            assert (k in F.edges)==(dc.level[k]>=j and k in dc.f[0].edges)
            if dc.level[k]>=j:
                assert F.connected(u,v)


def test_dc(rng):
    promotes = swaps = 0
    for n in (2,7,16,43):
        dc = Connectivity(n)
        for i in range(2000):
            if not dc.ends or len(dc.ends)<3*n and rng.randrange(2):
                dc.insert(i,*rng.sample(range(n),2))
            else:
                dc.delete(rng.choice(list(dc.ends)))
            if i%25==0:
                audit(dc)
        promotes += dc.promoted
        swaps += dc.swaps
    assert promotes and swaps
    print('edge edits, promotions, replacements',8000,promotes,swaps)


def explicit(tree,n,cut):
    nbr = [[] for _ in range(n)]
    for e,(a,b) in tree.items():
        if e not in cut:
            nbr[a].append(b)
            nbr[b].append(a)
    parts = []
    unseen = set(range(n))
    while unseen:
        queue = [min(unseen)]
        unseen.remove(queue[0])
        for u in queue:
            for v in nbr[u]:
                if v in unseen:
                    queue.append(v)
                    unseen.remove(v)
        parts.append(queue)
    assert len(parts)==1+len(cut)
    return parts


def oracle(dc,labels):
    def z(u):
        return labels[labels.forest.node[u].root()]
    ans = {k for (typ,k),(u,v) in dc.ends.items() if typ=='real' and z(u)!=z(v)}
    old = dc.ends.copy()
    got = original(dc,labels)
    assert got==ans and old==dc.ends
    return got


original = blocks.crossing_edges


def exercise(n,m,horizon,tol):
    rng = Random(117)
    tree = {i:(rng.randrange(i),i) for i in range(1,n)}
    weights = (1,4,32)
    E = {e:(*rng.sample(range(n),2),rng.choice(weights)) for e in range(m)}
    E[m] = 0,0,1
    t = Blocks(n,tree,E,weights,horizon,tol,Random(118))
    y = [0]*n
    ref = {e:0 for e in E}
    last = set()
    forced = 0
    for i in range(horizon):
        if i%5==2:
            e = rng.choice(list(tree))
            a,b = explicit(tree,n,{e})
            tree[e] = (rng.choice(a),rng.choice(b))
            t.exchange([e],{e:tree[e]})
        if i%7==0:
            e = min(last) if last else rng.randrange(m)
            if e in E and i%3==0:
                del E[e],ref[e]
                t.edit(e,None)
            else:
                a,b = rng.sample(range(n),2)
                E[e] = a,b,rng.choice(weights)
                ref[e] = y[a]-y[b]
                t.edit(e,E[e])
        cut = rng.sample(list(tree),rng.randrange(1,min(n,5)))
        parts = explicit(tree,n,set(cut))
        adds = []
        for part in parts:
            delta = rng.randrange(-25,26) if i%11 else rng.choice([-1,1])*tol
            adds.append((part[0],delta))
            for v in part:
                y[v] += delta
        last = t.move(cut,adds)
        assert last<=E.keys()
        assert [v.value() for v in t.current.node]==y
        for e,(u,v,w) in E.items():
            if w*abs(y[u]-y[v]-ref[e])>tol:
                assert e in last,(i,e,E[e],y[u]-y[v],ref[e],last,cut,adds,tree)
                forced += 1
            if e in last:
                ref[e] = y[u]-y[v]
        if i%29==0:
            for g in t.graph.values():
                audit(g)
    assert forced and t.stats['exclude']
    print('vertices, tolerance, forced, counters',n,tol,forced,sorted(t.stats.items()))


def shift():
    for r in (1,2,4,8,16,32):
        for a in range(-37,38):
            for b in range(-37,38):
                count = sum((a+j)//r!=(b+j)//r for j in range(r))
                assert count==min(r,abs(a-b))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    test_dc(Random(117))
    shift()
    blocks.crossing_edges = oracle
    try:
        exercise(12,32,160,3)
        exercise(18,45,512,4096)
    finally:
        blocks.crossing_edges = original
