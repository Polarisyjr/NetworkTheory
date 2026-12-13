"""Exact checks for sampled phases, switched paths and centered equality."""
from collections import Counter,defaultdict
from itertools import product
from random import Random
from curve_separated import (ZERO,ONE,add,scale,phase,conj,mul,coefficients,
                             norm_and_fourth,public,paths,SparseJoin,selected_paths)


def field():
    for a,b in product(range(8),repeat=2):
        assert mul(phase(a),phase(b))==phase(a+b)
        assert conj(phase(a))==phase(-a)
    print('eighth roots',64)


def freq(p,q):
    return Counter(p)+Counter(q)


def difference(plus,minus):
    z = Counter(plus)
    z.subtract(minus)
    return tuple(sorted((e,n) for e,n in z.items() if n))


def linked(p,q,edges):
    return (any(i==j for i,j in zip(p,q)) or
            any(edges[i][1]==edges[j][1] for i,j in zip(p[:-1],q[:-1])))


def connected(group,edges):
    reached = {0}
    Q = [0]
    for i in Q:
        for j in range(len(group)):
            if j not in reached and linked(group[i],group[j],edges):
                reached.add(j)
                Q.append(j)
    return len(reached)==len(group)


def switches():
    # Four layers. Middle paths may meet without using a common edge.
    edges = [(0,0),(1,1),(0,0),(1,0),(0,1),(1,1),
             (0,0),(0,1),(1,0),(1,1),(0,0),(1,1)]
    groups = [range(2),range(2,6),range(6,10),range(10,12)]
    routes = [p for p in product(*groups)
              if all(edges[x][1]==edges[y][0] for x,y in zip(p,p[1:]))]
    buckets = defaultdict(list)
    for p in routes:
        buckets[p[0],p[-1]].append(p)
    terms = defaultdict(list)
    crossed = 0
    for p,q in product(routes,repeat=2):
        pos = freq(p,q)
        for f in buckets[p[0],q[-1]]:
            for g in buckets[q[0],p[-1]]:
                delta = difference(pos,freq(f,g))
                if not delta:
                    assert linked(p,q,edges)
                    if set(p).isdisjoint(q):
                        crossed += 1
                terms[delta].append((p,q))
    # Only nonconstant frequencies contribute to variance. Components
    # of two trace terms with opposite frequencies have to communicate.
    variance = 0
    for delta,rows in terms.items():
        if not delta:
            continue
        opposite = terms[tuple((i,-d) for i,d in delta)]
        for a,b in product(rows,opposite):
            assert connected(a+b,edges)
            variance += 1
    assert variance and crossed
    rng = Random(77)
    for _ in range(24):
        xi = [rng.randrange(8) for _ in edges]
        result = ZERO
        for delta,rows in terms.items():
            result = add(result,scale(phase(sum(xi[i]*d for i,d in delta)),len(rows)))
        assert result==norm_and_fourth(coefficients(routes,xi))[1]
    print('routes, fourth mean, disjoint switches, variance',len(routes),len(terms[()]),crossed,variance)


def equality():
    # Flatten every assignment of the two private words on each side.
    mat = {(0,0):ONE,(0,1):phase(1),(1,1):phase(7)}
    f,t = norm_and_fourth(mat)
    for V in (2,3,4):
        rows = list(product(range(V),repeat=2))
        full = {}
        for i,x in enumerate(rows):
            for j,y in enumerate(rows):
                val = ZERO
                for (a,b),m in mat.items():
                    val = add(val,scale(m,V*int(x[a]==y[b])-1))
                full[i,j] = val
        ff,tt = norm_and_fourth(full)
        assert ff==scale(f,(V-1)*len(rows)**2)
        assert tt==scale(t,(V-1)*len(rows)**4)
    print('centered moments checked for word sizes',2,3,4)


def joint():
    rng = Random(933)
    n,bits,h,k = 256,8,3,16
    raw = [(rng.randrange(n),rng.randrange(n)) for _ in range(2*n*k)]
    signs = [rng.randrange(8) for _ in raw]
    for v in (1,2,3,4):
        q = 1<<v
        a,b = public(n,raw,bits,h,v)
        cand = list(paths(a,b))
        mat = coefficients(cand,signs)
        f,t = norm_and_fourth(mat)
        assert f[1]==-f[3] and t[1]==-t[3] and f[2]==t[2]==0
        d = SparseJoin(a,b,signs,v)
        visits = 0
        for i in range(2*n):
            visits += d.update(0,i,raw[i][0]>>(bits-v))
            j = len(raw)-1-i
            visits += d.update(1,j,raw[j][1]>>(bits-v))
        assert visits==len(a)+len(b)
        direct = [p for p in cand if raw[p[0]][0]==raw[p[-1]][1]]
        assert list(selected_paths(a,b,*d.words))==direct
        truth = ZERO
        for path in direct:
            truth = add(truth,phase(sum(signs[e] for e in path)))
        assert d.selected==truth
        work = 0
        for j in range(40):
            exact = ZERO
            for (x,y),c in mat.items():
                exact = add(exact,scale(c,q*int(d.words[0][x]==d.words[1][y])-1))
            assert d.score()==exact
            side = j%2
            index = rng.choice(sorted(d.index[side]))
            work += d.update(side,index,rng.randrange(q))
        print('V, public, true, input rows, updates, norm',q,len(cand),len(direct),
              visits,work,f)


if __name__=='__main__':
    field()
    switches()
    equality()
    joint()
