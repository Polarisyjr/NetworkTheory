"""Check prefix pairing, post-selection XOR, original labels and grid lifts."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random
from curve_prefix_pack import expand,pack,plan,stage
from curve_grid import cube
from curve_bridge import draw,lift


def charges():
    # Each ordered chain has t-1 internal equalities. Two terminal
    # variables must fall in a common cell. Cell sizes are 1, 2 and 3.
    cell = [0,1,1,2,2,2]
    S = len(cell)
    sizes = Counter(cell)
    for t in (1,2,3):
        total = closed = 0
        for x in product(range(S),repeat=2*t):
            if any(x[j]!=x[j+1] for j in range(1,2*t-1,2)):
                continue
            if cell[x[0]]==cell[x[-1]]:
                total += F(1,sizes[cell[x[0]]])
            closed += x[0]==x[-1]
        assert total==closed==S**t
    # Conditional independence of both surviving suffixes, for a complete
    # binary merge with a leftover and a nontrivial prefix test.
    counts = Counter()
    for y in product(range(4),repeat=3):
        rows = [(0,v,[(i,1)]) for i,v in enumerate(y)]
        out = stage(rows,4,2)
        assert len(out)==1
        a,b,p = out[0]
        counts[p[0][0],p[1][0],a//2,a%2,b%2] += 1
    for i,j,c,r,s in counts:
        assert len({counts[i,j,c,x,y] for x,y in product(range(2),repeat=2)})==1
        assert counts[i,j,c,0,0]>0
    for l in (32,64,128,256,1024,4096):
        n,d = 1<<l,(l+1)**2
        a,b,rs,L = plan(n,d)
        slots = L*(1+a*b)
        for r in rs:
            slots *= r
        assert slots<=n//2
        if l>=1024:
            assert slots>=n//4 and L>=d*(1+a*b)**2//2 and min(rs)>1
    # Residual budget for a binary merge, all uneven child lengths.
    for a in range(1,128):
        for b in range(a,256):
            assert (a+b).bit_length()>=a.bit_length()+1
    # Exact weighted count over ordered tuples with signs, including j=1.
    # This does not assume one depth for all tokens.
    from itertools import permutations
    for R in (1,4,64):
        S = 5
        lengths = (1,1,2,3,7,15)
        Z = 256*R
        weight = lambda x: F(1,Z**(x.bit_length()-1))
        old = sum(weight(x) for x in lengths)/S
        new = old
        for j in range(2,len(lengths)+1):
            for seq in permutations(lengths,j):
                # Each length multiset represents distinct records.
                new += 2**j*weight(sum(seq))/S**j
        assert new<=(1+F(1,R))*old
    print("unequal cells, independent suffixes, integer plans, weighted tuples OK")


def verify(pairs,cycles,limit):
    used = set()
    for path in cycles:
        assert 1<=len(path)<=limit
        vertices = []
        for e,s in path:
            assert s in (-1,1) and e not in used
            used.add(e)
            u,v = pairs[e][::s]
            if not vertices:
                vertices.append(u)
            assert u==vertices[-1]
            vertices.append(v)
        assert vertices[0]==vertices[-1] and len(set(vertices))==len(path)
    return used


def run(n,pairs,d,rng,shape):
    a,b,rs,L = shape
    q = 2<<len(rs)
    paths,stats = pack(n,pairs,d,rng,shape)
    assert stats.get('kept',0)>0
    used = verify(pairs,paths,q*(1+2*b.bit_length()))
    g = 1
    for r in rs:
        g *= r
    width = g*L
    for x,y,r in zip(stats['counts'],stats['counts'][1:],rs):
        assert 0<=x-2*y<=width*r
    assert sum(e>=len(pairs)//2 for e in used)==q*stats['kept']
    print(n,q,stats['counts'],stats['candidates'],stats['kept'],
          len(paths),len(used),max(map(len,paths)))
    return paths


if __name__=='__main__':
    charges()
    # One closed quotient walk becomes three disconnected cycles after XOR.
    pairs = [(0,1),(0,2),(1,3),(2,4),(1,1),(2,2),(3,4),(3,4)]
    parent = {0:None,1:(0,0),2:(0,1),3:(1,2),4:(2,3)}
    circuits = expand(pairs,parent,[(i,1) for i in range(4,8)])
    assert len(circuits)==3 and verify(pairs,circuits,2)==set(range(4,8))
    print('labels q stages candidates kept cycles covered longest')
    for L in (3,4,6):
        n,edges = cube(L,L+123)
        N = 2*len(edges)
        d = (N+1).bit_length()**2
        rng = Random(123+L)
        pairs,paths = draw(n,edges,N*d,12,rng)
        r = {3:1,4:2,6:3}[L]
        out = run(N,pairs,d,rng,(2,1,[2]*r,N//(6*2**r)))
        cols = lift(edges,paths,out)
        assert any(cols)
        peak = max(Counter(e for c in cols for e in c).values())
        print('grid',L,'nonempty',sum(map(bool,cols)),'peak',peak)
    for n,d,a,b,t in [(1024,64,3,1,1),(8192,64,4,1,2),
                      (8192,64,4,1,3),(32768,48,4,3,4)]:
        rng = Random(n+71)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*d)]
        run(n,pairs,d,rng,(a,b,[2]*t,n//(2*(1+a*b)*2**t)))
        del pairs
