"""Full-table reference, open and closed overlap masks, and junction accounting."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from curve_block_stream import pack,plan
from curve_sieve import join
from curve_grid import cube
from curve_bridge import draw,lift
from test_curve_prefix_pack import verify


def full(n,pairs,w,cuts):
    # No group filtering until all unrestricted paths of length w are present.
    blocks = []
    j = 0
    for _ in range(1<<len(cuts)):
        paths = None
        for _ in range(w):
            layer = [(*pairs[e],(e,)) for e in range(j,j+2*n)]
            paths = layer if paths is None else list(join(paths,layer,0))
            j += 2*n
        blocks.append(paths)
    peak = max(map(len,blocks))
    for c in cuts[1:]:
        blocks = [list(join(left,right,c)) for left,right in zip(blocks[::2],blocks[1::2])]
        peak = max(peak,max(map(len,blocks)))
    return [row for x,y,row in join(*blocks,n.bit_length()-1)],peak


def masks():
    for a in (8,10,12):
        w,cuts = plan(a)
        n = 1<<a
        group = 1<<w
        for closed in (False,True):
            k = w<<len(cuts) if closed else w<<(len(cuts)-1)
            vertices = set(range(k+int(not closed)))
            marks = [set(range(0,len(vertices),w<<i)) for i in range(1,len(cuts))]
            delta = [y-x for x,y in zip(cuts,cuts[1:])]
            def completions(fixed):
                count = (n>>cuts[-1])**len(vertices-fixed)
                for i,(S,d) in enumerate(zip(marks,delta)):
                    free = len(vertices-fixed-S)
                    free += int((closed or i>0) and not fixed&S)
                    count <<= d*free
                return count
            mean = F((2*n)**k*completions(set()),n**(2*k))
            if closed:
                assert mean==F(n,1<<(k-1).bit_length())
            else:
                assert mean<=n
            for mask in range(1,(1<<k)-int(closed)):
                share = [bool(mask>>i&1) for i in range(k)]
                fixed = set()
                runs = []
                for i,x in enumerate(share):
                    if x and (not (closed or i) or not share[i-1]):
                        l = 0
                        while (closed or i+l<k) and share[(i+l)%k]:
                            l += 1
                        runs.append(l)
                        fixed.update((i+j)%len(vertices) for j in range(l+1))
                assert len(fixed)==sum(runs)+len(runs)
                free = k-sum(runs)
                ratio = F((2*n-1)**free*completions(fixed),n**(2*free))/mean
                z = F(1<<cuts[-1],n)
                def D(l):
                    return l-sum(d*(l//(w<<i)) for i,d in enumerate(delta,1))
                bound = z**(len(runs)-1)*prod(F(2)**(-D(l)) for l in runs)
                if not closed:
                    bound *= F(group,n)
                assert ratio<=bound
    print('open and circular shared-layer masks OK')


def junctions():
    # A layer has a junction if two known IDs start there at the same vertex.
    # Count paths using the old IDs and enforce only adjacency on each old run.
    rng = Random(2026)
    total = 0
    for d,k in [(3,6)]*50+[(5,5)]*12:
        old = [tuple(rng.randrange(3) for i in range(k)) for _ in range(d)]
        rows = [{(x[i],x[(i+1)%k],j%2) for j,x in enumerate(old)} for i in range(k)]
        def cost(sets):
            return sum(len({x[0] for x in r})<len(r) for r in sets)
        J = cost(rows)
        new = tuple(rng.randrange(3) for i in range(k))
        for mask in range(1,1<<k):
            S = [bool(mask>>i&1) for i in range(k)]
            starts = sum(x and not S[i-1] for i,x in enumerate(S))
            count = 0
            for seq in product(*(list(r) if x else [None] for r,x in zip(rows,S))):
                if all(not x or not seq[i-1] or x[0]==seq[i-1][1] for i,x in enumerate(seq)):
                    count += 1
            assert count<=d**(max(1,starts)+J)
            extended = [r if S[i] else r|{(new[i],new[(i+1)%k],2)}
                        for i,r in enumerate(rows)]
            hits = sum(not S[i] and not S[i-1] and any(v[0]==new[i] for v in rows[i])
                       for i in range(k))
            assert cost(extended)<=J+starts+hits
            total += 1
    print('junction masks',total)


def sample(a,compare,seed,h=None):
    n = 1<<a
    w,cuts = plan(a,h)
    k = w<<len(cuts)
    rng = Random(seed)
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*2*k)]
    seen = []
    cycles,stats = pack(n,pairs,h,2,seen.append)
    assert stats['completed']==1<<w and stats['peak']<=2*n
    assert len(verify(pairs,cycles,k))==stats['covered']
    assert all(s==1 for c in cycles for _,s in c)
    assert all(len(path)==k and all(pairs[path[i-1]][1]==pairs[e][0]
               for i,e in enumerate(path)) for path in seen)
    users = defaultdict(set)
    for j,path in enumerate(seen):
        for e in path:
            users[e].add(j)
    square = sum(len(set().union(*(users[e] for e in path)))**2 for path in seen)
    assert len(seen)**2<=stats['selected']*square
    if compare:
        expected,big = full(n,pairs,w,cuts)
        assert sorted(expected)==sorted(seen)
        return stats['peak'],big
    print('iid',n,w,k,stats['peak'],stats['rows'],len(seen),stats['selected'],stats['covered'])


if __name__=='__main__':
    for L in (5,6,7):
        n,edges = cube(L,123+L)
        N = 2*len(edges)
        pairs,walks = draw(n,edges,N*96,12,Random(123+L))
        C,z = pack(N,pairs)
        assert len(verify(pairs,C,z['k']))==z['covered']
        cols = lift(edges,walks,C)
        assert any(cols)
        print('grid',N,z['peak'],z['found'],z['covered'],sum(map(bool,cols)))
    for a in list(range(8,4096))+[2**j for j in (12,16,32,64,128)]:
        w,cuts = plan(a)
        k = w<<len(cuts)
        assert 2*k<=a*a and (len(cuts)+1)*w-(cuts[-1]-cuts[-2]-w)==a-(k-1).bit_length()
    assert pack(256,[])[1]['insufficient']
    assert pack(256,[(0,0)]*(256*32))[1]['overflow']
    masks()
    junctions()
    ratios = [sample(8+(i%3),True,552+i) for i in range(18)]
    print('18 exact lists, largest group/full tables',*map(max,zip(*ratios)))
    for a,h in ((11,4),(13,5),(13,3)):
        print("group/full",a,h,*sample(a,True,222+a,h))
    for a in (8,10,12,14):
        sample(a,False,222+a)
