"""Check slot enumeration, overlap charges, circle packing and ring shortening."""
from collections import Counter
from itertools import product
from random import Random
import curve_circle_walk as walk
from curve_ring_batch import refine


def gap_test():
    count = 0
    for h in (2,3):
        q,w,e = 1<<h,4,2
        for mask in range(1,1<<q):
            fixed = [i for i in range(q) if mask>>i&1]
            boost = 0
            for i in range(1,h):
                u = sum(j%(1<<i)==0 for j in fixed)
                boost += max(u-1,0)*(w+e*(i==h-1))
            for cuts in product((0,1),repeat=len(fixed)):
                # A one denotes an interval for which the uniform term is used.
                if not any(cuts):
                    assert boost<=w*(q-h-1)+e
                    continue
                starts = [i for i,v in enumerate(cuts) if v]
                lengths = []
                for j,i in enumerate(starts):
                    l = (fixed[i]-fixed[(starts[j-1]+1)%len(fixed)])%q
                    lengths.append(l)
                charge = sum(w*bin(l).count('1')-e*(l>=q//2) for l in lengths)
                assert boost-w*sum(lengths)<=(len(starts)-1)*((h-1)*w+e)-charge
                count += 1
    print('gap charges',count)


class Logged(Random):
    def __init__(self,seed):
        super().__init__(seed)
        self.history = []

    def randrange(self,n):
        x = super().randrange(n)
        self.history.append(x)
        return x


def random_mate(n,rng):
    t = list(range(n))
    rng.shuffle(t)
    mate = [0]*n
    for i,x in enumerate(t):
        mate[x] = t[i^1]
    return mate


def exhaustive():
    rng = Random(90)
    rows = total = 0
    original = walk.sample
    for h in (2,3):
        for seed in range(24):
            q,w,e = 1<<h,1,seed%2
            B,D = 6,4
            mate = random_mate(B*D,rng)
            adj,_ = walk.boxes(mate,D)
            host,start = walk.live_edges(adj,mate,set())
            layers = [[] for _ in range(q)]
            def logged(*args):
                row = original(*args)
                layers[args[4]].append(row)
                return row
            rand = Logged(seed)
            stats = dict(overflow=0,rows=0)
            walk.sample = logged
            try:
                got = Counter(map(tuple,walk.generate(mate,host,start,list(range(B)),
                                                       D,h,w,e,3,rand,10**6,10**6,stats)))
            finally:
                walk.sample = original
            assert not stats['overflow']
            assert all(len(layer)==2*B for layer in layers)
            colors = {}
            offset = 0
            for i in range(1,h):
                for j in range(0,q,1<<i):
                    colors[i,j] = rand.history[offset:offset+B]
                    offset += B
            expected = Counter()
            def brute(verts,trail):
                j = len(verts)-1
                if j<q:
                    for a,b,path in layers[j]:
                        if verts[j]==a:
                            brute(verts+[b],trail+path)
                elif verts[-1]==verts[0]:
                    for i in range(1,h):
                        if len({colors[i,t][verts[t]] for t in range(0,q,1<<i)})>1:
                            return
                    expected[tuple(trail)] += 1
            for x in start:
                brute([x],[])
            assert expected==got
            total += sum(got.values())
            rows += 1
    print('exhaustive instances, matching candidates',rows,total)


def validate(mate,D,cycles):
    used = set()
    B = len(mate)//D
    for c in cycles:
        assert len(c)>=2
        for i,x in enumerate(c):
            y = c[i-1]
            assert x not in used
            used.add(x)
            if x*B//len(mate)==y*B//len(mate):
                assert abs(x-y)==1
            else:
                assert mate[x]==y
    return len(used)


def circles():
    for h,par in ((2,(1,1,4,4)),(3,(1,1,6,8)),(4,(1,1,5,16))):
        rng = Random(37)
        mate = random_mate(32768,rng)
        cycles,s = walk.pack(mate,rng,h,32,par,4,16)
        assert cycles and s['rounds']>=2
        print('circle height, cycles, covered',h,len(cycles),validate(mate,32,cycles),s)
    cycles,s = walk.pack(mate,rng,2,32,(2,1,4,32),2,8,budget=1)
    assert not cycles and s['overflow']>0
    print('truncated groups',s['overflow'])
    rng = Random(123)
    mate = random_mate(8206,rng)
    cycles,s = walk.pack(mate,rng,2,16,(1,0,3,8),4,10)
    assert cycles
    print('unequal boxes',len(cycles),validate(mate,16,cycles))


def replace():
    rng = Random(9)
    L,k = 32768,3
    old = [list(range(i*L,(i+1)*L)) for i in range(k)]
    pairs = [(u,u+1 if (u+1)%L else u+1-L) for c in old for u in c]
    pairs.extend((rng.randrange(k*L),rng.randrange(k*L)) for _ in range(k*L))
    def solve(length,arcs):
        return walk.replacement(length,arcs,rng,h=2,D=32,params=(1,0,6,8),rounds=6,target=22)
    out = refine(pairs,old,k*L,k,6000,solve)
    used = set()
    assert len(out)>=2*k
    for c in out:
        assert 1<len(c)<=L//2 and any(e>=k*L for e,s in c)
        for i,(e,s) in enumerate(c):
            x = pairs[e][s<0]
            j,t = c[i-1]
            assert x not in used and pairs[j][t>0]==x
            used.add(x)
    print('old, new, max length, covered',k,len(out),max(map(len,out)),len(used))


def stack_cases():
    # The reserved edge is on a short outer cycle. A larger inner cycle
    # survives the deletion of a backtrack, and is the one to return.
    arcs = [(0,1),(1,2),(2,3),(3,4),(4,1),(1,0),(3,5)]
    mate = [i^1 for i in range(2*len(arcs))]
    label = [u for edge in arcs for u in edge]
    assert walk.erase([0,2,4,12,13,6,8,10],mate,label)==[2,4,6,8]
    assert walk.erase([0,10],mate,label)==[0,10]
    for h in range(2,8):
        q = 1<<h
        assert q*2**28>=8*2**25*(h+1)
    print('nested pops, reversal, parallel pair checked')


def original():
    rng = Random(127)
    n = 16384
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(48*n)]
    out,stats = walk.independent(n,pairs,rng,h=2,D=16,
                                 params=(1,0,5,8),rounds=5,target=11)
    assert out
    used = set()
    for c in out:
        assert any(e>=32*n for e,s in c) and any(e<32*n for e,s in c)
        for i,(e,s) in enumerate(c):
            x = pairs[e][s<0]
            f,t = c[i-1]
            assert x==pairs[f][t>0] and x not in used
            used.add(x)
    assert walk.long_path(20,[(0,1)]*80,80)==([],[])
    assert walk.independent(256,[(0,0)]*(48*256),rng)[0]==[]
    print('independent n, cycles, max length, covered',n,len(out),max(map(len,out)),len(used))


if __name__=='__main__':
    gap_test()
    exhaustive()
    circles()
    replace()
    stack_cases()
    original()
    for h in range(2,81):
        a = 4*h*h+500
        w,e,length,mu = walk.plan(1<<a,h)
        assert (1<<((h+1)*w-e))==mu
        assert mu*(length*(1<<h)+2)**2*4096<=1<<a
    print('asymptotic integer plans',79)
