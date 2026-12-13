"""Enumerate shared right arcs, private words and compressed midpoint tables."""
from collections import Counter
from itertools import combinations, product
from random import Random
from curve_midpoint_bits import (plan,halves,feasible,compile_index,replay,
                                 witness,encode,decode)


def conditional():
    # All-zero pinned path. Costs count independent bit equalities after
    # both ports of each common edge have already been fixed.
    cases = 0
    for bits,h in [(4,3),(7,3),(8,3),(12,3)]:
        w,cuts = plan(bits,h)
        length = w<<(h-1)
        d = bits+2
        for v in range(bits-cuts[-2]+1):
            def cost(mask):
                total = 0
                for bit in range(d):
                    parent = list(range(2*length+1))
                    def root(t):
                        while parent[t]!=t:
                            t = parent[t]
                        return t
                    def same(x,y):
                        parent[root(x)] = root(y)
                    for i in range(length):
                        if (mask>>i)&1:
                            same(2*i,2*length)
                            same(2*i+1,2*length)
                    before = len(set(map(root,parent)))
                    same(0,2*length)
                    for j in range(1,length):
                        same(2*j-1,2*j)
                    for i,c in enumerate(cuts[:-1]):
                        if c>bit:
                            step = w<<i
                            for j in range(0,length,step):
                                same(2*j,2*(j+step)-1)
                    if bit<bits-v:
                        same(2*length-1,2*length)
                    total += before-len(set(map(root,parent)))
                return total
            base = cost(0)
            logu = (bits-cuts[-2])//2
            assert length*(1+d)-base==v-logu
            for mask in range(1<<(length-1)):
                # No common last edge.
                touch = [j for j in range(1,length)
                         if mask>>(j-1)&1 or mask>>j&1]
                f = bin(mask).count('1')
                late = len(touch)-f
                refund = sum((cuts[i]-cuts[i-1])*sum(j%(w<<i)==0 for j in touch)
                             for i in range(1,h))
                ratio = base-cost(mask)-f*(d+1)
                assert ratio==-f-d*late+refund
                runs = []
                i = 0
                while i<length:
                    if mask>>i&1:
                        j = i+1
                        while mask>>j&1:
                            j += 1
                        runs.append(j-i)
                        i = j
                    else:
                        i += 1
                assert len(runs)-(mask&1)==late
                bound = (cuts[-2]-d)*late-f+sum(
                    (cuts[i]-cuts[i-1])*(l//(w<<i)) for l in runs for i in range(1,h))
                assert ratio<=bound
                cases += 1
    print('right-half rank identities and bounds',cases)


def private_words():
    # Multiple right IDs may be compatible. A successful witness must use
    # distinct right IDs, even if several require the same hidden value.
    v = 4
    neighbors = [(0,1),(0,2),(2,3),(0,3),(1,)]
    labels = [0,1,1,2,3]
    trials = list(product(range(v),repeat=4))
    tested = 0
    for t in range(1,5):
        for pick in combinations(range(len(labels)),t):
            assignments = list(product(*(neighbors[i] for i in pick)))
            valid = [a for a in assignments if len(set(a))==t]
            ok = sum(any(all(word[j]==labels[i] for i,j in zip(pick,a)) for a in valid)
                     for word in trials)
            assert ok*v**t<=len(valid)*len(trials)
            tested += 1
    print('distinct private slots',tested,len(trials))


def code():
    rng = Random(511)
    successes = 0
    for size,t,budget,count,width in [(33,2,16,16,2),(2000,6,48,120,5),(8000,15,120,64,7)]:
        order = list(range(size))
        good = set(range(count))
        for _ in range(80):
            rng.shuffle(order)
            msg = encode(order,good,budget,t,width)
            if msg is not None:
                recovered = decode(order,budget,t,width,msg)
                assert len(msg)<=t*(width+6) and len(recovered&good)>=t
                successes += 1
    assert successes>200 and encode([0],set(),4,1,0) is None
    print('successful short codes',successes)


def shared():
    bits,h,n = 8,3,768
    w,cuts = plan(bits,h)
    k = w<<h
    rng = Random(457)
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(2*k*n)]
    previous,first = set(),None
    for v in range(5):
        visible = 1<<(bits-v)
        left,right = halves(n,pairs,bits,h,v)
        public = pairs[:-2*n]+[(x,y%visible) for x,y in pairs[-2*n:]]
        assert halves(n,public,bits,h,v)==(left,right)
        order = feasible(left,right,visible)
        assert previous<=set(order)
        previous = set(order)
        full = witness(left,right,pairs,bits,k,n)
        if first is None:
            first = full
        assert full==first
        good = {p for p,path in full}
        assert good<=previous and len(good)==len(full)
        rng.shuffle(order)
        t,budget,low = 24,n,1
        msg = encode(order,good,budget,t,low)
        keep = decode(order,budget,t,low,msg)
        assert len(keep&good)>=t and len(keep)<=budget
        idx = compile_index(left,right,visible)
        for shift in range(1<<v):
            altered = pairs[:-2*n]+[(x,(y+shift*visible)%n) for x,y in pairs[-2*n:]]
            want = Counter(replay(left,right,altered,bits))
            got = Counter()
            for j in range(len(altered)-2*n,len(altered)):
                d = (altered[j][1]%(1<<bits))//visible
                for i,z,path in idx.get((j,d),()):
                    assert path[0]==i and path[-1]==j
                    assert altered[i][0]%(1<<bits)==altered[j][1]%(1<<bits)
                    assert altered[path[k//2]][0]==z
                    assert all(altered[e][1]==altered[f][0] for e,f in zip(path,path[1:]))
                    got[(i,z),path] += 1
            assert got==want
        print('hidden, list, hits, index, encoded, recovered',v,len(order),len(good),
              sum(map(len,idx.values())),len(msg),len(keep&good))


if __name__=='__main__':
    conditional()
    private_words()
    code()
    shared()
