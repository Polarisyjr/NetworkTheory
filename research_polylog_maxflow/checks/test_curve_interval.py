"""Exact trace moments by graph enumeration and by canonical walks."""
from collections import Counter,defaultdict,deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations,product
from math import prod


def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def direct(n,length,q):
    # Scale each centered entry by n.
    total = 0
    for dest in product(range(n),repeat=2*n*length):
        B = [[int(i==j) for j in range(n)] for i in range(n)]
        for s in range(length):
            A = [[-2]*n for i in range(n)]
            for i in range(2*n):
                A[i//2][dest[2*n*s+i]] += n
            B = mul(B,A)
        S = mul(B,list(zip(*B)))
        T = S
        for j in range(q-1):
            T = mul(T,S)
        total += sum(T[i][i] for i in range(n))
    return Fraction(total,n**(2*n*length))


def encode(walk,length):
    seen = {0}
    tree = set()
    records = []
    for pos in range(0,len(walk)-1,length):
        jumps = []
        old = 0
        target = walk[pos]
        new = False
        for j in range(length):
            x,y = walk[pos+j:pos+j+2]
            pair = tuple(sorted((x,y)))
            if y not in seen:
                assert y==len(seen)
                seen.add(y)
                tree.add(pair)
                new = True
            elif pair in tree:
                assert not new
                target = y
                old += 1
            else:
                jumps.append((old,target,j,y))
                old,target,new = 0,y,False
        jumps.append((old,target,length,None))
        records.append(jumps)
    return records


def decode(records):
    walk = [0]
    tree = [[]]
    for jumps in records:
        start = 0
        for old,t,end,y in jumps:
            root = walk[-1]
            prev = {root:None}
            queue = deque([root])
            while t not in prev:
                x = queue.popleft()
                for z in tree[x]:
                    if z not in prev:
                        prev[z] = x
                        queue.append(z)
            back = []
            while t!=root:
                back.append(t)
                t = prev[t]
            assert len(back)==old<=end-start
            walk.extend(reversed(back))
            for _ in range(end-start-old):
                x = walk[-1]
                tree[x].append(len(tree))
                walk.append(len(tree))
                tree.append([x])
            if y is not None:
                assert y<len(tree)
                walk.append(y)
            start = end+1
    return walk


@lru_cache(None)
def row_moment(n,powers):
    acc = 0
    for x,y in product(range(n),repeat=2):
        acc += prod((n*((x==i)+(y==i))-2)**p for i,p in enumerate(powers))
    return Fraction(acc,n*n)


def canonical(n,length,q):
    depth = list(range(length))+list(range(length,0,-1))
    levels = depth*q+[0]
    classes = Counter()
    for choices in product(range(n),repeat=len(levels)-1):
        names = {}
        walk = []
        for x in zip(levels,choices+(choices[0],)):
            walk.append(names.setdefault(x,len(names)))
        classes[tuple(walk)] += 1
    total = 0
    nonzero = branching = excess = 0
    for walk,count in classes.items():
        levels_per_name = dict(zip(walk,levels))
        sizes = Counter(levels_per_name.values())
        ways = prod(prod(n-i for i in range(v)) for v in sizes.values())
        assert ways==count
        assert decode(encode(walk,length))==list(walk)
        rows = defaultdict(Counter)
        for x,y in zip(walk,walk[1:]):
            if levels_per_name[x]>levels_per_name[y]:
                x,y = y,x
            rows[x][y] += 1
        e = sum(map(len,rows.values()))
        chi = e-len(levels_per_name)+1
        assert chi>=0
        multi = [row for row in rows.values() if len(row)>1]
        assert len(multi)<=2*chi+4*q
        assert sum(map(len,multi))<=6*chi+10*q
        val = prod(row_moment(n,tuple(sorted(row.values()))) for row in rows.values())
        if val:
            nonzero += 1
            branching += bool(multi)
            excess += bool(chi)
            assert e<=q*length+3*chi+5*q
            assert all(sum(row.values())!=1 for row in rows.values())
        total += ways*val
    return total,(len(classes),nonzero,branching,excess)


def moments():
    for n,length,q in ((2,1,4),(2,2,3),(2,3,2),(3,1,4)):
        expected = direct(n,length,q)
        actual,stats = canonical(n,length,q)
        assert expected==actual
        print('moment',n,length,q,actual,stats)



def first_hits(g,pairs,chosen,known,extra,h):
    from curve_marks import continuations
    targets = [(i,pairs[e][0]) for p in chosen for i,e in enumerate(p)]
    assert len(set(targets))==len(targets)
    assert not set(targets)&extra
    marks = known|extra
    hits = Counter()
    products = []
    for p in chosen:
        nodes = [(i,pairs[e][0]) for i,e in enumerate(p)]
        observed = [x for x in nodes if x in known]
        ratio = 1
        for i,x in enumerate(observed):
            jumps = list(continuations(g,x,h,marks))
            ratio *= len(jumps)
            real = [(y,step) for y,step in jumps if y not in extra]
            assert len(real)==1 and real[0][0]==observed[(i+1)%len(observed)]
            step = real[0][1]
            assert step==(p+p)[x[0]:x[0]+len(step)]
            hits.update(y for y,step in jumps if y in extra)
        products.append(ratio)
    assert max(hits.values(),default=0)<=1
    return products,sum(hits.values())


def run(l,n,k,h):
    from random import Random
    from curve_bridge import draw,lift
    from curve_grid import cube
    from curve_marks import continuations,pack,recover,separate
    from curve_signal import prepare,truth
    from curve_hessian import Circuit
    rng = Random(900+l+k)
    if l:
        nv,E = cube(l,l+51)
        n = 2*len(E)
        pairs,walks = draw(nv,E,96*n,12,rng)
    else:
        pairs = [(rng.randrange(n),rng.randrange(n)) for i in range(n*(n+1).bit_length()**2)]
    g = prepare(n,pairs,k,1)
    complete = set(truth(g))
    chosen = list(separate(g,pairs,sorted(complete),h))
    assert chosen
    nodes = [[(i,pairs[e][0]) for i,e in enumerate(p)] for p in chosen]
    real = set(sum(nodes,[]))
    # Exact scalar propagation, zeroing values only at prescribed boundaries.
    mask = [set(col) for col in zip(*nodes)]
    F = Circuit(g)
    row = [None]*n
    for i,(d,ids,dest) in enumerate(g):
        after = [None]*n
        for j,y in enumerate(dest):
            x = j//d
            if (i%h==0 and (i,x) not in mask[i]):
                continue
            gate = F.idx[ids[j]]
            if i:
                gate = F.gate(True,row[x],gate)
            after[y] = F.gate(False,after[y],gate)
        row = after
    for i,x in sorted(mask[0]):
        F.add(row[x])
    for _ in range(4):
        z = [rng.randint(-3,3) for _ in F.source]
        total = sum(prod(z[F.idx[e]] for e in p) for p in chosen)
        assert F.apply(z,[0]*len(z))[0]==total
    # Different starting layers, and no synchronization of the omissions.
    known = set()
    for group in nodes:
        offset = rng.randrange(k)
        for j in range(0,k,h):
            known.add(group[(j+offset)%k])
    assert recover(g,known,h,1)[0]==set(chosen)
    # Target outgoing branches, with up to two false marks per trajectory.
    extra = set()
    for x in sorted(known):
        for y,path in continuations(g,x,h,known):
            assert y in known
        for y,path in continuations(g,x,h):
            if y not in real and len(extra)<2*len(chosen):
                extra.add(y)
                break
    weights,hits = first_hits(g,pairs,chosen,known,extra,h)
    assert hits==len(extra)
    selected,visits = recover(g,known|extra,h,16)
    assert selected<=complete
    assert all(p in selected for p,w in zip(chosen,weights) if w<=16)
    assert 2*len(set(chosen)&selected)>=len(chosen)
    cycles,stats = pack(g,pairs,known|extra,h,16)
    edges = [e for C in cycles for e,s in C]
    assert len(edges)==len(set(edges))==stats[1]
    assert 2*len(edges)>=len(chosen)
    for C in cycles:
        assert len(C)==len({pairs[e][0] for e,s in C})
        assert all(s==1 and pairs[C[i-1][0]][1]==pairs[e][0] for i,(e,s) in enumerate(C))
    if l:
        lift(E,walks,cycles)
    print('grid' if l else 'iid',n,k,h,len(complete),len(chosen),len(known),hits,stats)


def exhaustive():
    from curve_marks import recover,separate
    from curve_signal import prepare
    # Two binary trees per level rooted at the two selected trajectories.
    # At every level the second edge branches into a private label.
    k,n,h = 4,16,2
    pairs = []
    for s in range(n):
        for i in range(k):
            root = (s//8)*8
            j = s-root
            pairs.extend([(s,root+(2*j)%8),(s,root+(2*j+1)%8)])
    g = prepare(n,pairs,k,1)
    chosen = [tuple(ids[2*x] for d,ids,dest in g) for x in (0,8)]
    assert list(separate(g,pairs,chosen,h))==chosen
    patterns = [tuple(i for i in range(k) if b>>i&1) for b in range(1,1<<k)
                if all((b>>i&1) or (b>>((i+1)%k)&1) for i in range(k))]
    wrong = [(i,v) for v in (1,2,9,10) for i in range(k)]
    cases = tight = 0
    for a,b in product(patterns,repeat=2):
        known = {(i,0) for i in a}|{(i,8) for i in b}
        for extra in combinations(wrong,2):
            weights,hits = first_hits(g,pairs,chosen,known,set(extra),h)
            assert prod(weights)<=4
            result,_ = recover(g,known|set(extra),h,2)
            assert all(p in result for p,w in zip(chosen,weights) if w<=2)
            tight += (prod(weights)==4)
            cases += 1
    assert tight
    print('adversarial pairs of marks',cases,'product equality',tight)



def background():
    from random import Random
    from curve_marks import filtered,continuations,recover,separate
    from curve_signal import prepare
    n,k,h,r = 128,8,2,2
    H = (r+1)*h
    pairs = []
    for s in range(n):
        offset = (s//64)*64
        for i in range(k):
            pairs.extend([(s,offset+(2*s+b)%64) for b in (0,1)])
    g = prepare(n,pairs,k,1)
    chosen = [tuple(ids[2*x] for d,ids,dest in g) for x in (0,64)]
    assert list(separate(g,pairs,chosen,H))==chosen
    targets = [{(i,x) for i in range(k)} for x in (0,64)]
    T = set.union(*targets)
    outside = sorted(set(product(range(k),range(n)))-T)
    rng = Random(301)
    def bits(i):
        return bin(i).count('1')%2
    def bad(v,R):
        for x in targets[v]:
            for y,path in continuations(g,x,r*h):
                if len(path)!=r*h or pairs[path[0]][1]==x[1]:
                    continue
                nodes = [((x[0]+i+1)%k,pairs[e][1]) for i,e in enumerate(path)]
                assert T.isdisjoint(nodes)
                if all(not R.isdisjoint(nodes[j:j+h]) for j in range(0,len(nodes),h)):
                    return True
        return False
    totals = Counter()
    for rep in range(65):
        if not rep:
            # The first wrong jump ends in the background. An adversarial
            # mark two layers later makes this wrong jump survive.
            R = {(2,1),(6,16)}
            A = {(4,4)}
            true = {(i,x) for i,x in T if i%2==0}
        else:
            # Two distinct nonzero binary addresses are linearly independent.
            keys = [rng.randrange(1024) for i in range(5)]
            R = {x for i,x in enumerate(outside,1) if all(not bits(j&i) for j in keys)}
            true = {(i,x) for i,x in sorted(T) if i%2==0 or rng.randrange(2)}
            A = set(rng.sample(outside,3))-R
        marks = R|A|true
        raw = filtered(g,marks,h,0)
        kept = filtered(g,marks,h,H)
        good = [not bad(j,R) for j in range(2)]
        def possible(x,left):
            return left<=0 or any(possible(y,left-len(p)) for y,p in raw[x])
        for x,row in raw.items():
            assert kept[x]==[(y,p) for y,p in row if possible(y,H-len(p))]
        if not rep:
            assert all(good)
            assert len(kept[0,0])==2
            assert len(filtered(g,true|R,h,H)[0,0])==1
        count = 0
        result,_ = recover(g,marks,h,2**len(A),H)
        for j,group in enumerate(targets):
            sites = group&true
            assert all(kept[x] for x in sites)
            if good[j]:
                count += sum(len(kept[x])-1 for x in sites)
                assert chosen[j] in result
        assert count<=len(A)
        totals.update(good=sum(good),background=len(R),raw=sum(map(len,raw.values())),
                      filtered=sum(map(len,kept.values())),charged=count)
    print('lookahead trials',65,sorted(totals.items()))



def splice():
    """Compare the matched submatrix energy with explicit full words, including empty ends."""
    from curve_signal import prepare,truth
    from random import Random
    rng = Random(523)
    tested = open_words = 0
    n,k = 13,5
    for _ in range(8):
        pairs = [(s,rng.randrange(n)) for s in range(n) for j in range(2*k)]
        g = prepare(n,pairs,k,1)
        loops = list(truth(g))
        paths = []
        for v,bits in product(range(n),product(range(2),repeat=k)):
            loc = [v]
            word = []
            for b,(d,ids,dest) in zip(bits,g):
                index = d*loc[-1]+b
                loc.append(dest[index])
                word.append(ids[index])
            paths.append((tuple(word),loc))
        for i,j in combinations(range(k+1),2):
            left,right = {},{}
            for path in loops:
                x = pairs[path[i]][0]
                s = pairs[path[j-1]][1]
                if x not in left and s not in right:
                    left[x] = path[:i]
                    right[s] = path[j:]
            X = {x:[rng.randrange(-5,6) for z in range(3)] for x in left}
            Y = {s:[rng.randrange(-5,6) for z in range(3)] for s in right}
            M = [[int(x==s) for s in range(n)] for x in range(n)]
            for d,ids,dest in g[i:j]:
                after = [[0]*n for x in range(n)]
                for x,y in product(range(n),repeat=2):
                    for s in dest[d*y:d*y+d]:
                        after[x][s] += M[x][y]
                M = after
            energy = number = 0
            for path,loc in paths:
                x,s = loc[i],loc[j]
                if left.get(x)==path[:i] and right.get(s)==path[j:]:
                    energy += sum(a*b for a,b in zip(X[x],Y[s]))**2
                    number += 1
                    open_words += (loc[0]!=loc[-1])
            assert number==sum(M[x][s] for x in X for s in Y)
            assert energy==sum(M[x][s]*sum(a*b for a,b in zip(X[x],Y[s]))**2
                               for x in X for s in Y)
            tested += 1
    assert open_words
    print('matched interval energies',tested,'open paths',open_words)


if __name__=='__main__':
    moments()
    splice()
    exhaustive()
    background()
    for args in ((3,0,4,2),(4,0,5,2),(5,0,6,2),(0,1024,7,2),(0,4096,9,3)):
        run(*args)
