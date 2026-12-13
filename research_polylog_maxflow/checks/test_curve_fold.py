"""Check regularity, implicit expansion, signed cancellation and actual ports."""
from collections import Counter
from itertools import permutations,product
from math import isqrt
from random import Random
from curve_fold import make,circle,sample_cycles,plan,Table,partition


def pairings(items):
    if not items:
        yield ()
    for i in range(1,len(items)):
        for rest in pairings(items[1:i]+items[i+1:]):
            yield ((items[0],items[i]),)+rest


def swap_means():
    # The odd dummy represents the one unmatched position. By relabeling
    # images we need only the identity initial permutation.
    for k in range(2,10):
        trials = 0
        diff = Counter()
        for pairs in pairings(tuple(range(k+k%2))):
            trials += 1
            for x,y in pairs:
                if y==k:
                    continue
                diff[x,x] += 1
                diff[y,y] += 1
                diff[x,y] -= 1
                diff[y,x] -= 1
        for x,y in product(range(k),repeat=2):
            assert diff[x,y]*(k-1+k%2)==trials*(k*(x==y)-1)
    print('pair swap means, last size and trials',k,trials)


def permutations_exact():
    # Rows x supply x's own p[x] slots to a single midpoint bucket.
    for counts in ((1,2),(2,2,1),(3,1,2),(7,)):
        slots = [i for i,c in enumerate(counts) for _ in range(c)]
        mass,m1,m2 = Counter(),Counter(),Counter()
        trials = 0
        for pi in permutations(range(len(slots))):
            trials += 1
            fix = Counter()
            for i,j in enumerate(pi):
                mass[slots[i],slots[j]] += 1
                if i==j:
                    fix[slots[i]] += 1
            for x,c in fix.items():
                m1[x] += c
                m2[x] += c*c
        for x,a in enumerate(counts):
            for y,b in enumerate(counts):
                assert mass[x,y]*len(slots)==trials*a*b
            assert m1[x]*len(slots)==trials*a
            assert m2[x]*trials-m1[x]**2<=m1[x]*trials
        print('bucket sizes, permutations',counts,trials)


def check_table(t):
    assert t is not None
    d = len(t.levels[0][0])
    assert len(t.stats)==len(plan(t.n.bit_length()-1))
    for i,rows in enumerate(t.levels):
        assert len(rows)<<i==t.n
        indeg = Counter()
        for x,row in rows.items():
            assert len(row)==d<<i and all(t.moves[i][x])
            for a in row:
                assert t.start[a]==x
                indeg[t.end[a]] += 1
        assert set(indeg)==set(rows) and set(indeg.values())=={d<<i}
        if i+1<len(t.levels):
            new = t.levels[i+1]
            m = Counter(e for row in new.values() for a in row for e in t.parts[a])
            assert all(m[a]==(4 if x in new else 0) for x,row in rows.items() for a in row)


def all_pairs():
    rng = Random(10)
    n = 16
    rows = [[(y,(x,y)) for y in range(n) for _ in range(4)] for x in range(n)]
    t = make(rows,1,rng)
    check_table(t)
    paths = []
    vol,net = Counter(),Counter()
    for x,y in product(range(n),repeat=2):
        p = t.route(x,y,rng)
        w = rng.randrange(-4,5)
        paths.append((p,w))
        z = x
        for edge,s in t.expand(p):
            assert edge[s<0]==z
            z = edge[s>0]
            vol[edge] += abs(w)
            net[edge] += s*w
        assert z==y
    actual,signed = t.loads(paths)
    assert actual=={e:v for e,v in vol.items() if v}
    assert signed=={e:v for e,v in net.items() if vol[e]}
    p = paths[0][0]
    total,flow = t.loads([(p,2),(p,-2)])
    assert sum(total.values()) and not any(flow.values())
    assert make([[(i,i)] for i in range(8)],0,rng) is None
    print('all pairs, absolute and signed',len(paths),sum(actual.values()),sum(map(abs,signed.values())))


def fragment_bound(t,label,mate,paths,warm):
    # Last record of the left half of every route. Re-expand to every cut
    # and charge the first actual movement of each nonempty fragment.
    h = len(t.levels)
    cut = [p[h-1] for _,_,p in paths]

    def moves(records):
        return [k if s>0 else mate[k] for k,s in t.expand(records)]

    original = moves(cut)
    visits = Counter()
    for k in original:
        visits[label[k]] += 1
        visits[label[mate[k]]] += 1
    peak = max(visits.values())
    counts = []
    for i in reversed(range(h)):
        rows = t.levels[i]
        assert len(cut)==t.n<<(h-i-1)
        assert moves(cut)==original
        charged = Counter()
        for a,s in cut:
            first = t.start[a] if s==1 else t.end[a]
            assert first in rows
            steps = moves([(a,s)])
            assert len(steps)<=1<<(warm+i)
            if steps:
                assert label[steps[0]]==first
                charged[first] += 1
        counts.append(sum(charged.values()))
        assert all(charged[x]<=visits[x] for x in charged)
        assert len(original)<=counts[-1]<<(warm+i)
        assert counts[-1]<=len(rows)*peak
        if i:
            finer = []
            for a,s in cut:
                x,y = t.parts[a]
                if s<0:
                    x,y = y,x
                finer.extend(((x,1),(y,-1)))
            cut = finer
    print('final movements, peak incidence, nonempty fragments',len(original),peak,counts)


def variable_schedule():
    rng = Random(17)
    n = 128
    t = Table(n)
    current = {x:[t.arc(x,y,None if x==y else x*n+y)
                  for y in range(n)] for x in range(n)}
    score = [int(key is not None) for key in t.keys]
    groups = [list(current)]
    sizes = []
    for i,(fraction,r,copies) in enumerate([(4,2,3),(1,2,1),(2,2,5)]):
        bins,groups = partition(groups,r*fraction,True,rng)
        bins = {x:j for x,j in bins.items() if j<r}
        groups = [g for g in groups if g[0] in bins]
        expected = sum(score[b] for x in bins for b in current[x])
        current = t.square(current,bins,copies,rng)
        score.extend(score[x]+score[y] for x,y in t.parts[len(score):])
        assert sum(score[b] for row in current.values() for b in row)==2*copies*expected
        sizes.append((len(current),len(next(iter(current.values())))))
    print('variable retention and copies',sizes)



def ring():
    n,D = 8192,16
    rng = Random(n)
    p = list(range(n))
    rng.shuffle(p)
    mate = [0]*n
    for i,x in enumerate(p):
        mate[x] = p[i^1]
    t,label,reserved = circle(mate,D,2,2,rng)
    check_table(t)
    print('layers and choices',t.stats)
    # Choose remaining requests using the past. The next random choices
    # are generated only after both endpoints have been selected.
    remaining = list(range(t.n))
    last = 0
    paths = []
    for x in range(t.n):
        y = remaining.pop(last%len(remaining))
        path = t.route(x,y,rng)
        last = sum(a for a,s in path)
        paths.append((x,y,path))
    volume,signed = t.loads((p,1) for x,y,p in paths)
    vol,net = Counter(),Counter()
    for x,y,path in paths:
        for k,s in t.expand(path):
            port = k if s==1 else mate[k]
            assert label[port]==x
            x = label[mate[port]]
            vol[k] += 1
            net[k] += s
        assert x==y
    assert volume==dict(vol) and signed==dict(net)
    print('adaptive permutation, entries, steps, peak',len(paths),len(t.parts),
          sum(vol.values()),max(vol.values()))
    fragment_bound(t,label,mate,paths,2)
    for size in (len(reserved),len(reserved)//16):
        chosen,pool,bound,actual = sample_cycles(mate,t,label,reserved,rng,size)
        for boxes,c in pool:
            assert len(c)==len(set(c))
            assert len(c)>=2 and mate[c[0]] in c
            for i,x in enumerate(c):
                y = c[i-1]
                if label[x]==label[y]:
                    assert abs(x-y)==1
                else:
                    assert mate[x]==y
        assert chosen and sum(map(len,chosen))==len(set(x for c in chosen for x in c))
        print('sample, volume cap, simple load, disjoint, coverage',
              size,bound,actual,len(chosen),sum(map(len,chosen)))


if __name__=='__main__':
    for a in range(1,4097):
        bits = plan(a)
        assert sum(bits)+len(bits)-1==a and abs(len(bits)-isqrt(4*a))<=5
    print('integer plans',4096)
    swap_means()
    permutations_exact()
    all_pairs()
    variable_schedule()
    ring()
