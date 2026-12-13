"""Exhaust switches and disclosure witnesses, then check original edge IDs."""
from collections import Counter
from itertools import product,permutations
from random import Random
from curve_chord_switch import (window,restore,diagram,circuits,adjacent,pair,
                                via_boxes,simple_cycles)
from curve_block_stream import pack


def matchings(ids):
    if not ids:
        yield []
        return
    x = ids[0]
    for i in range(1,len(ids)):
        for tail in matchings(ids[1:i]+ids[i+1:]):
            yield [(x,ids[i])]+tail


def random_diagram(n,rng):
    order = list(range(2*n))
    rng.shuffle(order)
    mate = [0]*len(order)
    for i,x in enumerate(order):
        mate[x] = order[i^1]
    return mate


def verify(mate,choice):
    tours = circuits(mate,choice)
    assert sorted(j for c in tours for j,s in c)==list(range(len(mate)))
    for c in tours:
        for i,(x,s) in enumerate(c):
            y,t = c[i-1]
            a = x if s==1 else (x+1)%len(mate)
            b = y if t==-1 else (y+1)%len(mate)
            assert a==b or mate[a]==b
    return tours


def score(mate,choice,live,L,soft):
    total = 0
    for c in circuits(mate,choice):
        if soft:
            visits = sum((j if s==1 else (j+1)%len(mate)) in live for j,s in c)
            total += max(0,L-visits)
        else:
            total += len(c)<=L
    return total


def witnesses():
    # At the last reveal freeze a maximizing assignment of the older pending
    # chords. The witness uses the original frozen graph with those chords cut.
    tested = gains = 0
    for edges in matchings(list(range(6))):
        mate = [0]*6
        for x,y in edges:
            mate[x],mate[y] = y,x
        for x in range(6):
            y = mate[x]
            key = min(x,y)
            others = [(u,v) for u,v in edges if u!=key]
            # 0..2 fixed, 3 unknown, 4..6 pending with actual choice 0..2
            for options in product(range(7),repeat=2):
                live,term = set(),{x}
                choice = {key:0}
                for (u,v),a in zip(others,options):
                    if a==3:
                        live.update([u,v])
                    if a>=4:
                        term.update([u,v])
                    choice[u] = a if a<3 else 0 if a==3 else a-4
                for soft in (True,False):
                    for L in (1,2,3):
                        near = False
                        for side in (0,1):
                            p,cost = 2*y+side,0
                            for _ in range(6):
                                p = adjacent(p,6)
                                v = p//2
                                cost += int(v in live) if soft else 1
                                if v==y:
                                    break
                                if v in term:
                                    near |= cost<=L
                                    break
                                p = pair(p,mate,choice)
                        choice[key] = 0
                        base = score(mate,choice,live,L,soft)
                        for switch in (1,2):
                            choice[key] = switch
                            delta = score(mate,choice,live,L,soft)-base
                            tested += 1
                            if delta>0:
                                assert near
                                gains += 1
    print('single-switch comparisons and positive gains',tested,gains)


def exact_boxes():
    # Random endpoints of two directed chords in two multinomial boxes.
    c = Counter()
    for sizes in product(range(2),repeat=4):
        labels = sorted(sizes)
        for p in permutations(range(4)):
            c[tuple(labels[i] for i in p)] += 1
    assert len(c)==16 and set(c.values())=={24}
    print('box endpoint outcomes and multiplicity',len(c),c[0,0,0,0])


def rank_formula():
    total = 0
    for chords in matchings(list(range(8))):
        mate = [None]*8
        for x,y in chords:
            mate[x],mate[y] = y,x
        for kinds in product(range(3),repeat=4):
            choice = {x:t for (x,y),t in zip(chords,kinds)}
            selected = [(x,y,t) for (x,y),t in zip(chords,kinds) if t]
            pivots = {}
            for i,(x,y,t) in enumerate(selected):
                row = sum(1<<j for j,(a,b,_) in enumerate(selected)
                          if (x<a<y)!=(x<b<y))
                row |= int(t==2)<<i
                while row and row.bit_length() in pivots:
                    row ^= pivots[row.bit_length()]
                if row:
                    pivots[row.bit_length()] = row
            assert 1+len(selected)-len(pivots)==len(verify(mate,choice))
            total += 1
    print('principal nullity versus tours',total)


def replay():
    rng = Random(45)
    for n in (17,53,255,4096):
        mate = random_diagram(n,rng)
        choice,_,_ = window(2*n,n,mate.__getitem__)
        tours = sorted(verify(mate,choice),key=len)
        chosen = tours[:(len(tours)+1)//2]
        # Advice describes starting directed gaps and a two-bit choice at
        # each first visit. Decode without looking ahead.
        decided = {}
        for c in chosen:
            p = 2*c[0][0]+1
            for j,s in c:
                assert p==(2*j+1 if s==1 else 2*((j+1)%(2*n)))
                p = adjacent(p,2*n)
                x = p//2
                y = mate[x]
                key = min(x,y)
                if key not in decided:
                    decided[key] = choice[key]
                p = pair(p,mate,decided)
            assert p==2*c[0][0]+1
        for x,y in enumerate(mate):
            if x<y:
                decided.setdefault(x,0)
        assert all(c in verify(mate,decided) for c in chosen)
    print('immediate replay sizes',4)



def main():
    rank_formula()
    replay()
    witnesses()
    exact_boxes()
    rng = Random(114)
    for w in (0,1,16,256,4096):
        mate = random_diagram(8192,rng)
        exposed = set()
        def read(x):
            assert x not in exposed and mate[x] not in exposed
            exposed.update((x,mate[x]))
            return mate[x]
        choice,count,peak = window(len(mate),w,read)
        tours = verify(mate,choice)
        assert len(exposed)==len(mate) and len(tours)>=count and peak<=w
        print('width peak guaranteed total shortest',w,peak,count,len(tours),min(map(len,tours)))
    k = 256
    mate = random_diagram(k*(k+1).bit_length()**2,rng)
    chords = [(x,y) for x,y in enumerate(mate) if x<y]
    reported = {}
    def solve(g,pairs):
        cycles,stats = pack(g,pairs)
        assert stats['covered']>0
        reported.update(used=len(cycles))
        return cycles
    choice = {}
    num = via_boxes(chords,choice,rng,solve)
    for x,y in chords:
        choice.setdefault(x,0)
    tours = verify(mate,choice)
    assert len(tours)>=num>0
    print('stream box cycles, lifted and total',reported['used'],num,len(tours))
    n = 4096
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*48)]
    data = diagram(n,pairs,rng)
    mate = data[0]
    choice,count,_ = window(len(mate),128,mate.__getitem__)
    tours = verify(mate,choice)
    trails = restore(data,choice)
    assert len(trails)==len(tours)-1 and len(trails)>=count-1
    used = set()
    for c in trails:
        for i,(j,s) in enumerate(c):
            e,t = c[i-1]
            assert j not in used and pairs[j][s<0]==pairs[e][t>0]
            used.add(j)
    for limit in (128,n):
        simple = list(simple_cycles(pairs,trails,limit))
        target = {i for c in trails if len(c)<=limit for i,s in c}
        flat = [i for c in simple for i,s in c]
        assert len(flat)==len(target) and set(flat)==target
        for c in simple:
            assert len({pairs[j][s<0] for j,s in c})==len(c)<=limit
            for i,(j,s) in enumerate(c):
                e,t = c[i-1]
                assert pairs[j][s<0]==pairs[e][t>0]
        print('simple cycles, limit, coverage',len(simple),limit,len(target))
    assert diagram(32,[],rng) is None
    print('host n, chords, closed trails, used edge IDs',n,len(mate)//2,len(trails),len(used))


if __name__=='__main__':
    main()
