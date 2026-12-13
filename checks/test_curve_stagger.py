"""Staggered checkpoints against full words and exact interval-mask counts."""
from fractions import Fraction as Q
from itertools import accumulate,product
from random import Random
from curve_bridge import draw,lift
from curve_grid import cube
from curve_palette import layers
from curve_stagger import Plan,plan,solve,stream


def endpoints(p):
    return [0]+list(accumulate(p.w+p.v+v for v in p.pads))


def complete(n,pairs,graph,p,G):
    """Enumerate the entire word before testing a single checkpoint."""
    stops = endpoints(p)
    for moves in product(*(range(d) for d in p.degrees)):
        for start in range(n):
            path = []
            pos = [start]
            for layer,b,d in zip(graph,moves,p.degrees):
                edge = layer[pos[-1]*d+b]
                path.append(edge)
                pos.append(pairs[edge][1])
            if pos[-1]!=start or start%(1<<p.w)>=G:
                continue
            if all((pos[s]^start)%(1<<c)==0 for j,c in enumerate(p.bits)
                   for s in stops[:-1:1<<j]):
                yield tuple(path)


def inputs(n,p,rng):
    return [(x,rng.randrange(n)) for x in range(n) for _ in range(sum(p.degrees))]


def compare():
    rng = Random(171)
    tests = accepted = 0
    for p in (Plan(1,2,1,(1,2),0),Plan(1,2,0,(0,0),0),
              Plan(2,1,1,(0,0,0,0),0),Plan(2,2,0,(1,2,0,1),0),
              Plan(3,1,0,(0,)*8,1),Plan(3,1,0,(0,1)*4,0)):
        for n in (8,13,16):
            for G in sorted({1,(1<<p.w)-1,1<<p.w}):
                pairs = inputs(n,p,rng)
                graph = layers(n,pairs,p.degrees)
                stats = {}
                rows = sorted(stream(n,pairs,graph,p,G,stats,cap=1<<16))
                assert not stats['skipped']
                truth = sorted(complete(n,pairs,graph,p,G))
                assert truth==rows
                tests += 1
                accepted += len(rows)
    p = Plan(1,2,1,(1,2),0)
    assert solve(13,[],p,1)==([],{'short':True})
    assert solve(13,inputs(13,p,rng),p,4,0)[1]['skipped']==4
    print('full words',tests,accepted,'short input and cap')


def constraints(p,n,level):
    # Explicit equality classes of labels. Testing zero values suffices for powers of two.
    stops = endpoints(p)
    closed = level==p.h
    size = stops[1<<level]
    slots = size+int(not closed)
    initial = [set(range(slots)) for _ in range((n-1).bit_length())]
    ties = []
    for b in range(p.bits[-1] if closed else max(p.bits[-1],p.w)):
        i = next((i for i,cut in enumerate(p.bits) if b<cut),p.h)
        S = set(stops[0:(1<<level)+1:1<<i])&set(range(slots))
        if not closed and i>level and b>=p.w:
            continue
        if not closed and b<p.w:
            # On a single basic interval only its even boundary fixes all w bits.
            S = set(stops[0:(1<<level)+1:1 if b<p.v else 2])
            initial[b] -= S
        elif len(S)>1:
            ties.append(S)
            initial[b] -= S
    def bits(fixed):
        return sum(len(group-fixed) for group in initial)+sum(not fixed&s for s in ties)
    return slots,bits


def masks():
    count = 0
    n = 1<<12
    for p in (Plan(1,2,1,(1,2),0),Plan(2,1,1,(1,0,1,0),0),
              Plan(3,1,0,(1,0)*4,1),Plan(3,1,0,(0,)*8,0)):
        for j in range(p.h+1):
            slots,bits = constraints(p,n,j)
            closed = j==p.h
            k = slots-int(not closed)
            binary = [int(x==2) for x in p.degrees[:k]]
            B = bits(set())
            total = B+sum(binary)-12*k
            assert total==(p.exponent if closed else 12+int(j==p.h-1)*p.e),(p,j,total)
            for mask in range(1,(1<<k)-int(closed)):
                S = {i for i in range(k) if mask>>i&1}
                fixed = S|{(i+1)%slots for i in S}
                starts = [i for i in S if (i-1 if not closed else (i-1)%k) not in S]
                dsum = 0
                for i in starts:
                    d = 0
                    while i in S:
                        d += binary[i]
                        i = (i+1)%k if closed else i+1
                    q,r = divmod(d,p.w+p.v)
                    dsum += r+p.w*bin(q).count('1')
                t = len(starts)
                assert len(fixed)==len(S)+t
                ratio = bits(fixed)-B+12*len(S)-sum(binary[i] for i in S)
                bound = -12*t+(t-1)*max(p.bits[-1],p.w)-dsum
                if not closed:
                    bound += p.w
                assert ratio<=bound,(p,j,S,ratio,bound)
                count += 1
    print('open and cyclic overlap masks',count)


def budgets():
    count = 0
    for a in (128,256,1024):
        for k in (a,(6*a)//5,2*a,5*a,8*a,a*a//8):
            p = plan(1<<a,k)
            A = a-(k-1).bit_length()
            assert len(p.degrees)==k and A-3<=p.exponent<=A
            D = max((A-Q(k,1<<j))/j for j in range(1,k.bit_length()+2))
            assert p.w==int(D)
            assert max(p.pads)<=2
            count += 1
    print('integral budgets',count)


def run(l,n,k,slack,seed):
    rng = Random(seed)
    if l:
        nv,E = cube(l,51+l)
        n = 2*len(E)
        pairs,walks = draw(nv,E,96*n,12,rng)
    else:
        a = (n+1).bit_length()
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*a*a)]
    p = plan(n,k,slack)
    progress = []
    for groups in sorted({1,1<<(p.w//2),1<<p.w}):
        cycles,z = solve(n,pairs,p,groups)
        ids = set()
        for C in cycles:
            assert len(C)<=k and len({pairs[e][0] for e,s in C})==len(C)
            for j,(e,s) in enumerate(C):
                assert s==1 and pairs[C[j-1][0]][1]==pairs[e][0] and e not in ids
                ids.add(e)
        assert not z['skipped'] and len(ids)==z['used']
        if l:
            lift(E,walks,cycles)
        progress.append((groups,z['rows'],z['peak'],z['found'],z['used']))
    assert progress[-1][-1]>0
    print('grid' if l else 'iid',n,k,p.h,p.w,p.v,p.e,progress)


if __name__=='__main__':
    compare()
    masks()
    budgets()
    for l,k in ((3,6),(4,9),(5,12)):
        run(l,0,k,0,100+l)
    for n,k,s in ((4096,12,0),(5000,16,0),(4096,16,2),(16384,17,None)):
        run(0,n,k,s,801+k)
