"""Check global arithmetic recovery, including a determinant with extra degrees."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from random import Random
from curve_bridge import draw,lift
from curve_grid import cube
from curve_hessian import Circuit,meet,compressed,pack,code,unpack
from curve_signal import prepare,truth
from curve_jet import sample


def run(l,b,L):
    rng = Random(90+l)
    if l:
        nv,E = cube(l,l+123)
        n = 2*len(E)
        pairs,walks = draw(nv,E,96*n,12,rng)
    else:
        n = 1024
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*(n+1).bit_length()**2)]
    g = prepare(n,pairs,b,L)
    runs = []
    for F in (meet(g),meet(g,(0,1,3)),compressed(g,[i%4 for i in range(n)])):
        paths,cycles,stats = pack(F,pairs,Random(777),5,8)
        used = Counter(e for path in paths for e in path)
        assert all(x==1 for x in used.values())
        assert used==Counter(e for C in cycles for e,_ in C)
        for C in cycles:
            assert all(s==1 and pairs[C[i-1][0]][1]==pairs[e][0] for i,(e,s) in enumerate(C))
            assert len(C)==len({pairs[e][0] for e,s in C})
        if l:
            lift(E,walks,cycles)
        runs.append((paths,stats))
    control = set(truth(g))
    assert all(set(P)<=control for P,z in runs)
    assert runs[0][0] and runs[1][0]
    print('grid' if l else 'iid',n,len(control),*[z for P,z in runs])


def scalar_paths(g,allowed):
    n = len(g[0][1])//2
    for s in range(n):
        for bits in product(*[range(d) for d,_,_ in g]):
            word = []
            v = s
            for (_,ids,dest),b in zip(g,bits):
                j = v*2+b
                word.append(ids[j])
                v = dest[j]
            if allowed(s,v):
                yield word


def dense_check():
    rng = Random(37)
    n = 7
    checks = 0
    for k in range(2,6):
        pairs = [(s,rng.randrange(n)) for s in range(n) for _ in range(2*k)]
        g = prepare(n,pairs,k,1)
        for F,allowed in [(meet(g),lambda x,y:x==y),
                          (meet(g,(0,1)),lambda x,y:(y-x)%n in (0,1)),
                          (compressed(g,[i%2 for i in range(n)]),lambda x,y:x%2==y%2)]:
            m = len(F.source)
            z = [rng.randrange(-2,3) for _ in range(m)]
            v = [rng.randrange(-5,6) for _ in range(m)]
            out,answer = F.apply(z,v)
            predicted = [0]*m
            total = 0
            for path in scalar_paths(g,allowed):
                row = [F.idx[e] for e in path]
                total += prod(z[j] for j in row)
                for i,j in product(row,repeat=2):
                    if i!=j:
                        predicted[i] += v[j]*prod(z[u] for u in row if u!=i and u!=j)
            assert (total,predicted)==(out,answer)
            bits = m.bit_length()
            signed = [rng.choice((-1,1)) for _ in z]
            dirs = [code(i,bits,32)*s for i,s in enumerate(signed)]
            packed = F.apply(z,dirs)[1]
            for bit in range(bits+1):
                view = [s if bit==0 or (i>>(bit-1))&1 else -s for i,s in enumerate(signed)]
                digits,packed = map(list,zip(*(unpack(x,32) for x in packed)))
                assert F.apply(z,view)[1]==digits
            assert not any(packed)
            checks += 1
    print('scalar and all Hessian rows, signed fields',checks)


def determinant(g):
    # det(I - B0 B1 ... Bk-1) on two states, built before knowing any cycles.
    F = Circuit(g)
    one,neg = len(F.source),len(F.source)+1
    F.source.extend([None,None])
    def plus(x,y):
        return F.gate(False,x,y)
    def times(x,y):
        return F.gate(True,x,y)
    def minus(x,y):
        return plus(x,times(neg,y))
    mat = [[one,None],[None,one]]
    for d,ids,dest in g:
        after = [[None,None],[None,None]]
        for i,j in enumerate(dest):
            for s in range(2):
                after[s][j] = plus(after[s][j],times(mat[s][i//d],F.idx[ids[i]]))
        mat = after
    (a,b),(c,d) = mat
    F.add(minus(times(minus(one,a),minus(one,d)),times(b,c)))
    return F


def jets():
    rng = Random(149)
    checks = 0
    for k in (2,3,4,5):
        for _ in range(16):
            pairs = [(s,rng.randrange(2)) for s in range(2) for j in range(2*k)]
            g = prepare(2,pairs,k,1)
            F = determinant(g)
            trace = meet(g)
            D = 1<<k.bit_length()
            shifts = [rng.randrange(2*D) for _ in trace.source]
            v = [rng.randrange(-3,4) for _ in shifts]
            c,h = sample(F,shifts,v,(1,-1))
            cc,hh = sample(trace,shifts,v)
            assert c==[-x for x in cc]
            assert h==[[-x for x in row] for row in hh]
            checks += 1
    # Distinct exponent vectors, including repeated variables, are orthogonal.
    D = 4
    powers = [(0,3),(1,2),(2,1),(3,0)]
    for x,y in product(powers,repeat=2):
        value = 0
        for a,b in product(range(2*D),repeat=2):
            z = (a*(x[0]-y[0])+b*(x[1]-y[1]))%(2*D)
            value += (z==0)-(z==D)
        assert value==(x==y)*(2*D)**2
    print('negacyclic determinant projection and second derivatives',checks)


def dyadic():
    rng = Random(511)
    k = 4
    g = prepare(2,[(s,rng.randrange(2)) for s in range(2) for _ in range(2*k)],k,1)
    F = Circuit(g)
    m = len(F.source)
    i,j = 0,F.anchor
    F.source.extend([None]*3)
    term = F.gate(True,F.gate(True,i,i),F.gate(True,j,j))
    huge = m+1
    for _ in range(25):
        huge = F.gate(True,huge,huge)
    F.add(F.gate(True,term,m))
    F.add(F.gate(True,term,huge))
    F.add(F.gate(True,term,F.gate(True,m+2,huge)))
    F.add(F.gate(True,i,j))
    F.add(F.gate(True,i,term))
    def shift(x,c):
        row = [0]*8
        row[x%8] = c*(-1)**(x//8)
        return row
    for a,b in product(range(16),repeat=2):
        z,v = [0]*m,[0]*m
        z[i],z[j],v[j] = a,b,-1
        value,h = sample(F,z,v,(Fraction(3,8),2,-1),width=8,scale=8)
        assert value==shift(2*a+2*b,3)
        assert h==[shift(a+b,-12)]+[[0]*8 for _ in range(F.anchor-1)]
    print('dyadic repeated variables and cancellation',256)


def moment():
    # Two layers on two vertices, last layer scaled by 1/4.
    total = 0
    for dest in product(range(2),repeat=8):
        entries = [[[] for t in range(2)] for s in range(2)]
        for i in range(4):
            for j in range(4+2*dest[i],6+2*dest[i]):
                entries[i//2][dest[j]].append((i,j))
        coeff = Counter({():16})
        for i in range(2):
            for path in entries[i][i]:
                coeff[path] -= 4
        for j in range(2):
            for x,y in product(entries[0][j],entries[1][1-j]):
                coeff[tuple(sorted(x+y))] += 1-2*j
        total += sum(t*t for t in coeff.values())
    mean = Fraction(total,256*16**2)
    assert mean==1+Fraction(1,4)+Fraction(1,64)
    print('normalized determinant mean square',mean,'graphs',256)


if __name__=='__main__':
    for l,b,L in ((3,3,3),(4,4,2),(5,5,1),(0,7,1)):
        run(l,b,L)
    dense_check()
    jets()
    dyadic()
    moment()
