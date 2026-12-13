"""Finite checks for the one-edge change and private Rademacher sums."""
from collections import Counter
from itertools import product
from math import comb,exp,prod
from random import Random


def walk(flat,x,word):
    u,v = word
    rows = [2*x+u]
    rows.append(4+flat[rows[-1]])
    rows.append(6+2*flat[rows[-1]]+v)
    rows.append(10+flat[rows[-1]])
    return rows


def change():
    pre = Counter()
    targets = Counter()
    for g in product(range(2),repeat=12):
        for x,u,v in product(range(2),repeat=3):
            path = walk(g,x,(u,v))
            j = path[-1]
            planted = g[:j]+(x,)+g[j+1:]
            assert walk(planted,x,(u,v))==path
            pre[planted,x,u,v] += 1
            if g[j]==x:
                targets[g,x,u,v] += 2
    assert pre==targets
    print('closed graph and word pairs, preimages',len(pre),sum(pre.values()))


def occupancy():
    # Conditional power sum inequality for deterministic parent weights.
    checked = 0
    for xs in ((2,1,1),(0,1,4),(1,2,3)):
        n = len(xs)
        total = sum(xs)
        for degree in (1,2):
            cases = n**(n*degree)
            sums = [0]*7
            for heads in product(range(n),repeat=n*degree):
                dest = [0]*n
                for j,v in enumerate(heads):
                    dest[v] += xs[j//degree]
                for r in range(1,7):
                    sums[r] += sum(v**r for v in dest)
            counts = [1]+[0]*6
            for r in range(1,7):
                counts = [0]+[counts[j-1]+j*counts[j] for j in range(1,7)]
                rhs = sum(counts[j]*degree**j*total**(j-1)*sum(v**(r-j+1) for v in xs)
                          *n**(r-j) for j in range(1,r+1))
                assert sums[r]*n**(r-1)<=cases*rhs
                checked += 1
    print('power sum bounds',checked)


def private():
    rng = Random(207)
    n = 8192
    b = 6
    layers = [[rng.randrange(n) for _ in range(2*n)] for i in range(b)]
    def count(i,x):
        row = [x]
        for A in layers[i:]+layers[:i]:
            row = [A[2*y+d] for y in row for d in (0,1)]
        return Counter(row)
    checks = 0
    touched = 0
    for i in range(3):
        origins = list(range(4))
        before = [count(i,x) for x in origins]
        v = origins[0]
        for A in layers[i:-1]:
            v = A[2*v]
        j = 2*v
        old = layers[-1][j]
        layers[-1][j] = 0
        after = [count(i,x) for x in origins]
        layers[-1][j] = old
        for pos,x in enumerate(origins):
            mine = {y for y,value in before[pos].items()
                    if value==after[pos][y]==1 and y not in origins and
                    all(u[y]==z[y]==0 for p,(u,z) in enumerate(zip(before,after)) if p!=pos)}
            assert len(mine)>=(1<<b)//2
            z = [2*rng.getrandbits(1)-1 for _ in range(n)]
            shift = sum((before[pos][v]-after[pos][v])*z[v] for v in set(before[pos])|set(after[pos]))
            assert shift%2==0
            touched += len(mine)
            checks += 1
    print('private sums, coordinates',checks,touched)


def ratios():
    checks = 0
    for m in (100,201,399):
        for u in range(m//3,2*m//3):
            for t in range(-m//16,m//16):
                assert comb(m,u)/comb(m,u+t)<=exp(
                    10*abs(t)*(abs(u-m/2)+abs(t)+1)/m)
                checks += 1
    print('central binomial ratios',checks)


def exposed():
    # Same two probe vectors at both layers. Within a layer, the two
    # queried rows use disjoint sets of pairs. Both have a nonprivate term.
    rng = Random(610)
    bank = [tuple(2*rng.getrandbits(1)-1 for _ in range(2)) for _ in range(16)]
    pairs = []
    for i in range(2):
        labels = list(range(4,16))
        rng.shuffle(labels)
        pairs.extend([list(zip(labels[j:j+6:2],labels[j+1:j+6:2])) for j in (0,6)])
    laws = []
    for row in pairs:
        laws.append(Counter(tuple(sum(bank[e[x]][d] for e,x in zip(row,bits)) for d in (0,1))
                            for bits in product((0,1),repeat=3)))
    joint = Counter()
    for bits in product((0,1),repeat=12):
        readings = []
        for i,row in enumerate(pairs):
            cols = [edge[x] for edge,x in zip(row,bits[3*i:3*i+3])]
            before,after = [tuple(bank[y][d]+sum(bank[c][d] for c in cols) for d in (0,1))
                            for y in (2,3)]
            assert all((x-y)%2==0 and abs(x-y)<=2 for x,y in zip(before,after))
            readings.append(tuple(x-y for x,y in zip(after,bank[3])))
        joint[tuple(readings)] += 1
    for key in product(*laws):
        assert joint[key]==prod(law[v] for law,v in zip(laws,key))
    print('shared public vectors, joint exchange outcomes',len(joint),sum(joint.values()))


def lattice():
    # A fixed two-dimensional set of directions. Compare the central mass
    # exactly with the leading lattice Gaussian term at several scales.
    from math import sqrt,pi
    errors = []
    for m in (12,48,192):
        # m copies each of (1,0), (0,1), (1,1). Mean (m,m).
        central = sum(comb(m,j)**3 for j in range(m+1))/2**(3*m)
        gaussian = 2/(pi*m*sqrt(3))
        err = abs(central/gaussian-1)
        assert 0<err<1/m
        errors.append(err)
    assert errors[0]>errors[1]>errors[2]
    print('two-dimensional central mass checks',len(errors))


if __name__=='__main__':
    change()
    occupancy()
    private()
    ratios()
    exposed()
    lattice()
