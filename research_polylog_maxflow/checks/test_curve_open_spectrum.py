"""Independent finite checks of Gram, low-rank, prefix, and private-join identities."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random
from curve_open_spectrum import Approx,cut_rows,predict
from curve_one_bit import parameters
from curve_edge_load import Dynamic


def gram(rows):
    return [[sum(a*b for a,b in zip(x,y)) for y in rows] for x in rows]


def poisson():
    # Verify the unconditioned Gram identity from exact fixed-total moments.
    # For Poisson mean m, factorial second moment is m^2, first is m.
    n = 2
    prev = [[1,3],[2,1],[0,1]]
    source = gram(prev)
    for count in (1,2):
        for m in (1,2,4):
            total = [[0]*3 for v in prev]
            for layer in product(range(n*n),repeat=m):
                paths = [[0]*count for v in prev]
                for i in layer:
                    u,v = divmod(i,n)
                    if v<count:
                        for r,row in enumerate(prev):
                            paths[r][v] += row[u]
                for i,row in enumerate(gram(paths)):
                    for j,x in enumerate(row):
                        total[i][j] += x
            for i,x in enumerate(prev):
                for j,y in enumerate(prev):
                    observed = F(total[i][j],(n*n)**m)
                    linear = F(m*count,n*n)*source[i][j]
                    cross = F(m*(m-1)*count,n**4)*sum(x)*sum(y)
                    assert observed==linear+cross
                    if m==2*n:
                        alpha = F(2*count,n)
                        missing = F(m*count,n**4)*sum(x)*sum(y)
                        assert (observed+missing)/alpha==source[i][j]+alpha*sum(x)*sum(y)/count
    print('fixed-total first and second factorial moment checks',2*3*9)


def rectangle():
    # An interactive transcript of variable length, over two three-label lists.
    labels = range(3)
    rows = list(product(labels,repeat=2))
    groups = defaultdict(list)
    for x,y in product(rows,repeat=2):
        a = int(x[0]==1)
        b = int(y[a]==2)
        groups[(a,b) if not b else (a,b,int(x[1]!=a))].append((x,y))
    checks = 0
    for users in groups.values():
        left,right = zip(*users)
        assert len(set(left))*len(set(right))==len(users)
        for i,j in product(range(2),repeat=2):
            p = [F(sum(x[i]==a for x in left),len(left)) for a in labels]
            q = [F(sum(y[j]==a for y in right),len(right)) for a in labels]
            mult = F(3*sum(x[i]==y[j] for x,y in users),len(users))
            assert mult==3*sum(u*v for u,v in zip(p,q))
            assert 1-mult<=sum(abs(t-F(1,3)) for t in p+q)/2
            checks += 1
    print('transcripts and conditional likelihood checks',len(groups),checks)


def relabel(alg,mask,pairs,actual,rng):
    w,n,h = alg.w,alg.n,alg.h
    counts = alg.reverse[0]
    groups = defaultdict(list)
    for v,t in enumerate(counts):
        groups[t].append(v)
    perm = {}
    for group in groups.values():
        perm.update(zip(group,rng.sample(group,len(group))))
    new = pairs[:]
    for i in range(2*n*(w-1),2*n*w):
        x,y = new[i]
        new[i] = x,perm[y]
    altered = Approx(n.bit_length()-1,h,new)
    assert altered.forward==alg.forward and altered.reverse==alg.reverse
    scores,_,_ = predict(n,new,mask,w,2*n)
    changed = sum(t!=actual[f] for f,t in enumerate(scores))
    for f,left,right in cut_rows(n,pairs,mask,w):
        if not left or not right:
            continue
        freq = Counter()
        for i,value in left.items():
            freq[pairs[i][1]] += value
        blurred = {t:F(sum(freq[y] for y in group),len(group)) for t,group in groups.items()}
        mean = sum(blurred[t]*len(group) for t,group in groups.items())/n
        assert mean==F(sum(left.values()),n)
        var = sum(len(group)*(blurred[t]-mean)**2 for t,group in groups.items())/n
        assert var>=0
        direct = 0
        for j,value in right.items():
            group = groups[counts[pairs[j][0]]]
            direct += value*F(sum(freq[v] for v in group),len(group))
        assert direct==sum(value*blurred[counts[pairs[j][0]]] for j,value in right.items())
    print('classes, changed raw signed sums with identical factors',len(groups),changed)
    return changed


def run(bits,h,seed):
    n = 1<<bits
    rng = Random(seed)
    w,mask = parameters(bits,h)
    k = w<<h
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(2*n*k)]
    alg = Approx(bits,h,pairs)
    truth = Dynamic(n,bits,h,pairs)
    checks = 0
    residual = []
    for level,tables in enumerate(truth.tables[:-1]):
        for index,t in enumerate(tables):
            a,b,c,B = alg.factors(level,index)
            first = truth.tables[0][index<<level]
            last = truth.tables[0][((index+1)<<level)-1]
            out = Counter(pairs[p[0]][0] for p in first.rows)
            inc = Counter(pairs[p[-1]][1] for p in last.rows)
            assert all(a[v]==out[v] and b[v]==inc[v] for v in range(n))
            real = Counter((pairs[p[0]][0],pairs[p[-1]][1]) for p in t.rows)
            assert all((x-y)%c==0 for x,y in real)
            rhs = [rng.randrange(-5,6) for _ in range(n)]
            for transpose in (False,True):
                result,den = alg.apply(level,index,rhs,transpose)
                u,v = (b,a) if transpose else (a,b)
                assert den==(n//c)*alg.W**2
                assert result==[sum(B*u[x]*v[y]*rhs[y] for y in range(x%c,n,c)) for x in range(n)]
            checks += c
            if index==0 and n//c<=64:
                # tr((E E^t)^2)/(M B^2), for the block of residue zero.
                ix = list(range(0,n,c))
                err = [[real[x,y]*den-B*a[x]*b[y] for y in ix] for x in ix]
                gram_e = gram(err)
                tr2 = sum(v*v for row in gram_e for v in row)
                tr = sum(gram_e[i][i] for i in range(len(ix)))
                assert tr**2<=len(ix)*tr2 and tr2<=tr**2
                residual.append((level,F(tr2,len(ix)*B**2*den**4)))
    actual = Counter()
    for p in truth.root.rows:
        actual[p[0]] += 1 if p[k//2]%(2*n)<n else -1
    changed = relabel(alg,mask,pairs,actual,rng)
    reports = []
    for L in range(w,k,2*w):
        # Neither private label is consulted in the construction of the two rows.
        hidden = pairs[:]
        for i in range((L-1)*2*n,L*2*n):
            hidden[i] = hidden[i][0],None
            hidden[i+2*n] = None,hidden[i+2*n][1]
        assert list(cut_rows(n,pairs,mask,L))==list(cut_rows(n,hidden,mask,L))
        def exponent(l):
            return w*bin(l//w).count("1")-(l>=k//2)*((h+1)*w-bits)
        assert exponent(L)+exponent(k-L)==bits
        for size in (1,n//2,2*n):
            scores,reads,full = predict(n,pairs,mask,L,size)
            assert scores==[actual[i] for i in range(2*n)]
            assert reads<=full
            if L==w:
                reports.append(reads)
    print('n, blocks, cuts, candidates, first-cut reads',n,checks,k//(2*w),len(truth.root.rows),reports)
    print('normalized residual fourth moments',*(str(i)+'='+str(v) for i,v in residual))
    return changed


if __name__=='__main__':
    poisson()
    rectangle()
    run(4,3,911)
    run(7,3,1019)
    last = run(9,4,1214)
    assert last>0
