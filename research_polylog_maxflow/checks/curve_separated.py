"""Two-sided hidden color words. Exact arithmetic in Z[z]/(z^4+1)."""
from collections import defaultdict
from curve_midpoint_bits import halves

ZERO = (0,0,0,0)
ONE = (1,0,0,0)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(a,n):
    return tuple(n*x for x in a)


def phase(j):
    j %= 8
    return tuple((1 if j<4 else -1) if i==j%4 else 0 for i in range(4))


def conj(a):
    x,y,z,t = a
    return (x,-t,-z,-y)


def mul(a,b):
    c = [0]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[(i+j)%4] += x*y*(1 if i+j<4 else -1)
    return tuple(c)


def coefficients(paths,phases):
    d = defaultdict(lambda:ZERO)
    for path in paths:
        key = path[0],path[-1]
        d[key] = add(d[key],phase(sum(phases[e] for e in path)))
    return dict(d)


def norm_and_fourth(mat):
    """Return trace(B B*) and trace((B B*)^2)."""
    cols = defaultdict(list)
    for (i,j),x in mat.items():
        cols[j].append((i,x))
    gram = defaultdict(lambda:ZERO)
    for col in cols.values():
        for i,x in col:
            for j,y in col:
                gram[i,j] = add(gram[i,j],mul(x,conj(y)))
    f = t = ZERO
    for (i,j),x in gram.items():
        if i==j:
            f = add(f,x)
        t = add(t,mul(x,conj(x)))
    return f,t


def public(n,pairs,bits,h,v):
    visible = 1<<(bits-v)
    rows = list(pairs)
    for i in range(2*n):
        x,y = rows[i]
        rows[i] = (x%visible,y)
        x,y = rows[-i-1]
        rows[-i-1] = (x,y%visible)
    return halves(n,rows,bits,h,v)


def paths(left,right):
    bins = defaultdict(list)
    for z,c,q in right:
        bins[z,c].append(q)
    for c,z,p in left:
        for q in bins.get((z,c),()):
            yield p+q


def selected_paths(left,right,x,y):
    bins = defaultdict(list)
    for z,c,q in right:
        bins[z,c,y[q[-1]]].append(q)
    for c,z,p in left:
        for q in bins.get((z,c,x[p[0]]),()):
            yield p+q


class SparseJoin:
    """Store two public tables. No public Cartesian products are needed."""
    def __init__(self,left,right,phases,v):
        self.size = 1<<v
        self.groups = [defaultdict(lambda:ZERO) for _ in range(2)]
        self.index = [defaultdict(list) for _ in range(2)]
        for side,table in enumerate((left,right)):
            for x,y,p in table:
                key = (x,y) if side else (y,x)
                index = p[-1] if side else p[0]
                value = phase(sum(phases[e] for e in p))
                self.index[side][index].append((key,value))
                self.groups[side][key] = add(self.groups[side][key],value)
        self.raw = ZERO
        self.words = [{},{}]
        self.hit = [defaultdict(lambda:ZERO) for _ in range(2)]
        for key,value in self.groups[0].items():
            self.raw = add(self.raw,mul(value,self.groups[1].get(key,ZERO)))
        self.selected = ZERO

    def update(self,side,i,new):
        """Change a single word. Return the number of incident half-paths."""
        old = self.words[side].get(i)
        self.words[side][i] = new
        items = self.index[side].get(i,())
        for key,value in items:
            for word,sign in [(old,-1),(new,1)]:
                if word is None:
                    continue
                ix = key,word
                delta = scale(value,sign)
                self.hit[side][ix] = add(self.hit[side][ix],delta)
                if self.hit[side][ix]==ZERO:
                    del self.hit[side][ix]
                self.selected = add(self.selected,mul(delta,self.hit[1-side].get(ix,ZERO)))
        return len(items)

    def score(self):
        return add(scale(self.selected,self.size),scale(self.raw,-1))
