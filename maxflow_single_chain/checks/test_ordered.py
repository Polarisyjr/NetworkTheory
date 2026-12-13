"""M97. Exact quotient by merging parallel edges. No randomized sparsifier here."""
from collections import Counter
from random import Random


def graph(g,labels):
    out = Counter()
    for (u,v),c in g.items():
        x,y = labels[u],labels[v]
        if x!=y:
            out[tuple(sorted((x,y)))] += c
    return out


def changed(g,h):
    return sum((g[k]!=h[k])*(int(g[k]>0)+int(h[k]>0)) for k in g.keys()|h.keys())


class Layer:
    def __init__(self,children,g,b):
        self.b = b
        deg = Counter()
        for u,v in g:
            deg[u] += 1
            deg[v] += 1
        self.part = {}
        self.heavy = set()
        group = []
        w = 0
        for j,(l,r) in sorted(children.items(),key=lambda kv:kv[1]):
            if group and w+deg[j]>b:
                self.part[len(self.part)] = (group[0],group[-1])
                group,w = [],0
            if deg[j]>b:
                self.heavy.add(len(self.part))
                self.part[len(self.part)] = (l,r)
            else:
                group.extend([l,r])
                w += deg[j]
        if group:
            self.part[len(self.part)] = (group[0],group[-1])
        assert len(self.part)<=1+4*len(g)/b
        self.labels = self.map(children)
        self.g = graph(g,self.labels)
        self.base = g.copy()
        self.dynamic_moves = self.insertions = self.splits = self.fixed_moves = 0
        self.input_edits = self.output_edits = self.heavy_splits = 0

    def map(self,children):
        labels = {}
        for i,(l,r) in children.items():
            j, = [j for j,(a,b) in self.part.items() if a<=l<r<=b]
            labels[i] = j
        return labels

    def update(self,pos,children,g,prev):
        for j,(l,r) in list(self.part.items()):
            if l<pos<r:
                self.splits += 1
                left,right = (l,pos),(pos,r)
                keep_left = pos-l>=r-pos
                if j in self.heavy:
                    self.heavy_splits += 1
                    child, = [u for u,v in self.labels.items() if v==j]
                    keep_left = children[child][0]==l
                    self.heavy.add(len(self.part))
                self.part[j],self.part[len(self.part)] = (left,right) if keep_left else (right,left)
                break
        lab = self.map(children)
        fixed = moved = 0
        for k,w in prev.items():
            if g[k]!=w:
                self.base.pop(k,None)
                continue
            d = sum(lab[u]!=self.labels[u] for u in k)
            if k in self.base:
                fixed += d
            else:
                moved += d
        assert fixed<=self.b
        self.fixed_moves += fixed
        self.dynamic_moves += moved
        self.insertions += sum(prev[k]!=g[k] for k in g)
        self.input_edits += changed(g,prev)
        z = graph(g,lab)
        self.output_edits += changed(z,self.g)
        self.g,self.labels = z,lab


def trial(rng,n,b,d,star):
    original = Counter()
    for _ in range(7*n):
        u,v = rng.sample(range(n),2)
        if star:
            u = n//2
        if u!=v:
            original[tuple(sorted((u,v)))] += rng.randint(1,9)
    raw = {i:(i,i+1) for i in range(n)}
    a,g = raw,original
    levels = []
    for _ in range(d):
        L = Layer(a,g,b)
        levels.append(L)
        a,g = L.part,L.g
    positions = list(range(1,n))
    rng.shuffle(positions)
    for pos in positions:
        old = original.copy()
        if original and rng.randrange(2):
            del original[rng.choice(list(original))]
        a,g = raw,original
        for L in levels:
            prev = L.g
            L.update(pos,a,g,old)
            assert L.dynamic_moves<=2*L.insertions*(n.bit_length()-1)
            assert L.output_edits<=2*(L.input_edits+2*(L.fixed_moves+L.dynamic_moves))
            old,a,g = prev,L.part,L.g
            ids = {x:i for i,(l,r) in a.items() for x in range(l,r)}
            assert graph(original,ids)==g
    return [sum(getattr(L,k) for L in levels) for k in ('splits','heavy_splits','fixed_moves','dynamic_moves')]


def heavy():
    # A lower oracle can return a star on the current children. The old
    # high-degree child keeps its identifier on a one-position fragment.
    children = {0:(0,32)}
    children.update({i:(31+i,32+i) for i in range(1,33)})
    g = Counter({(0,i):1 for i in range(1,33)})
    layer = Layer(children,g,4)
    children[0] = (0,1)
    children[33] = (1,32)
    layer.update(1,children,g,g)
    assert layer.heavy_splits==1 and not layer.fixed_moves
    assert not layer.output_edits
    print('retained heavy singleton, output edits',layer.output_edits)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(97)
    data = [trial(rng,40,8+i%61,4,i%3==0) for i in range(72)]
    report = list(map(sum,zip(*data)))
    assert all(report[:1]+report[2:]),report
    heavy()
    print('72 chains, layer splits, heavy splits, old and new endpoint moves',*report)
