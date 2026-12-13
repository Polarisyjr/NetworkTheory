"""M117. Dyadic time blocks on a changing basis tree. All input quantities integral."""
from collections import Counter
from tour import Connectivity, Tour


def crossing_edges(dc,labels):
    """labels keys are roots in the separate basis forest. Temporarily join equal colors."""
    codes = {}
    for x in labels.values():
        codes.setdefault(x,len(codes))
    if len(codes)<2:
        return set()
    # The caller supplies a callback through the labels dictionary's root node mapping.
    forest = labels.forest
    def code(v):
        return codes[labels[forest.node[v].root()]]
    found = {}
    for bit in range((len(codes)-1).bit_length()):
        def color(v):
            return (code(v)>>bit)&1
        heads = {}
        tmp = []
        for r,x in labels.items():
            z = (codes[x]>>bit)&1
            if z not in heads:
                heads[z] = r.v
            else:
                key = ('side',len(tmp))
                dc.insert(key,heads[z],r.v)
                tmp.append(key)
        a,b = heads[0],heads[1]
        tree = dc.f[0]
        while tree.connected(a,b):
            key = tree.crossing(a,b,color)
            assert key[0]=='real'
            found[key] = dc.delete(key)
        for key in tmp:
            dc.delete(key)
    for key,ends in found.items():
        dc.insert(key,*ends)
    return {k for _,k in found}


class Labels(dict):
    def __init__(self,tree):
        super().__init__()
        self.forest = tree


def replay(tree,op):
    kind = op[0]
    if kind=='link':
        tree.link(*op[1:])
    elif kind=='cut':
        tree.cut(op[1])
    else:
        assert kind=='add'
        tree.node[op[1]].root().add(op[2])


class Blocks:
    """Watches real edges with weights w; alert tolerance is tol/w in potential ticks."""
    replay_history = True

    def __init__(self,n,tree,edges,scales,steps,tol,rng):
        self.rng = rng
        self.time = 0
        self.limit = steps
        self.stats = Counter()
        self.tol = tol
        self.levels = steps.bit_length()
        self.scales = tuple(scales)
        self.graph = {w:Connectivity(n) for w in self.scales}
        self.current = Tour(n)
        self.past = [Tour(n) for _ in range(self.levels)] if self.replay_history else []
        self.log = [[] for _ in self.past]
        self.tree = tree.copy()
        self.edges = edges.copy()
        for e,(a,b) in tree.items():
            for T in self.past+[self.current]:
                T.link(e,a,b)
            for g in self.graph.values():
                g.insert(('basis',e),a,b)
        assert len(tree)==n-1
        for e,(a,b,w) in edges.items():
            if a!=b:
                self.graph[w].insert(('real',e),a,b)

    def record(self,op):
        for i,row in enumerate(self.log):
            # Edits at the left endpoint set the initial weight of this block.
            if op[0]!='edit' or self.time%(1<<i):
                row.append(op)
        if op[0]!='edit':
            replay(self.current,op)

    def exchange(self,delete,insert):
        for e in delete:
            del self.tree[e]
            self.record(('cut',e))
            for g in self.graph.values():
                g.delete(('basis',e))
        for e,(a,b) in insert.items():
            self.tree[e] = (a,b)
            self.record(('link',e,a,b))
            for g in self.graph.values():
                g.insert(('basis',e),a,b)

    def edit(self,e,row):
        if e in self.edges:
            a,b,w = self.edges.pop(e)
            if a!=b:
                self.graph[w].delete(('real',e))
        if row is not None:
            a,b,w = row
            self.edges[e] = row
            if a!=b:
                self.graph[w].insert(('real',e),a,b)
        self.record(('edit',e))

    def move(self,separate,adds):
        # Change one value per component of the temporarily cut basis.
        saved = {e:self.tree[e] for e in separate}
        for e in saved:
            self.record(('cut',e))
        for u,dx in adds:
            self.record(('add',u,dx))
        for e,(u,v) in saved.items():
            self.record(('link',e,u,v))
        self.time += 1
        assert self.time<=self.limit
        hits = set()
        for level in range((self.time&-self.time).bit_length()):
            hits.update(self.finish(level))
        return hits

    def finish(self,level):
        old = self.past[level]
        log = self.log[level]
        cut = {op[1] for op in log if op[0]=='link' and op[1] in self.tree}
        changed = {op[1] for op in log if op[0]=='edit' and op[1] in self.edges}
        now = self.current
        reps = [0]
        for e in cut:
            reps.extend(self.tree[e])
            now.cut(e)
        diffs = {}
        for v in reps:
            r = now.node[v].root()
            diffs[r] = now.node[v].value()-old.node[v].value()
        assert len(diffs)==1+len(cut)
        self.stats['blocks'] += 1
        self.stats['pieces'] += len(diffs)
        self.stats['exclude'] += len(changed)
        self.stats['events'] += len(log)
        hits = self.query(cut,changed,diffs)
        for op in log:
            if op[0]!='edit':
                replay(old,op)
        log.clear()
        return hits

    def enumerate_cut(self,g,labels):
        return crossing_edges(g,labels)

    def query(self,cut,changed,diffs):
        now = self.current
        removed = []
        for e in changed:
            a,b,w = self.edges[e]
            if a!=b:
                self.graph[w].delete(('real',e))
                removed.append((e,a,b,w))
        hits = set()
        for w,g in self.graph.items():
            # Largest power of two <= tol/(2*levels*w), or one tick.
            cap = self.tol//(2*self.levels*w)
            width = 1<<max(0,cap.bit_length()-1)
            shift = self.rng.randrange(width)
            labels = Labels(now)
            for r,val in diffs.items():
                labels[r] = (val+shift)//width
            if len(set(labels.values()))<2:
                continue
            for e in cut:
                g.delete(('basis',e))
            ids = self.enumerate_cut(g,labels)
            self.stats['reported'] += len(ids)
            hits.update(ids)
            for e in cut:
                g.insert(('basis',e),*self.tree[e])
        for e,a,b,w in removed:
            self.graph[w].insert(('real',e),a,b)
        for e in cut:
            now.link(e,*self.tree[e])
        return hits
