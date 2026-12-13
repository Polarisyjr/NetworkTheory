"""M263–276. Audit actual ownership, drains, publications and received IDs."""
from collections import Counter, defaultdict
from fractions import Fraction
from random import Random
from chain_delta import Balanced
from flat import Flat, Static
from height_prune import Heights
from test_flat import selected
from rows import Undecided
from test_prefix_work import Measured, FullBuffer, base


class Prune(Heights):
    def __init__(self,*args):
        self.erased = set()
        super().__init__(*args)

    def erase(self,e):
        assert e not in self.erased
        self.erased.add(e)
        result = super().erase(e)
        self.audit()
        return result


class Traced(Balanced):
    pruner = Prune

    def __init__(self,*args):
        super().__init__(*args)
        self.R,self.M = {},{}
        # Equal sampled and true mass on each pair implies all M167
        # signed words have zero discrepancy. Diagnostic choice only.
        err = Counter()
        for i,pair in enumerate(self.prune.a):
            err[pair] += self.inv*(i in self.initial)-1
        assert not any(err.values())

    def delete(self,e):
        if self.inv==1:
            return super().delete(e)
        tick = self.ctx.tick
        i = self.local[e]
        assert i not in self.R
        self.R[i] = tick
        moved = super().delete(e)
        for j in moved:
            k = self.ids.index(j)
            assert k not in self.M
            self.M[k] = tick
        self.ctx.log.append((e,self,moved.copy()))
        self.check_log()
        return moved

    def check_log(self):
        p = self.prune
        R,J,M = set(self.R),p.erased,set(self.M)
        assert self.external==len(R) and R<=J and R.isdisjoint(M)
        assert M|R==set(range(len(self.ids)))-set(self.local.values())
        assert len(J)==p.deleted
        order = self.order
        assert len(set(order))==len(order)
        A = {i for i in order if self.reason.get(i)=='budget'}
        S = {i for i in order if self.reason.get(i)=='error'}
        assert A.isdisjoint(S) and not S
        chosen,departed = set(),set()
        for v in order:
            row = {i for i,_,_ in p.inc[v]}
            if v in A:
                assert len(row & R)>self.threshold
            if v in A|S:
                chosen.update(row)
            departed.update(row)
        assert J<=R|chosen and M<=departed
        assert self.threshold*len(A)<=2*len(R)
        assert len(J)<=len(R)+self.d*len(A|S)
        assert len(M)<=self.d*len(order)
        L = 8*p.b/self.ctx.delta
        assert self.d*len(order)<=L*len(R)
        assert p.stats['up']+p.stats['down']<=32*p.b*p.H*(1+2*p.b)*2*(1+L)*len(R)


class Base(Static):
    block_type = Traced


def owners(tick,removed,log,blocks):
    seen,displaced = set(),set()
    expected_R = {(v,v.ids[i]) for v in blocks for i,u in v.R.items() if u==tick}
    expected_M = {(v,v.ids[i]) for v in blocks for i,u in v.M.items() if u==tick}
    for e,block,moved in log:
        assert e in removed and e not in seen|displaced
        assert (block,e) in expected_R
        expected_R.remove((block,e))
        seen.add(e)
        assert moved.isdisjoint(seen|displaced)
        for j in moved:
            assert (block,j) in expected_M
            expected_M.remove((block,j))
        displaced.update(moved)
    assert not expected_R and not expected_M
    return displaced


class Checked(Flat):
    static_type = Base

    def __init__(self,*args):
        super().__init__(*args)
        self.tick = self.pool = self.notify = 0
        self.born = len(self.table)
        self.net = self.born
        self.records = []

    def apply(self,remove,insert):
        self.tick += 1
        old = self.base
        old.tick,old.log = self.tick,[]
        before,buffer = self.table.copy(),set(self.buffer)
        remove = tuple(remove)
        assert len(set(remove))==len(remove)
        blocks = {v for b in old.bins.values() for v in b.owner.values()
                  if v is not None and v.inv>1}
        result = super().apply(remove,insert)
        gone,new = result
        assert gone==before.keys()-self.table.keys()
        assert new.keys()==self.table.keys()-before.keys()
        assert all(before[e]==self.table[e] for e in before.keys() & self.table.keys())
        release = owners(self.tick,set(remove),old.log,blocks)
        self.records.append((self.tick,set(remove),old.log,blocks))
        self.notify += len(old.log)
        pool = insert.keys()|release
        self.pool += len(pool)
        if self.base is old:
            assert self.buffer.keys()<=buffer|pool
            assert new.keys()<=set(self.buffer.values())
            assert len(new)<=len(pool)
        else:
            assert self.B<=len(buffer)+len(pool) and not self.buffer
            assert len(self.table)<=self.B
        self.born += len(new)
        self.net += len(gone)+len(new)
        assert self.notify<=self.stats['edits']
        assert self.B*self.stats['refresh']+len(self.buffer)<=self.pool
        assert self.net+len(self.table)==2*self.born
        assert self.born<=self.B+2*self.pool
        self.audit()
        return result


def reject(fn,*args):
    try:
        fn(*args)
    except AssertionError:
        return 1
    raise AssertionError('forged trace accepted')


def block_run(B):
    t = Checked({i:(0,1,1) for i in range(512)},600,B,64,Fraction(1,32),None)
    # Attack a known selected edge, reaching the drain threshold
    # with two more keys already scheduled for external removal.
    for _ in range(8):
        e = selected(t)[0]
        t.apply([e],{e:(0,1,1)})
    ids = selected(t)[:3]
    t.apply(ids,{e:(0,1,1) for e in ids})
    assert t.stats['cancel']==2 and t.stats['released']>0
    tick,removed,log,blocks = t.records[-1]
    assert len(log)==1
    _,block,_ = log[0]
    bad = reject(owners,tick,removed,log+log,blocks)
    bad += reject(owners,tick,removed,[(ids[0],block,set())],blocks)
    bad += reject(owners,tick+1,removed,log,blocks)
    bad += reject(owners,tick,removed,[],blocks)
    assert len(block.prune.erased)>len(block.R)
    z = block.prune.stats
    assert z['up']>0
    assert t.stats['overflow']==int(B==200)
    if B==320:
        keys = list(t.buffer)
        t.apply(keys,{e:(0,1,1) for e in keys})
        assert t.stats['jump']==1 and t.notify==9
    print('block',B,'external, internal, releases, cancelled, scans, net, rejected',
          len(block.R),len(block.prune.erased)-len(block.R),len(block.M),
          t.stats['cancel'],z['up'],t.net,bad)



def small_capacity():
    # The compressed table fits at time zero. After a drain, the
    # deterministic balanced sampler can no longer compress odd groups.
    t = Checked({i:(0,1,1) for i in range(512)},600,200,64,Fraction(1,32),None)
    for _ in range(8):
        t.apply([selected(t)[0]],{})
    ids = selected(t)[:3]
    try:
        t.apply(ids,{e:(1,0,2) for e in ids})
    except Undecided as err:
        assert str(err)=='static output size'
        assert t.stats['overflow']==1 and len(t.base.output())>t.B
        print('undersized diagnostic rejected',t.B,len(t.base.output()))
        return
    raise AssertionError('expected an oversized full build')


def link(used,site,parent,gone,new):
    assert site not in used
    assert parent==(gone,new)
    used.add(site)


def quotient(edges,rep):
    return {e:(rep[a],rep[b],w) for e,(a,b,w) in edges.items() if rep[a]!=rep[b]}


class Logged(FullBuffer):
    def refresh(self,edges):
        super().refresh(edges)
        f = self.tab
        self.tab = Checked(self.project.out,f.n,f.B,f.target,f.delta,f.rng)
        assert self.tab.table==self.out
        self.out = self.tab.table
        self.sizes = {x:[list(self.rep.values()).count(r)] for x,r in self.rep.items()}
        self.packets = []
        self.incoming = self.edited = self.outgoing = 0
        self.initial = len(edges)
        self.opening = len(self.out)

    def publish(self,g,requests,gone,new):
        x = self.project.edges.copy()
        before = self.out.copy()
        projected = self.project.out.copy()
        images = self.rep.copy()
        prev = self.tab.stats.copy()
        visits = self.project.stats['visits']
        gone = set(gone)
        assert gone<=x.keys() and (new.keys() & x.keys())<=gone
        new = new.copy()
        result = super().publish(g,requests,gone,new)
        y = {e:t for e,t in x.items() if e not in gone}
        y.update(new)
        assert y==self.project.edges
        changed = {i for i,r in images.items() if self.rep[i]!=r}
        assert self.changed==changed
        scans = sum((u in changed)+(v in changed) for e,(u,v,w) in x.items() if e not in gone)
        assert self.project.stats['visits']==visits+scans
        sizes = Counter(self.rep.values())
        for i,r in self.rep.items():
            if i not in images:
                assert r==i and sizes[r]==1
                self.sizes[i] = [1]
            if i in changed:
                seq = self.sizes[i]
                seq.append(sizes[r])
                if len(seq)>=3:
                    assert 2*seq[-1]<=seq[-3]
        assert projected==quotient(x,images)
        now = quotient(y,self.rep)
        assert now==self.project.out==self.tab.edges
        # A same-key replacement at the physical layer always changes weight.
        removed = {e for e in projected if now.get(e)!=projected[e]}
        added = {e for e in now if projected.get(e)!=now[e]}
        assert self.tab.stats['edits']-prev['edits']==len(removed)+len(added)
        out = before.keys()-self.out.keys(),{i:t for i,t in self.out.items() if i not in before}
        assert out==result[1]
        self.packets.append(((gone,new),out))
        self.incoming += len(gone)+len(new)
        self.edited += len(removed)+len(added)
        self.outgoing += len(out[0])+len(out[1])
        h = 2*self.tab.n.bit_length()-1
        assert max(map(len,self.sizes.values()))<=h+1
        assert self.edited<=(2+4*h)*(self.initial+self.incoming)
        assert self.project.stats['visits']<=2*h*(self.initial+self.incoming)
        assert len(self.packets)==self.tab.tick
        return result


class Audit(Measured):
    layer_type = Logged

    def __init__(self,*args):
        self.history = defaultdict(list)
        self.used = set()
        self.calls = self.forwarded = 0
        super().__init__(*args)

    def install(self,j):
        super().install(j)
        for i in range(j,self.depth):
            self.history[i].append(self.layers[i])

    def move(self,op):
        before = self.edges.copy()
        h = self.h.copy()
        lengths = [len(L.packets) for L in self.layers]
        super().move(op)
        keys = {e for e in before if before[e]!=self.edges[e]}
        assert all(h[e]!=self.h[e] for e in keys)
        prev = keys,{e:self.edges[e] for e in keys}
        origin = (0,self.actions['steps'])
        for i,L in enumerate(self.layers[:self.cutoff]):
            if len(L.packets)==lengths[i]:
                assert not prev[0] and not prev[1]
                break
            assert len(L.packets)==1+lengths[i]
            packet,result = L.packets[-1]
            link(self.used,origin,prev,*packet)
            self.calls += 1
            self.forwarded += int(i>0)
            prev = result
            origin = (i+1,len(self.history[i]),len(L.packets))

    def totals(self):
        allowance = 2*self.actions['changes']
        totals = []
        for i in range(self.depth):
            rows = self.history[i]
            assert len(rows)==self.book[i]['installs']
            raw = sum(L.incoming for L in rows)
            net = sum(L.outgoing for L in rows)
            cost = sum(L.edited for L in rows)
            assert raw<=allowance and net==self.book[i]['net']
            assert net==sum(L.tab.net-L.opening for L in rows)
            assert sum(len(L.packets) for L in rows)<=self.actions['steps']
            allowance = net
            totals.append((len(rows),raw,cost,net))
        assert self.calls==sum(len(L.packets) for rows in self.history.values() for L in rows)
        return totals


def chain(d,c,seed,depth,steps):
    q = Audit(d,c,Random(seed),depth)
    q.init(0)
    while q.actions['steps']<steps:
        options = q.query()
        if not options:
            if q.failure():
                break
            continue
        q.move(options[0])
        if q.period==q.m:
            q.init(0)
    assert q.forwarded and q.stats['overflow'] and q.stats['weight']
    sample = next(out for row in q.history[0] for _,out in row.packets if out[0] or out[1])
    bad = reject(link,set(),1,sample,set(),{})
    bad += reject(link,{1},1,sample,*sample)
    print('steps, matched, child, rejected, (installs,input,projection,net)',
          q.actions['steps'],q.calls,q.forwarded,bad,q.totals())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    block_run(200)
    block_run(320)
    small_capacity()
    n = 8
    c = [e for i in range(n-1) for e in ((i,i+1,1),(i+1,i,1))]
    chain([1]+[0]*(n-2)+[-1],c,187,2,400)
    _,d,c = base.prepare(3,[(0,1,4),(1,2,2),(0,2,1)],0,2,Random(109))
    chain(d,c,186,3,256)
