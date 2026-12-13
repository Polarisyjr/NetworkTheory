"""M186-189. Audit an executed prefix against per-edge and per-layer bills.
Use raw edge identities, no pilot refinement and no early buffer refresh.
"""
from collections import Counter
from random import Random
from chain_terminal import Terminal,base
from chain_delta import DeltaLayer


class FullBuffer(DeltaLayer):
    def refresh(self,edges):
        super().refresh(edges)
        assert self.split==1
        self.tab.limit = self.tab.B


class Measured(Terminal):
    layer_type = FullBuffer

    def __init__(self,d,c,rng,depth):
        self.depth = depth
        super().__init__(d,c,rng)
        self.stats['refinements'] = 20
        self.limits = tuple(16-4*i for i in range(depth))
        self.book = [Counter() for _ in self.limits]
        self.actions = Counter()
        self.last = []
        self.period = 0

    def den(self,i):
        u,v,w = self.c[i]
        return max(self.floor,w*self.T-self.y[u]+self.y[v])

    def init(self,stage,initial=None):
        assert initial is None
        if stage != getattr(self, 'last_stage', None):
            self.last_stage = stage
            self.actions['phases'] += 1
        else:
            assert self.period == self.m
        self.period = 0
        self.actions['reads'] += 1
        self.last = [self.den(i) for i in range(self.m)]
        super().init(stage)
        for i,b in enumerate(self.book):
            b['normal' if i==0 else 'inherited'] += 1
            if i==0:
                b['tickets'] += 4*self.m
        self.check()

    def install(self,j):
        self.cutoff = j
        super().install(j)
        for b in self.book[j:]:
            b['installs'] += 1

    def check(self):
        s = self.actions
        assert self.m*s['reads']<=self.m*s['phases']+s['steps']
        ticks = s['steps']+s['reads']-1
        assert ticks <= 2*s['steps']+s['phases']
        assert s['changes']<=32*s['steps']
        fee = 4*self.m*s['reads']+2*s['changes']
        assert fee<=4*self.m*s['phases']+68*s['steps']
        for i,(b,L) in enumerate(zip(self.book,self.layers)):
            j = self.limits[i]
            assert b['tickets']<=fee and L.edits<=j
            assert b['normal']*j+L.edits<=(1+4*i)*b['tickets']
            assert b['inherited']==(self.book[i-1]['installs'] if i else 0)
            assert b['installs']==b['normal']+b['inherited']+b['redraw']
            assert b['installs']+base.K<=(base.K+1)*(b['normal']+b['inherited'])+self.cnt[i]
            tab = L.tab
            assert tab.limit==tab.B
            assert tab.stats['build_volume']<=tab.n+4*tab.stats['arrivals']
            assert tab.stats['births']<=tab.B+2*tab.stats['arrivals']

    def failure(self):
        self.cutoff = self.depth
        result = super().failure()
        if result:
            assert self.cutoff==self.depth
        else:
            self.book[self.cutoff]['redraw'] += 1
            for b in self.book[self.cutoff+1:]:
                b['inherited'] += 1
        self.check()
        return result

    def updates(self,hits):
        self.actions['reports'] += len(hits)
        return super().updates(hits)

    def move(self,option):
        prev = self.h.copy()
        old = [self.den(i) for i in range(self.m)]
        raw = self.edges.copy()
        reps = [L.rep.copy() for L in self.layers]
        outputs = [L.out.copy() for L in self.layers]
        tables = [L.tab.stats.copy() for L in self.layers]
        used = [L.edits for L in self.layers]
        self.cutoff = self.depth
        super().move(option)
        self.period += 1
        self.actions['steps'] += 1
        budget = self.T**2//(256*base.J)
        motion = 0
        requests = set()
        for i,h in enumerate(prev):
            now = self.den(i)
            jump = raw[i][2]*abs(now-old[i])
            motion += jump
            before = h*abs(self.last[i]-old[i])
            if self.h[i]!=h:
                assert h*abs(self.last[i]-now)>budget
                self.actions['changes'] += 1
                self.last[i] = now
                requests.update(raw[i][:2])
                debit = budget
            else:
                debit = 0
            assert debit + self.h[i]*abs(self.last[i]-now)<=before+jump
        assert motion<=32*budget
        seed = len(requests)
        old_count,fresh_count = seed,0
        for i,(b,L) in enumerate(zip(self.book,self.layers)):
            if i>self.cutoff:
                b['inherited'] += 1
                continue
            b['tickets'] += seed
            old_names = requests & reps[i].keys()
            fresh = requests - reps[i].keys()
            assert len(old_names)==old_count and len(fresh)==fresh_count
            assert len(requests)<=(1+4*i)*seed
            if i==self.cutoff:
                assert used[i]+len(requests)>self.limits[i]
                b['normal'] += 1
                b['spill'] += 1
                continue
            assert L.edits==used[i]+len(requests)
            roots = set(reps[i].values())
            born = set(L.mass)-roots-fresh
            images = {reps[i][x] for x in old_names}
            assert len(born)<=4*old_count and {reps[i][x] for x in born}<=images
            requests = images | fresh | born
            old_count,fresh_count = len(images),len(fresh)+len(born)
            new = L.out
            gone = outputs[i].keys()-new.keys()
            add = new.keys()-outputs[i].keys()
            assert all(new[k]==outputs[i][k] for k in new.keys() & outputs[i].keys())
            assert len(add)<=L.tab.stats['births']-tables[i]['births']
            assert len(gone)<=L.tab.stats['withdrawals']-tables[i]['withdrawals']
            b['net'] += len(gone)+len(add)
            b['fresh'] += len(born)
        self.check()


def run(d,c,seed,depth,steps):
    q = Measured(d,c,Random(seed),depth)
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
    assert q.actions['reports']>q.actions['changes']>0
    assert sum(x['spill'] for x in q.book)==q.stats['overflow']>0
    assert sum(x['net'] for x in q.book)>0
    if q.actions['steps']<steps:
        assert all(x['redraw'] for x in q.book)
    print('depth, steps, changes, reports',depth,q.actions['steps'],q.actions['changes'],
          q.actions['reports'],'install, redraw, spill, net, fresh',
          [tuple(x[k] for k in ('installs','redraw','spill','net','fresh')) for x in q.book])
    return q


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    n = 8
    c = [e for i in range(n-1) for e in ((i,i+1,1),(i+1,i,1))]
    t = run([1]+[0]*(n-2)+[-1],c,187,2,400)
    assert t.actions['steps']<400
    rng = Random(109)
    _,d,c = base.prepare(3,[(0,1,4),(1,2,2),(0,2,1)],0,2,rng)
    t = run(d,c,186,3,256)
    assert t.actions['steps']==256
