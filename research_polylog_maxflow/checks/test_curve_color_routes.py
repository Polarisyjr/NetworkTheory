"""Compare list and bucket queries, replay routes and exercise scheduled repairs."""
from collections import Counter
from random import Random
from curve_color_routes import draw, eager, Lazy, batch, online, Dynamic, cycles


def audit(n,edges,k,g,live,answer):
    assert set(answer)==set(live)
    assert max(Counter(live.values()).values(),default=0)<=n//g
    count = Counter()
    for x,p in answer.items():
        assert len(p)==k and len(set(p))==k
        assert edges[p[0]][0]%g==live[x] and edges[p[-1]][1]==x
        assert all(edges[e][1]==edges[f][0] for e,f in zip(p,p[1:]))
        count.update(p)
    return max(count.values(),default=0)


def exercise(bits,h,n,reps):
    g = 1<<bits
    k = ((bits+h)//(h+1))<<h
    rng = Random(2026)
    edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*(30+6*reps))]
    shifts = [rng.randrange(g) for _ in range(reps)]
    trials = draw(n,edges,bits,h,shifts)
    assert trials and draw(n,edges[:n*(2*(k-2)+2*reps)],bits,h,shifts) is None
    low = [x%(g//4) for x in range(n)]
    table = eager(n,edges,bits,h,trials,2,low,10)
    lazy = [Lazy(n,edges,bits,h,t) for t in trials]
    for x in range(n):
        for c in range(low[x],g,g//4):
            want = table.get((x,c),[])
            got = [p for index in lazy for p in index.query(x,c,10,100000)]
            assert want==got
            for p in got:
                audit(n,edges,k,g,{x:c},{x:p})
    print('points, possible, indexed, paths',n,4*n,len(table),sum(map(len,table.values())))
    if len(table)<4*n:
        assert n==512 and any(not t.query(0,0,10,0) for t in lazy)
        return

    colors = [x%g for x in range(n)]
    requests = list(enumerate(colors))
    peaks = []
    for method,param in [(batch,k),(online,4)]:
        rng.shuffle(requests)
        routes = method(requests,table,param)
        peaks.append(audit(n,edges,k,g,dict(requests),routes))
    print('batch and online actual peak',*peaks)
    dyn = Dynamic(n,table,4)
    steps = migrated = peak = refresh = 0
    live = {}
    def event(x=None,c=None):
        nonlocal steps,migrated,peak,refresh
        if x is not None:
            live.pop(x,None)
            if c is not None:
                live[x] = c
        before = dyn.answer.copy()
        changed = dyn.step(x,c)
        assert set(y for y in live if dyn.answer[y]!=before.get(y))<=changed
        migrated += len(changed-{x})
        refresh = max(refresh,len(changed))
        assert len(changed)<=dyn.top+2
        peak = max(peak,audit(n,edges,k,g,live,dyn.answer))
        groups = Counter()
        for y,(level,q) in dyn.stage.items():
            size = 1<<max(0,level)
            assert dyn.time//size-q<=4
            groups[level,q] += 1
        steps += 1

    for x,c in requests:
        event(x,c)
    for _ in range(150):
        x = rng.choice(list(dyn.answer))
        y = rng.choice([y for y in live if low[x]==low[y] and live[x]!=live[y]])
        a,b = live[x],live[y]
        event(x)
        event(y)
        event(x,b)
        event(y,a)
    for _ in range(n*4):
        event()
    assert all(j==dyn.top for j,q in dyn.stage.values())
    print('updates, reroutes, max scheduled, peak',steps,migrated,refresh,peak)


def back():
    rng = Random(1931)
    n,bits,h,reps = 32,5,4,96
    start = n*(30+6*reps)
    edges = [(rng.randrange(n),rng.randrange(n)) for _ in range(start+2*n)]
    selected = {}
    targets = set()
    for e in range(start,len(edges)):
        x,y = edges[e]
        if x not in selected and y not in targets and x!=y:
            selected[x] = y
            targets.add(y)
    shifts = [rng.randrange(n) for _ in range(reps)]
    trials = draw(n,edges[:start],bits,h,shifts)
    low = [selected.get(x,0) for x in range(n)]
    table = eager(n,edges,bits,h,trials,0,low,12)
    routes = batch(list(selected.items()),table,16)
    assert routes
    peak = audit(n,edges,16,n,selected,routes)
    cover = list(cycles(n,edges,start,routes))
    used = set()
    for loop in cover:
        assert len(loop)<=17 and len(set(edges[e][0] for e in loop))==len(loop)
        for i,e in enumerate(loop):
            assert edges[loop[i-1]][1]==edges[e][0] and e not in used
            used.add(e)
    assert used
    print('singleton targets, peak, cycles, covered',len(selected),peak,len(cover),len(used))


if __name__=='__main__':
    exercise(4,3,32,48)
    exercise(8,3,512,3)
    back()
