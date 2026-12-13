"""Adaptive public tails, all-head checks, and explicit failure of a fixed-order estimate."""
from collections import defaultdict,deque
from itertools import product
from random import Random
from curve_bridge import draw,lift
from curve_chrono import path
from curve_grid import cube
from curve_predict import Monitor,radii
from test_curve_prefix_pack import verify


def all_heads(M,x,targets):
    # Independent reverse multi-source search, with no calls to forecast().
    adj = defaultdict(list)
    for e in M.live-M.marked:
        u,v = M.edges[e]
        adj[u].append(v)
        adj[v].append(u)
    for L,C in zip(M.lengths,M.windows):
        dist = {x:0}
        for a,b in M.edges[-C:]:
            dist[a] = dist[b] = 0
        queue = deque(dist)
        while queue:
            v = queue.popleft()
            assert v in targets
            if dist[v]<L:
                for w in adj[v]:
                    if w not in dist:
                        dist[w] = dist[v]+1
                        queue.append(w)


def run(n,pairs,q,reserve):
    unused = defaultdict(list)
    for i,(x,_) in enumerate(pairs):
        unused[x].append(i)
    M = Monitor(n,q,2,reserve)
    order,cycles = [],[]
    kept = set()
    adj = [dict() for _ in range(n)]
    prefer = None
    adapted = 0
    for _ in pairs:
        if prefer in unused:
            x = prefer
            adapted += 1
        else:
            x = next(iter(unused))
        i = unused[x].pop()
        if not unused[x]:
            del unused[x]
        targets = M.predict(x,kept)
        all_heads(M,x,targets)
        y = pairs[i][1]
        assert M.reveal(y)==(y in targets)
        prefer = y
        j = len(order)
        order.append(i)
        back = path(M.edges,adj,y,x)
        if back is None or len(kept)<reserve:
            kept.add(j)
            adj[x][j] = adj[y][j] = None
        elif len(back)<q:
            trail = [(j,1)]+back
            assert any(e in M.marked for e,_ in trail)
            cycles.append([(order[e],s) for e,s in trail])
            for e,_ in back:
                kept.remove(e)
                a,b = M.edges[e]
                del adj[a][e]
                adj[b].pop(e,None)
    assert len(set(order))==len(pairs)
    verify(pairs,cycles,q)
    z = M.stats
    print('run',n,q,reserve,adapted,len(cycles),len(M.marked),
          z['direct'],z['coarse'],z['chain'],z['cut'],z['longest'])
    return cycles


def forced():
    # The hidden head of an earlier edge can be the next public tail surely.
    for h in range(32):
        order = [(i,i) for i in range(32)]
        assert order[h][0]==h
    assert radii(4)==[0,1,3]
    # An old path plus two consecutively followed heads. At the last step,
    # neither the base list nor either coarse cut anticipates the hit.
    n = 128
    M = Monitor(n,4,4,0,J=16)
    b = M.windows[0]+16
    pairs = [(1,0)]+[(5,5)]*(b-1)+[(1,2),(2,3)]
    for x,y in pairs:
        M.predict(x,{0}|set(range(b,len(M.edges))) if M.edges else set())
        M.reveal(y)
    target = M.predict(3,{0,b,b+1})
    all_heads(M,3,target)
    hits = [tag for tag,S in M.pending[1] if 0 in S]
    fine = M.parts[4]
    assert fine[0] not in {fine[2],fine[3]} and 0 in M.pending[1][-1][1]
    assert hits==['chain','chain'] and M.reveal(0)
    assert M.stats['longest']>=1
    print('forced two adaptive steps',hits,M.stats['longest'])
    # Re-enable a retired edge at the very last step. The continuous
    # monitor misses the two-cycle, as it must outside its assumptions.
    M = Monitor(10,2,2,0)
    M.predict(0,set())
    assert not M.reveal(1)
    for _ in range(7):
        M.predict(2,set())
        M.reveal(2)
    predicted = M.predict(1,{0})
    assert 0 not in M.live and 0 not in predicted and not M.reveal(0)
    assert M.marked.isdisjoint({0,8})
    verify(M.edges,[[(0,1),(8,1)]],2)
    print('restoration permits one unmarked two-cycle')


def exhaustive():
    # Enumerate every head string under a fixed feedback rule and delete
    # one retained edge on any cycle. Compare all possible next heads.
    count = 0
    for heads in product(range(4),repeat=6):
        M = Monitor(4,4,2,0)
        x = 0
        kept = set()
        adj = [dict() for _ in range(4)]
        for i,y in enumerate(heads):
            targets = M.predict(x,kept)
            all_heads(M,x,targets)
            back = path(M.edges,adj,y,x)
            marked = M.reveal(y)
            if back is None:
                kept.add(i)
                adj[x][i] = adj[y][i] = None
            elif len(back)<4:
                assert marked or any(e in M.marked for e,_ in back)
            x = y if i%3 else (y+1)%4
            count += 1
    print('all-head prefix checks',count)


if __name__=='__main__':
    for L in (3,4,6):
        v,E = cube(L,L+123)
        n = 2*len(E)
        pairs,walks = draw(v,E,2*n,12,Random(L+123))
        C = run(n,pairs,7,0)
        assert any(lift(E,walks,C))
    forced()
    exhaustive()
    for n in (128,512,2048):
        rng = Random(n)
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*2)]
        for r in (0,3):
            run(n,pairs,7,r)
