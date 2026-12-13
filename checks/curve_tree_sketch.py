"""Stress the small-parameter forest sketches used for one contraction query."""
from collections import defaultdict
from random import Random


def prefixed_read(n, edges, intervals, keys, ignored):
    # Original vertices numbered in reference-tree preorder. Each range has
    # a component label. Remove both endpoints of ignored edges after range sums.
    p = [[0,0,0] for _ in range(n)]
    for e,r in keys.items():
        u,v = edges[e]
        for i,x in enumerate((1,e,r)):
            p[u][i] += x
            p[v][i] -= x
    pref = [(0,0,0)]
    for a in p:
        pref.append(tuple(x+y for x,y in zip(pref[-1],a)))
    signatures = defaultdict(lambda:[0,0,0])
    pos = {}
    for a,b,j in intervals:
        for i in range(3):
            signatures[j][i] += pref[b][i]-pref[a][i]
        for v in range(a,b):
            pos[v] = j
    for e in ignored & keys.keys():
        u,v = edges[e]
        for i,x in enumerate((1,e,keys[e])):
            signatures[pos[u]][i] -= x
            signatures[pos[v]][i] += x
    return signatures


def merge(labels,a,b):
    a,b = labels[a],labels[b]
    if a==b:
        return False
    for i,v in enumerate(labels):
        if v==b:
            labels[i] = a
    return True


def recover(rng,n,edges,intervals,h,alive,ignored,k):
    labels = list(range(k))
    forest = set()
    for _ in range(k.bit_length()+1):
        outgoing = {}
        needs = {labels[v] for e in alive-ignored for v in h[e]
                 if labels[h[e][0]]!=labels[h[e][1]]}
        if not needs:
            return forest
        for _ in range(48):
            if needs==outgoing.keys():
                break
            for scale in range(len(edges).bit_length()+1):
                keys = {e:rng.getrandbits(96) for e in sorted(alive)
                        if scale==0 or rng.getrandbits(scale)==0}
                sig = prefixed_read(n,edges,intervals,keys,ignored)
                total = defaultdict(lambda:[0,0,0])
                for j,t in sig.items():
                    for i,v in enumerate(t):
                        total[labels[j]][i] += v
                for j,(cnt,idx,tag) in total.items():
                    e = cnt*idx
                    if abs(cnt)!=1 or e not in keys or tag!=cnt*keys[e]:
                        continue
                    assert e in alive-ignored
                    u,v = map(labels.__getitem__,h[e])
                    assert u!=v and j==(u if cnt==1 else v)
                    outgoing[j] = e
        assert needs==outgoing.keys()
        for e in outgoing.values():
            if merge(labels,*h[e]):
                forest.add(e)
    raise AssertionError('unmerged components')


def trial(seed):
    rng = Random(seed)
    n,k,t = 54,7,3
    # A spine with side branches. Each branch is a separate contracted
    # component, and the root component occupies several disjoint intervals.
    labels = []
    for j in range(1,k):
        labels += [0,0]+[j]*7
    intervals = []
    for i,x in enumerate(labels):
        if not i or labels[i-1]!=x:
            intervals.append([i,i+1,x])
        intervals[-1][1] = i+1
    edges = {e:tuple(rng.sample(range(n),2)) for e in range(1,351)}
    h = {e:(labels[u],labels[v]) for e,(u,v) in edges.items()}
    ignored = set(rng.sample(list(edges),13))
    init = set(edges)-ignored
    saved = {}
    alive = set(edges)
    masks = range(1,1<<(k-1))
    def crosses(e,mask):
        u,v = h[e]
        return ((mask>>u)^(mask>>v))&1
    checks = 0
    for level in range(24):
        # Forest sketches use independent coins. The level survival schedule
        # may equivalently be generated as we go, without seeing future coins.
        before = alive-ignored
        if not any(u!=v for u,v in map(h.get,before)):
            break
        forests = []
        for _ in range(t):
            f = recover(rng,n,edges,intervals,h,alive,ignored,k)
            forests.append(f)
            ignored.update(f)
            for e in f:
                saved[e] = 1<<level
        rest = alive-ignored
        for mask in masks:
            width = sum(crosses(e,mask) for e in before)
            f = min(forests,key=lambda forest:sum(crosses(e,mask) for e in forest))
            marked = {e for e in f if crosses(e,mask)}
            assert len(marked)<=width//t
            # Recover the residual crossing set from marks on one forest.
            adj = defaultdict(list)
            for e in f:
                u,v = h[e]
                adj[u].append((v,e in marked))
                adj[v].append((u,e in marked))
            part = {}
            for v in range(k):
                if v in part:
                    continue
                part[v] = (v,0)
                stack = [v]
                while stack:
                    u = stack.pop()
                    for w,bit in adj[u]:
                        if w not in part:
                            part[w] = (v,part[u][1]^bit)
                            stack.append(w)
            for e in rest:
                u,v = h[e]
                assert part[u][0]==part[v][0]
                assert (part[u][1]^part[v][1])==crosses(e,mask)
            checks += 1
        alive = {e for e in sorted(alive) if rng.getrandbits(1)}
    else:
        raise AssertionError('too many levels')
    ratios = []
    for mask in masks:
        original = sum(crosses(e,mask) for e in init)
        estimate = sum(w*crosses(e,mask) for e,w in saved.items())
        assert estimate and original
        ratios.append(estimate/original)
    return checks,len(saved),min(ratios),max(ratios)


if __name__=='__main__':
    rows = [trial(91+i) for i in range(12)]
    a,b,c,d = zip(*rows)
    print('seeds=12 forests_per_layer=3 projection_checks=%d max_saved=%d cut_ratio=[%.4f,%.4f]'
          % (sum(a),max(b),min(c),max(d)))
