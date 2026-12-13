"""M113: check weighted cuts, tree paths, adaptive MWU and the family moment."""
from collections import Counter
from fractions import Fraction as F
from random import Random
from cones import cones, loads, parameters, ranked_parameters


def trial(n,g,j,stats,ranked=False):
    p = len(g)
    _,_,P = (ranked_parameters if ranked else parameters)(n,g)
    T = (P*p+j-1)//j
    k = 1 << (((T*(2*p-1).bit_length()+P-1)//P)-1).bit_length()
    w = [T]*p
    accum = Counter()
    hi = max(c for _,_,c in g)
    for _ in range(k):
        W = sum(w)
        h = [p*v+W for v in w]
        tree,events = cones(n,g,w,audit=True,ranked=ranked)
        stats.update(events)
        stats['rounds'] += 1
        cap = loads(n,g,tree)
        # Recover independent cut loads via each input edge's tree path.
        adj = [[] for _ in range(n)]
        for e in tree:
            a,b,_ = g[e]
            adj[a].append((b,e))
            adj[b].append((a,e))
        brute = Counter()
        for a,b,c in g:
            prev = {a:None}
            todo = [a]
            for u in todo:
                for v,e in adj[u]:
                    if v not in prev:
                        prev[v] = u,e
                        todo.append(v)
            while b!=a:
                b,e = prev[b]
                brute[e] += c
        assert cap==brute
        assert sum(h[e]*x*(hi//g[e][2]) for e,x in cap.items())<=P*p*W*hi
        skip = 0
        for e,x in cap.items():
            c = g[e][2]
            if x>T*c:
                skip += 1
            else:
                accum[e] += F(x,c)
                w[e] += (w[e]*x+T*c-1)//(T*c)
        assert skip<=j and (sum(w)-W)*T<=(P+1)*W
    assert max(accum.values(),default=0)<=k*(4*P+2)
    stats['families'] += 1


def main(ranked=False):
    rng = Random(113)
    stats = Counter()
    trial(4,[(0,1,1),(0,2,1),(1,2,2**30),(0,3,1)],2,stats,ranked)
    assert stats['grow'] and stats['long_bridge']
    for n in range(2,21):
        for _ in range(3):
            row = [(rng.randrange(i),i,1<<rng.randrange(31)) for i in range(1,n)]
            row.extend((*rng.sample(range(n),2),1<<rng.randrange(31)) for _ in range(n))
            trial(n,row,rng.randrange(1,len(row)),stats,ranked)
    for r in (2,4,8,16,32):
        n = 4*r
        g = [(i,i+1,2) for i in range(n-1)]+[(i,i+2*r,1) for i in range(2*r)]
        trial(n,g,r,stats,ranked)
    if ranked:
        assert stats['drop_0'] + stats['drop_1'] > 0
        groups = {int(t[5:]) for t in stats if t.startswith('drop_')}
        assert max(groups) >= 4
        print('rank drops',sorted(groups))
    print('families, rounds, subproblems, long bridges, growth steps',
          *(stats[k] for k in ('families','rounds','parts','long_bridge','grow')))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
