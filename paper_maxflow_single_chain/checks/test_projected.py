"""Check every delta against a fresh quotient and charge incidence visits."""
from random import Random
from paths import Selector
from projected import Projection
from test_flat import run
from test_rows import quotient


class Lookup:
    def __init__(self, rep):
        self.rep = rep
        self.reads = 0

    def __getitem__(self, k):
        self.reads += 1
        return self.rep[k]


def stress():
    rng = Random(169)
    n = 512
    f = Selector([None]+[rng.randrange(i) for i in range(1,n)],
                 {i:rng.randrange(1,32) for i in range(1,n)},[1]*n,3)
    def edge():
        a,b = rng.sample(range(n),2)
        return a,b,1<<rng.randrange(6)
    graph = {e:edge() for e in range(2048)}
    names = list(graph)
    q = Projection(graph,f.rep)
    assert not q.out
    current = {}
    ids = list(range(n))
    rng.shuffle(ids)
    steps = reads = 0
    while ids:
        steps += 1
        old = f.rep.copy()
        moves = []
        # Some requests are repeated, some vertices change twice.
        for _ in range(min(len(ids),rng.randrange(1,10))):
            x = ids.pop()
            moves.extend(f.mark(x)[0])
            assert not f.mark(x)[0]
        assert set(moves)=={i for i in range(n) if old[i]!=f.rep[i]}
        drop = rng.sample(names,20)
        add = {}
        for j,e in enumerate(drop):
            oldrow = graph.pop(e)
            if j<5:
                add[e] = oldrow
            elif j<10:
                add[e] = edge()
            else:
                names.remove(e)
                key = 2048 + 20*steps+j
                names.append(key)
                add[key] = edge()
        graph.update(add)
        view = Lookup(f.rep)
        dirty = q.stats['dirty']
        remove,insert = q.apply(drop,add,moves,view)
        reads += view.reads
        assert view.reads<=4*(q.stats['dirty']-dirty)
        final = quotient(graph,f.rep)
        assert remove == {e for e,v in current.items() if final.get(e)!=v}
        assert insert == {e:v for e,v in final.items() if current.get(e)!=v}
        for key in remove:
            del current[key]
        current.update(insert)
        assert current == final == q.out and graph == q.edges
        s = q.stats
        assert s['visits']<=2*(2*(n.bit_length()-1)+1)*s['born']
        assert s['dirty']<=s['born']+s['removed']+s['visits']
        assert s['published']<=2*s['dirty']
        assert q.apply([],{},(),Lookup(f.rep)) == (set(),{})
    assert len(q.out)==len(graph) and s['exposed']
    print('projection steps, lookup count, stats',steps,reads,sorted(s.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run(incremental=True)
    stress()
