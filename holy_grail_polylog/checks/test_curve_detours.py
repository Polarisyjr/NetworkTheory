"""Stress substitutions before and after reweighting, against eager arithmetic."""
from collections import defaultdict
from random import Random
from curve_detours import Overlay,line


def check(L,seed,n):
    rng = Random(seed)
    obj = Overlay(L,seed)
    lines = defaultdict(list)
    for e in obj.virtual:
        name,j = line(e)
        lines[name].append((j,e))
    for row in lines.values():
        row.sort()
        assert [x for x,e in row]==list(range(len(row)))
    eager = [0]*len(obj.edges)
    switched = refreshed = peak = 0
    for step in range(n):
        if not step%3:
            f = rng.randrange(len(eager))
            before = [obj.read(i) for i in range(len(eager))]
            switched += obj.reweight(f,1<<rng.randrange(12))
            assert before==[obj.read(i) for i in range(len(eager))]
            assert not any(obj.due(i) for i in range(len(eager)))
        else:
            name = rng.choice(list(lines))
            row = lines[name]
            x = rng.randrange(len(row))
            y = rng.randrange(x+1,len(row)+1)
            t = rng.choice([-7,-3,2,8])
            for _,e in row[x:y]:
                for f,b in obj.routes[e]:
                    eager[f] += b*t
            due = obj.move(name,x,y,t)
            assert due=={f for f in range(len(eager)) if obj.due(f)}
            for f in due:
                obj.settle(f,rng.randint(9,30))
                refreshed += 1
        assert eager==[obj.read(i) for i in range(len(eager))]
        if step%37==0 or step+1==n:
            xform = defaultdict(list)
            for e in obj.virtual:
                assert obj.best(e)==(obj.price[e],obj.routes[e])
                bal = defaultdict(int)
                for f,b in obj.routes[e]:
                    u,v = obj.edges[f]
                    bal[u] += b
                    bal[v] -= b
                    assert obj.weights[f]<=obj.price[e]
                    xform[f].append((e,b))
                assert {v:x for v,x in bal.items() if x}=={e[0]:1,e[1]:-1}
            peak = max(peak,max(map(len,xform.values())))
            a = {e:rng.randrange(-9,10) for e in obj.virtual}
            z = [rng.randrange(-9,10) for _ in eager]
            # Verify the transpose through the occurrence lists.
            assert sum(a[e]*b*z[f] for e,p in obj.routes.items() for f,b in p)==sum(
                z[f]*b*a[e] for f,r in xform.items() for e,b in r)
    assert switched and refreshed and peak>1
    print('L virtual physical moves changes due peak',L,len(obj.virtual),len(eager),
          n,switched,refreshed,peak)


if __name__=='__main__':
    check(4,5,720)
    check(4,161,660)
    check(8,131,108)
