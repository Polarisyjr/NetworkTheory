"""Exact changing-scale interval comparisons for wired unit 3D grids."""
from fractions import Fraction as F
from random import Random
from curve_grid import cube
from curve_separator import build,replace
from curve_pivot_blocks import Core,interval
from curve_pivot import Prefix
from random_curve import projection,lift


def run(L,parts,seed):
    rng = Random(seed)
    n,raw = cube(L,seed,True)
    edges,c = lift(raw,0,1)
    N = len(edges)
    M = N//2
    groups = [[j for i in range(M) if parts*i//M==r for j in (i,i+M)]
              for r in range(parts)]
    nodes = [{v for i in ids for v in edges[i][:2]} for ids in groups]
    S = [F(2)**rng.randrange(0,3) for _ in edges]
    cores = [Core(n,edges,ids,{v for v in nodes[j] if
              sum(v in x for x in nodes)>1},S) for j,ids in enumerate(groups)]
    load = [s*s*F(u,2) for s,(_,_,u) in zip(S,edges)]
    T = set()
    def current():
        y = projection(n,edges,[s*s for s in S],load)
        return [s*a for s,a in zip(S,y)]
    vals = [current()]
    roots = [build([C.state(S,load,T) for C in cores])]
    unit = F(1,2048)
    count = [0]*5
    def oracle(l,r):
        reset,diff,stats = interval(roots[l],roots[r],unit)
        for j,w in enumerate(stats):
            count[j] += w
        for i,(a,b) in enumerate(zip(vals[l],vals[r])):
            if i in reset:
                assert reset[i]==b
            else:
                assert abs(diff.get(i,0)-(b-a))<=unit
        return reset,diff
    prefix = Prefix(vals[0],oracle)
    for j in range(1,17):
        r = (j//2)%parts
        ids = groups[r]
        if j%2:
            i = ids[0]
            T.add(i)
            new = cores[r].s[0]*F(2)**(8 if (j//2//parts)%2==0 else -5)
            assert new!=S[i]
            # Pivot around a deliberately inexact scalar.
            load[i] += (new**2-S[i]**2)*(vals[-1][i]+unit/8)/S[i]
            S[i] = new
        else:
            i = rng.choice(ids)
            load[i] += S[i]*F(rng.choice((-1,1)),128)
        roots.append(replace(roots[-1],parts,r,cores[r].state(S,load,T)))
        vals.append(current())
        prefix.add(j)
        for i,b in enumerate(vals[-1]):
            assert abs(prefix.read(i)-b)<=len(prefix.blocks)*unit
    assert count[2] and count[4]
    if parts>1:
        assert count[1]
    print('side blocks promoted nodes pruned visits gram pruned',L,parts,len(T),*count)


if __name__=='__main__':
    run(3,1,126)
    run(3,3,126)
    run(4,4,127)
