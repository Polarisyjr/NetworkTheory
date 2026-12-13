"""Check both access directions, primal divergence and dual integrability."""
from collections import defaultdict
from fractions import Fraction as F
from random import Random
from curve_boxes import Boxes,Grid,add,clean,vertex


def test(L,seed,trials):
    grid = Grid(L,seed)
    rng = Random(seed)
    m = grid.ret
    adj = defaultdict(list)
    for j,(p,q) in enumerate(grid.edges):
        u,v = vertex(p,L),vertex(q,L)
        adj[u].append((v,j,1))
        adj[v].append((u,j,-1))
    peak = 0
    for k in range(trials):
        boxes = Boxes(grid,rng)
        cols = [boxes.column(i) for i in range(m+1)]
        rows = [defaultdict(int) for i in range(m+1)]
        for i,col in enumerate(cols):
            for j,b in col.items():
                rows[j][i] = b
        for j in range(m+1):
            row = boxes.row(j)
            assert row==rows[j], (j,row,rows[j])
            peak = max(peak,len(row))
            # Recover potentials for this row and check all edges.
            src = (0,0,0)
            pi = {src:0}
            todo = [src]
            for u in todo:
                for v,i,d in adj[u]:
                    a = pi[u]-d*row.get(i,0)
                    if v not in pi:
                        pi[v] = a
                        todo.append(v)
                    assert pi[v]==a
            assert len(pi)==len(adj)
        plane = boxes.plane()
        assert plane[m]==1 and len(plane)<=1+L*L
        for h in ({m:1},grid.channels[k%L,(k//L)%L]):
            tau = [F(rng.randint(1,8),8) for _ in range(m)]+[F(2)**rng.choice([-10,10])]
            z = [F(rng.randint(-8,8),8) for i in tau]
            w = [F(rng.randint(-8,8),8) for i in tau]
            primal = dual = 0
            for i,col in enumerate(cols):
                action = defaultdict(int,{i:1})
                add(action,col.items(),-1)
                add(action,h.items(),-plane.get(i,0))
                bal = defaultdict(int)
                for j,b in clean(action).items():
                    p,q = grid.edges[j]
                    bal[vertex(p,L)] += b
                    bal[vertex(q,L)] -= b
                    primal += z[i]*w[j]*b*tau[j]/tau[i]
                assert not clean(bal)
            for j,row in enumerate(rows):
                dual += w[j]*tau[j]*sum(z[i]*v/tau[i] for i,v in row.items())
            dual += sum(w[j]*tau[j]*v for j,v in h.items())*sum(
                    z[i]*v/tau[i] for i,v in plane.items())
            assert primal+dual==sum(x*y for x,y in zip(z,w))
    print('L missing ordinary trials peak_row',L,
          (3*L*L-4*L+2)*L-m,m,trials,peak)


if __name__=='__main__':
    for L,k in ((2,6),(4,8),(8,2)):
        test(L,123+L,k)
