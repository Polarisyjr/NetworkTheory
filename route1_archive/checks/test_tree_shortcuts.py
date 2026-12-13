"""Counterexample N. Compare the fixed forest TV with that of the input."""
from itertools import permutations
from rooted import Rooted


def unweighted(H):
    edges = [(0,1,H),(0,2,1),(1,2,1)]
    pay = []
    for order in permutations(edges):
        f = Rooted(3,[(x,y) for x,y,_ in order[:2]],edges)
        x = [0,0,1]
        pay.append(sum(2*u*abs(x[i]-x[f.par[i]]) for i,u in f.cap.items()))
    assert sum(pay)>=8*(H+1)
    return sum(pay)


def maximum(r):
    n = 4*r
    tree = [(i,i+1) for i in range(n-1)]
    g = [(u,v,2) for u,v in tree]+[(i,i+2*r,1) for i in range(2*r)]
    f = Rooted(n,tree,g)
    x = [v%2 for v in range(n)]
    original = sum(w*abs(x[u]-x[v]) for u,v,w in g)
    values = [2*w*abs(x[i]-x[f.par[i]]) for i,w in f.cap.items()]
    # Deleting the r biggest terms minimizes surviving TV.
    remain = sum(sorted(values)[:-r])
    assert original==2*(n-1) and remain>=2*(r+1)*(r+2)
    return remain,original


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print('triangle, sum over 6 orders',unweighted(1024))
    print('min forest TV after r deletions, graph TV',*(maximum(2**i) for i in range(8)))
