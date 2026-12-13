"""A full directed grid with both cheap and expensive axial edges."""
from collections import Counter
from itertools import product
from curve_boxes import Grid,vertex


def check(L):
    g = Grid(L,65,missing_edges=False)
    edges = {tuple(sorted(pair)) for pair in g.edges[:-1]}
    used = set()
    excess = Counter()
    inside = 0
    def put(p,q,mass):
        key = tuple(sorted((p,q)))
        assert key in edges and key not in used
        used.add(key)
        excess[vertex(p,L)] += mass
        excess[vertex(q,L)] -= mass
    for y,z in product(range(L),repeat=2):
        if y<L//2:
            for x in range(L):
                put((x,y,z),(x+1,y,z),2)
        else:
            put((1,y,z),(0,y,z),0)
            if not z%2:
                for x in range(1,L-2,2):
                    cycle = [(x,y,z),(x+1,y,z),(x+1,y,z+1),(x,y,z+1)]
                    for p,q in zip(cycle,cycle[1:]+cycle[:1]):
                        put(p,q,1)
                        inside += p[0]!=q[0]
    assert not any(p[0]==0 for p,q in edges-used)
    assert inside==L*L*(L-2)//4
    assert excess.pop((0,0,0))==L*L and excess.pop((L,0,0))==-L*L
    assert not any(excess.values())
    assert 2*(len(edges)+1)<=48*inside
    print('L arcs flow=cut interior_half_axial',L,len(edges),L*L//2,inside)


if __name__=='__main__':
    for size in (4,8,16):
        check(size)
