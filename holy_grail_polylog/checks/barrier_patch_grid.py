"""Compare a whole-grid row estimate with interface charges from slicing.
Floating electrical projection, exact mixed-square counting.
"""
from itertools import product
import numpy as np


def grid(L,holes):
    vertices = list(product(range(L),repeat=3))
    rng = np.random.default_rng(472+L)
    edges = []
    for v in vertices:
        for d in range(3):
            if v[d]+1==L:
                continue
            u = list(v)
            u[d] += 1
            # Keep a spanning tree formed by decreasing the first nonzero axis.
            if holes and any(v[:d]) and rng.random()<.15:
                continue
            edges.append((v,tuple(u)))
    return vertices,edges


def response(vertices,edges):
    labels = {v:i for i,v in enumerate(vertices)}
    n = len(labels)
    a,b = np.array([(labels[u],labels[v]) for u,v in edges]).T
    m = len(edges)
    B = np.zeros((n,m))
    B[a,np.arange(m)] = 1
    B[b,np.arange(m)] = -1
    # Normalize the constant mode explicitly. It does not affect edge drops.
    D = 16+16/9
    K = B@B.T+(D*n**-8)*np.eye(n)+1/n
    X = np.linalg.solve(K,B)
    assert np.max(abs(K@X-B))<1e-10
    rowmax = 0.
    for start in range(0,m,128):
        I = np.arange(start,min(m,start+128))
        T = 2*(X[a[I]]-X[b[I]])
        T[np.arange(len(I)),I] -= 1
        rowmax = max(rowmax,np.sum(abs(T),axis=1).max())
    return rowmax


def slices(vertices,edges,side):
    # Each patch contains the spokes from its tail vertices to the star.
    # One spoke for every vertex also covers vertices without outgoing arcs.
    colour = lambda v:tuple(x//side for x in v)
    parts = {}
    for v in vertices:
        parts.setdefault(colour(v),set()).add(v)
    types = {}
    for a,b in edges:
        types[a,b] = colour(a)
        parts[colour(a)].add(b)
    rank = sum(map(len,parts.values()))-len(vertices)
    mixed = disjoint = 0
    used = set()
    for v in vertices:
        for i,j in ((0,1),(0,2),(1,2)):
            a,b,c = list(v),list(v),list(v)
            a[i] += 1
            b[j] += 1
            c[i] += 1
            c[j] += 1
            a,b,c = tuple(a),tuple(b),tuple(c)
            square = [(v,a),(v,b),(a,c),(b,c)]
            if any(e not in types for e in square):
                continue
            if len({types[e] for e in square})>1:
                mixed += 1
                if not used.intersection(square):
                    used.update(square)
                    disjoint += 1
    assert rank>=disjoint/28
    return rank,mixed,disjoint


if __name__=='__main__':
    print('side holes vertices arcs max_row_sum slice_width rank mixed_squares edge_disjoint')
    for L in (3,4,6,8,10,12):
        for holes in (False,True):
            v,e = grid(L,holes)
            value = response(v,e)
            for side in (2,3):
                print(L,int(holes),len(v),len(e),round(value,6),side,*slices(v,e,side),flush=True)
