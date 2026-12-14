"""Dense Schur substitutions for small-instance tests of simultaneous trees."""
import numpy as np
from curve_cross_transfer import grid, norm
from curve_price_paths import distances
from curve_terminal_particles import pinv, sqrt_psd


def solve(l, groups, d, strict=True, rng=None):
    # Exact trace graph, in place of the fast constant-factor approximation.
    n = len(l)
    lab = np.full(n, -1)
    radii = np.zeros(n)
    for k, group in enumerate(groups):
        assert np.all(lab[group] < 0) and len(group)>1
        lab[group] = k
        radii[group] = np.max(d[np.ix_(group, group)])
    active = np.flatnonzero(lab >= 0)
    if strict:
        cross = lab[active,None] != lab[active]
        assert np.all((d[np.ix_(active,active)] >= 8*radii[active,None]) | ~cross)
    tree = np.zeros_like(l)
    parent = np.arange(n)
    white = sqrt_psd(pinv(l))
    h = 0
    stretch = 1.
    leak = budget = 0.
    while len(active):
        a = active
        outside = np.setdiff1d(np.arange(n),a)
        b = l[np.ix_(outside,a)]
        s = l[np.ix_(a,a)].copy()
        if len(outside):
            s -= b.T@np.linalg.solve(l[np.ix_(outside,outside)],b)
        c = np.maximum(-s,0)
        c[c<1.e-12] = 0.
        np.fill_diagonal(c,0)
        q = len(a)
        rr = radii[a]
        tr = (c*d[np.ix_(a,a)]**2).sum()
        assert abs(tr-2*(q-1))<1.e-5
        inside = lab[a,None]==lab[a]
        ext = (c*~inside).sum(axis=1)*rr**2
        leak = max(leak,float(ext.sum()/q))
        if strict:
            assert ext.sum() <= 2*(q-1)/64 + 1.e-7
        # Use actual average support; it may be large in the dense tests.
        degree = (c>0).sum(axis=1)
        k = max(1,degree.mean())
        admissible = (c*inside).sum(axis=1) >= .5*np.diag(s)-1.e-8
        good = admissible & (degree <= 4*k)
        if strict:
            assert good.sum() >= q/2
        if not good.any():
            return None
        ids = np.flatnonzero(good)
        dest = (c*inside).argmax(axis=1)[ids]
        if rng is not None:
            expected = np.zeros_like(tree)
            for a0,src in enumerate(ids):
                candidates = np.flatnonzero(inside[src] & (c[src] >= s[src,src]/(16*k)))
                prob = c[src,candidates]
                assert prob.sum() >= s[src,src]/4-1.e-8
                prob = prob/prob.sum()
                dest[a0] = rng.choice(candidates,p=prob)
                edges = (np.eye(n)[a[src]]-np.eye(n)[a[candidates]]).T
                expected += (edges*(prob/d[a[src],a[candidates]]**2))@edges.T
            assert norm(white@expected@white) <= 8+1.e-6
        assert np.all(rr[ids]**2*c[ids,dest] >= 1/(16*k)-1.e-7)
        # Derandomize the two-color choice by conditional expectation.
        choice = np.full(q,.5)
        def score():
            return (choice[ids]*(1-choice[dest])).sum()
        for idx in range(q):
            choice[idx] = 0
            v0 = score()
            choice[idx] = 1
            if score() < v0:
                choice[idx] = 0
        picked = (choice[ids]==1) & (choice[dest]==0)
        src, dst = a[ids[picked]],a[dest[picked]]
        assert len(src) >= len(ids)/4 and not set(src) & set(dst)
        prev = tree.copy()
        for i,j in zip(src,dst):
            parent[i] = j
            near = np.min(d[i,a[a!=i]])
            stretch = max(stretch, d[i,j]/near)
            assert d[i,j] <= np.sqrt(16*k)*near+1.e-6
            edge = (np.eye(n)[i]-np.eye(n)[j])/d[i,j]
            tree += np.outer(edge,edge)
        bound = (8 if rng is None else 16)*k
        assert norm(white@(tree-prev)@white) <= bound+1.e-6
        budget += bound
        a = np.setdiff1d(a,src)
        active = a[np.bincount(lab[a])[lab[a]]>=2]
        h += 1
    depth = []
    for group in groups:
        roots = set()
        for i in group:
            steps = 0
            while i != parent[i]:
                i = parent[i]
                steps += 1
                assert steps<=h
            roots.add(i)
            depth.append(steps)
        assert len(roots)==1
    assert sum(parent!=np.arange(n)) == sum(len(g)-1 for g in groups)
    ratio = norm(white@tree@white)
    assert ratio <= budget+1.e-6
    return h,max(depth),ratio,budget,leak,stretch


def trial(name,f,groups):
    l = f@f.T
    d = distances(sqrt_psd(pinv(l)))
    h,dep,ratio,bound,leak,stretch = solve(l,groups,d)
    rng = np.random.default_rng(7459)
    ratios = [solve(l,groups,d,rng=rng)[2] for _ in range(12)]
    print(f"{name:16} groups={len(groups)} rounds={h:2} depth={dep:2} "
          f"spectral={ratio:8.4f} budget={bound:8.2f} max_cross={leak:.5f} nearest_ratio={stretch:.4f} sample_max={max(ratios):.4f}")


def pair_test(k):
    # Two stars with k leaves each and a common unit bridge.
    n = 2*k+2
    eye = np.eye(n)
    f = np.column_stack([eye[0]-eye[1]]+
                        [eye[i%2]-eye[i] for i in range(2,n)])
    l = f@f.T
    d = distances(sqrt_psd(pinv(l)))
    pairs = [np.array([i,i+1]) for i in range(2,n,2)]
    assert solve(l,pairs,d,False) is None
    h = sum(np.outer(eye[i]-eye[j],eye[i]-eye[j])/d[i,j]**2 for i,j in pairs)
    white = sqrt_psd(pinv(l))
    val = norm(white@h@white)
    assert abs(val-(k+2)/3)<1.e-6
    assert abs(norm(white@l@white)-1.)<1.e-8
    print(f"forced_pairs     k={k:3} spectral={val:9.5f} merged_tree=1.00000")


def block_chain(k):
    # k triangles; a chain of articulation points and k private outer points.
    n = 2*k+1
    eye = np.eye(n)
    lap = np.zeros((n,n))
    weight = []
    for i in range(k):
        a,b,c = i,i+1,k+1+i
        w = 2.**((i%7)-3)
        for u,v in [(a,b),(b,c),(a,c)]:
            lap += w*np.outer(eye[u]-eye[v],eye[u]-eye[v])
        weight.append(2./(3*w))
    white = sqrt_psd(pinv(lap))
    d = distances(white)
    shortcut = np.zeros_like(lap)
    costs = {}
    for j in range(k.bit_length()):
        size = 2**j
        for a in range(0,k-size+1,size):
            b = a+size
            r = sum(weight[a:b])
            assert abs(d[a,b]**2-r)<1.e-7
            costs[a,b] = np.sqrt(r)
            shortcut += np.outer(eye[a]-eye[b],eye[a]-eye[b])/r
    ratio = norm(white@shortcut@white)
    assert ratio <= k.bit_length()+1.e-6
    longest = 0
    stretch = 1.
    for i in range(n):
        for j in range(i+1,n):
            # The two private endpoints, if present, use single triangle edges.
            u,v = sorted([i,j],key=lambda t:t if t<=k else t-k-.5)
            left = u if u<=k else u-k
            right = v if v<=k else v-k-1
            lengths = []
            if u>k:
                lengths.append(np.sqrt(weight[left-1]))
            if v>k:
                lengths.append(np.sqrt(weight[right]))
            while left < right:
                size = 1
                while left%(2*size)==0 and left+2*size<=right:
                    size *= 2
                lengths.append(costs[left,left+size])
                left += size
            assert abs(np.dot(lengths,lengths)-d[u,v]**2)<1.e-7
            longest = max(longest,len(lengths))
            stretch = max(stretch,sum(lengths)/d[u,v])
    assert stretch <= np.sqrt(longest)+1.e-7
    print(f"triangle_chain   k={k:3} hops={longest:2} stretch={stretch:.4f} added_spectral={ratio:.5f}")


if __name__ == '__main__':
    pts,edges,f = grid(4)
    n = len(pts)
    trial("unit_grid", f,[np.arange(n)])
    halves = [np.flatnonzero([u[0]//2==k for u in pts]) for k in (0,1)]
    weak = np.array([u[0]==1 and v[0]==2 for u,v in edges])
    trial("weak_face",f*np.where(weak,1./128,1.),halves)
    keep = np.array([not cut or u[1:]==(0,0) for cut,(u,v) in zip(weak,edges)])
    trial("single_bridge",f[:,keep],[np.arange(n)])
    path = np.diff(np.eye(48),axis=1)
    path[:,[7,23]] /= 128
    path[:,24:] *= 8
    trial("variable_radii",path,[np.arange(8),np.arange(8,24),np.arange(24,48)])
    for count in [4,16,64]:
        pair_test(count)
    block_chain(37)
