"""Dense checks for simultaneous energy and transport coordinates."""
import numpy as np
from curve_cross_transfer import grid, norm
from curve_reverse_landmarks import trace_data
from curve_terminal_particles import pinv


def data(lap, dist2, active):
    a, rest, h, s, probs, _ = trace_data(lap, active)
    lev = np.zeros(len(lap))
    lev[a] = (-s*dist2[np.ix_(a, a)]).sum(axis=1)
    assert abs(lev.sum()-2*(len(a)-1)) < 1.e-6
    return a, rest, h, s, probs, lev


def growth(lap, dist2, rng):
    largest = 0.
    order = rng.permutation(len(lap))
    for start in range(0, len(lap)-1, 7):
        old = set(order[:start+1])
        l0 = data(lap, dist2, old)[-1]
        prev = l0
        for u in order[start+1:start+8]:
            old.add(u)
            a, _, _, s, _, lev = data(lap, dist2, old)
            j = list(a).index(u)
            keep = a != u
            p = -s[j, keep]/s[j, j]
            err = prev[a[keep]]-lev[a[keep]]-p*(lev[u]-2)
            assert np.max(abs(err)) < 1.e-6
            largest = max(largest, float(np.max(abs(err))))
            prev = lev
        idx = order[:start+1]
        assert np.maximum(prev[idx]-l0[idx], 0).sum() <= len(old)-len(idx)+1.e-6
    return largest


def build(lap, dist2, rng, inject=False, threshold=1.65):
    # Deliberately small diagnostic thresholds. Retry the proposed group if
    # the diagnostic repairs would undo all progress.
    chain = [set(range(len(lap)))]
    nr, nl = 0, 0
    while len(chain[-1]) > 1:
        a, _, _, s, _, lev = data(lap, dist2, chain[-1])
        root = np.sqrt(np.diag(s))
        mat = np.eye(len(a))-s/root[:, None]/root
        for attempt in range(500):
            flag = rng.random(len(a)) < .38
            gone = set(a[flag & (mat@flag < .48) & (lev[a] < 6.)])
            if not gone:
                continue
            layers = chain+[chain[-1]-gone]
            batches = [set() for _ in chain]+[layers[-1]]
            before = None
            counts = [0, 0]
            while True:
                rev, high = set(), set()
                snapshots = []
                for j, (active, src) in enumerate(zip(layers, batches)):
                    ids, rest, _, _, prob, curr = data(lap, dist2, active)
                    snapshots.append(curr)
                    if src and len(active)>1:
                        vals = prob[:, np.isin(ids, sorted(src))].sum(axis=1)
                        rev.update(rest[vals > threshold])
                    if before is not None and j+1 < len(layers):
                        for v in active-layers[j+1]:
                            if curr[v]-before[j][v] > .18:
                                high.add(v)
                # In the path stress test, put the endpoint back once.
                if inject and nr == 0 and before is None and 0 not in chain[-1]:
                    rev.add(0)
                add = (rev | high)-layers[-1]
                if not add:
                    break
                counts[0] += len(rev-layers[-1])
                counts[1] += len(high-layers[-1])
                before = snapshots
                batches = [add-x for x in layers]
                layers = [x | add for x in layers]
            if len(layers[-1]) < len(chain[-1]):
                chain = layers
                nr += counts[0]
                nl += counts[1]
                break
        else:
            raise AssertionError("no shrinking trial")
    return chain, nr, nl


def basis(lap, dist2, rng):
    chain, nr, nl = build(lap, dist2, rng)
    blocks, costs = [], []
    load, peak = 1., 1.
    for active, nxt in zip(chain, chain[1:]):
        assert active >= nxt
        if active == nxt:
            continue
        a, rest, h, s, probs, lev = data(lap, dist2, active)
        u = np.flatnonzero(np.isin(a, sorted(active-nxt)))
        load = max(load, probs.sum(axis=1).max(initial=0))
        peak = max(peak, max(lev[a[u]]))
        root = np.sqrt(np.diag(s)[u])
        assert np.linalg.norm(np.eye(len(u))-s[np.ix_(u,u)]/root/root[:,None], 1) < .500001
        scale = rng.uniform(.99,1.01,len(u))/root
        w = h[:,u]*scale
        demand = np.zeros_like(w)
        demand[a] = s[:,u]*scale
        assert norm(lap@w-demand) < 1.e-6
        cost = (abs(demand)*np.sqrt(dist2[:,a[u]])).sum(axis=0)
        assert np.all(cost <= 1.01*np.sqrt(lev[a[u]])+1.e-7)
        costs.extend(cost)
        blocks.append(w)
    w = np.column_stack(blocks)
    mat = w.T@lap@w
    assert np.linalg.norm(np.eye(len(mat))-mat,1) < .550001
    eig, vec = np.linalg.eigh(mat)
    g = (vec/np.sqrt(eig))@vec.T
    z = w@g
    assert norm(z.T@lap@z-np.eye(len(mat))) < 1.e-6
    assert norm(lap@z@z.T@lap-lap) < 1.e-6
    upper = max(np.array(costs)@abs(g))
    i, j = np.triu_indices(len(lap),1)
    pair = (z[i]-z[j])/np.sqrt(dist2[i,j])[:,None]
    assert max(abs((pair*pair).sum(axis=1)-1)) < 1.e-6
    lower = abs(pair).sum(axis=1).max()
    # Check absolute coefficient to all-pair errors for a simultaneous perturbation.
    noise = rng.uniform(-1., 1., len(mat))
    assert abs(pair@noise).max() <= lower+1.e-7
    return z, lower, upper, nr, nl, load, peak


def trial(label, f, rng):
    lap = f@f.T
    inv = pinv(lap)
    dist2 = np.diag(inv)[:,None]+np.diag(inv)-2*inv
    np.fill_diagonal(dist2,0)
    err = growth(lap, dist2, rng)
    z, a, b, nr, nl, load, peak = basis(lap, dist2, rng)
    y, c, d, kr, kl, _, _ = basis(lap, dist2, rng)
    cross = y.T@lap@z
    assert norm(cross.T@cross-np.eye(len(cross))) < 1.e-6
    assert np.linalg.norm(cross,1) <= b*c+1.e-7
    assert np.linalg.norm(cross,np.inf) <= a*d+1.e-7
    print(f"{label:16} n={len(lap):2} id_err={err:.1e} repairs={nr+kr}/{nl+kl} "
          f"load={load:.3f} lambda={peak:.3f} pair={a:.3f} plan={b:.3f} "
          f"change_1={np.linalg.norm(cross,1):.3f}")


if __name__ == "__main__":
    rng = np.random.default_rng(87111)
    points, edges, grid_f = grid(4)
    trial("unit_grid", grid_f, rng)
    keep = [i for i,(u,v) in enumerate(edges)
            if not (u[0]==1 and v[0]==2 and u[1:] != (0,0))]
    trial("one_bridge", grid_f[:,keep], rng)
    trial("weighted_bridge", grid_f[:,keep]*2.**rng.uniform(-3,3,len(keep)), rng)
    star = (np.eye(26)[1:]-np.eye(26)[0]).T
    lap = star@star.T
    dist2 = 2*np.ones_like(lap)-2*np.eye(len(lap))
    dist2[0,1:] = dist2[1:,0] = 1
    dl = data(lap,dist2,set(range(26)))[-1]-data(lap,dist2,set(range(25)))[-1]
    assert abs(np.maximum(dl[:25],0).sum()-1) < 1.e-7
    print("leaf insertion positive increment = 1")
    trial("star", star, rng)
    path = np.diff(np.eye(40),axis=1)
    trial("path", path, rng)
    dl = abs(np.subtract.outer(np.arange(40), np.arange(40)))
    for seed in range(64):
        _, nr, nl = build(path@path.T, dl, np.random.default_rng(seed), True)
        if nl:
            print(f"path forced return seed={seed} repairs={nr}/{nl}")
            break
    assert nl > 0
    k = 6
    eye = np.eye(1+k+k*k)
    branches = []
    for i in range(k):
        for j in range(k):
            v = eye[1+k+i*k+j]
            branches.extend([(eye[i+1]-v)/np.sqrt(k), v-eye[0]])
    trial("private_branches", np.array(branches).T, rng)
