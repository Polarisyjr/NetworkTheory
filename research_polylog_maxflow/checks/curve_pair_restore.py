"""Bounded primal repair by M64 plus a tree, dual repair by difference constraints."""
from fractions import Fraction
from cut_sweep import spanning,sweep,Stats
from deficit import div


def repair(n,arcs,flow,width,demand_center,band):
    """All inputs here are integers, independently scaled for primal and dual."""
    family = spanning(n,arcs,width)
    m = len(width)
    # The test uses a maximum spanning forest for both its cut rows and cleanup.
    # Each internal node n+j has exactly one immediate vertex leaf.
    order = sorted(range(n),key=family.parent.__getitem__)
    index = {family.parent[v]:v for v in order}
    link = {}
    for i,(a,b,_) in enumerate(arcs):
        for v,u,sign in ((a,b,1),(b,a,-1)):
            if family.parent[family.parent[v]]==family.parent[u]:
                if v not in link or width[i]>width[link[v][0]]:
                    link[v] = i,u,sign
    quality = family.quality
    J = 32
    passes = moves = 0
    while True:
        passes += 1
        grid = 1<<(8*J*sum(width)).bit_length()
        hi = [grid*w//16 for w in width]
        need = [-grid*z for z in div(n,arcs,flow)]
        stats = Stats()
        action = sweep(family,width,[0]*m,[-z for z in hi],hi,need,grid,J,
                       Fraction(m,256),stats=stats)
        assert action is not None
        moves += stats.moves
        rem = [z-b for z,b in zip(need,div(n,arcs,action))]
        residual = sum(abs(z) for z in rem)
        for v in order:
            if v not in link:
                assert rem[v]==0 and family.parent[family.parent[v]]==2*n
                continue
            i,u,sign = link[v]
            action[i] += sign*rem[v]
            rem[u] += rem[v]
        if all(abs(z)<=grid*w//8 for z,w in zip(action,width)):
            break
        assert J<16*quality
        J *= 2
    out = [z*grid+d for z,d in zip(flow,action)]
    assert not any(div(n,arcs,out))

    # D^T pi is pi_a-pi_b. Super-source distances start at zero.
    price = [0]*n
    for _ in range(n):
        changed = False
        for (a,b,_),t,r in zip(arcs,demand_center,band):
            if price[a]>price[b]+t+r:
                price[a] = price[b]+t+r
                changed = True
            if price[b]>price[a]-t+r:
                price[b] = price[a]-t+r
                changed = True
        if not changed:
            break
    dual = [price[a]-price[b] for a,b,_ in arcs]
    assert all(abs(v-t)<=r for v,t,r in zip(dual,demand_center,band))
    return out,grid,dual,(moves,passes,int(residual!=0))


if __name__=='__main__':
    from curve_pair_grid import run
    print('side seed flow stages edits cut_moves passes tree_cleanups')
    for side in (3,4):
        seed = 123+side
        tally = [0]*3
        ans = run(side,seed,repair_stats=tally)
        print(side,seed,*ans[3:6],*tally)
