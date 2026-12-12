"""M56: projections on disjoint residual-cut constraints for M49.

No fitted template is required. A cap on rounds can return 'open', which
carries no infeasibility implication.
"""
from dataclasses import dataclass, replace
from fractions import Fraction as Rat

from reference import solve
from reuse import lift
from stars import star_step
from smooth import smooth_step, violating_cut


@dataclass
class Row:
    level: int
    entries: list   # (edge id, direction), direction +1 or -1
    rhs: int        # sum of oriented box coordinates must be at least rhs
    width: int      # sum of upper bounds on active arcs

    def total(self, x, u, grid=1):
        return sum(x[i] if s == 1 else u[i]*grid-x[i] for i,s in self.entries)


def active_rows(arcs, t, result, target):
    """Delete directions with no residual capacity. Each edge appears once at most."""
    p = result.label
    rows = [Row(j, [], target-result.value, 0) for j in range(p[t])]
    for i, ((a,b,u),f) in enumerate(zip(arcs,result.flow)):
        z = p[b]-p[a]
        if z > 1:
            assert f == u
        if z < -1:
            assert f == 0
        if abs(z) == 1 and ((z > 0 and f < u) or (z < 0 and f)):
            r = rows[min(p[a],p[b])]
            r.entries.append((i,z))
            r.width += u
            r.rhs += f if z > 0 else u-f
    return rows


def waterfill(row, x, u, grid, weights, *, witness=None):
    """One update: project toward the row, with a multiplier rounded down.

    x is a vector of integer numerators in the box at denominator grid.
    The multiplier is found by sorting the coordinates' saturation times.
    """
    demand = row.rhs*grid - row.total(x,u,grid)
    if demand <= 0:
        return 0
    assert row.rhs <= row.width
    # (capacity until saturation, squared-norm weight, id, orientation)
    items = [(u[i]*grid-x[i] if sign>0 else x[i], weights[i], i, sign)
             for i,sign in row.entries]
    items.sort(key=lambda it: Rat(it[0],it[1]))
    left = demand
    slope = sum(w for _,w,_,_ in items)
    total_weight = slope
    for room,w,_,_ in items:
        if left*w <= room*slope:
            break
        left -= room
        slope -= w
    assert slope > 0
    step = left//slope
    assert demand < 2*total_weight or step > 0
    # The rounded shift must not cross the target hyperplane.
    used = 0
    for room,w,i,sign in items:
        move = min(room,w*step)
        x[i] += sign*move
        used += move
    assert used <= demand and (demand < 2*total_weight or used*2 >= demand)
    if witness is not None:
        assert row.total(witness,u) >= row.rhs
    return step


def energy(x, g, weights, grid):
    return sum(Rat((a-grid*z)**2,grid*grid*w) for a,z,w in zip(x,g,weights) if w)


def project(n, arcs, s, t, K, budget=3, *, initial=None, max_rounds=16,
            witness=None, power=2, trace=None, mode='best', carry=True, extend=True, prefill=False,
            stars=0):
    """Static M49, rho=2. Returns ('flow', vector), ('cut', set), or ('open', h)."""
    assert 0 <= budget and K >= 8*len(arcs) and K % 2 == 0 and power in (0,1,2)
    u = [c for _,_,c in arcs]
    assert all(0 <= c <= 2*K for c in u)
    weights = [c**power if c else 0 for c in u]
    # Uniform multiplier step 1/grid. At least two steps for every strong row.
    assert mode in ('layers','smooth','best')
    L = 1 << (8*n-1).bit_length()
    grid = 1 << max(4,(16*L*sum(weights)//K+1).bit_length())
    if stars:
        assert stars > 0 and extend
        grid = max(grid, 1 << (4*max(weights,default=0)).bit_length())
    x = ([grid*c//2 for c in u] if initial is None else [grid*z for z in initial])
    assert len(x) == len(u) and all(0 <= a <= c*grid for a,c in zip(x,u))
    current, value = [0]*len(arcs), 0
    cumulative = [0]*n
    progress = 0
    for _ in range(stars):
        previous = x
        x, gain, step = star_step(n,arcs,s,t,x,weights,grid)
        if witness is not None:
            assert (energy(previous,witness,weights,grid)-energy(x,witness,weights,grid)
                    >= Rat(gain,grid*grid))
        cumulative = [a+b for a,b in zip(cumulative,step)]
        progress += gain
        if not gain:
            break
    for epoch in range(max_rounds):
        h = [a//grid for a in x]
        residual = None
        if carry and epoch:
            graph, (hint,) = lift(arcs,current,[h],1)
            delta = solve(n,graph,s,t,K,hint,budget=budget,prefill=prefill)
            residual = (graph,delta.flow,hint)
            current = [v+delta.flow[2*i]-delta.flow[2*i+1] for i,v in enumerate(current)]
            value += delta.value
            assert value <= K and all(0 <= z <= c for z,c in zip(current,u))
            res = replace(delta,flow=current,value=value,
                          status='flow' if 2*value >= K else delta.status)
        else:
            res = solve(n,arcs,s,t,K,h,budget=budget,witness=witness,prefill=prefill)
            current,value = res.flow,res.value
        info = dict(status=res.status, phases=len(res.phases), value=res.value)
        if trace is not None:
            trace.append(info)
        if res.status == 'flow':
            return 'flow',res.flow
        if res.status == 'cut':
            return 'cut',{i for i,v in enumerate(res.label) if v < n}
        rows = active_rows(arcs,t,res,2*K)
        if witness is not None:
            before = energy(x,witness,weights,grid)
        original = x.copy()
        shifts = [0]
        masses = []
        score = 0
        for r in rows:
            if r.width < r.rhs:
                # Current flow plus residual cut capacity equals original cut capacity.
                cut = {i for i,z in enumerate(res.label) if z <= r.level}
                assert sum(c for a,b,c in arcs if a in cut and b not in cut) < 2*K
                info.update(status='cut')
                return 'cut',cut
            M = r.rhs*grid-r.total(x,u,grid)
            W = sum(weights[i] for i,_ in r.entries)
            if M*8 >= 3*K*grid:
                masses.append(W)
                score += M*M//(4*W)
            multiplier = waterfill(r,x,u,grid,weights,witness=witness)
            shifts.append(shifts[-1]+multiplier)
        delta_p = [shifts[j] for j in res.label]
        if extend:
            for i, (a,b,c) in enumerate(arcs):
                move = weights[i]*(shifts[res.label[b]]-shifts[res.label[a]])
                x[i] = min(grid*c,max(0,original[i]+move))
            score = max(score,sum((y-z)**2//w for y,z,w in zip(x,original,weights) if w))
        assert 2*len(masses) >= len(rows)
        info['update'] = 'layers'
        if mode != 'layers':
            y, gain, cut, candidate_p = smooth_step(n,arcs,s,t,K,res,h,original,weights,grid,L,witness=witness,residual=residual,extend=extend)
            if cut is not None:
                info.update(status='cut')
                return 'cut', cut
            if mode == 'smooth' or gain > score:
                x = y
                info['update'] = 'smooth'
                score, delta_p = gain, candidate_p
        if extend:
            used = sum(v*(delta_p[b]-delta_p[a]) for v,(a,b,_) in zip(x,arcs))
            assert used <= 2*grid*K*delta_p[t] and delta_p[s] == 0
            cumulative = [a+b for a,b in zip(cumulative,delta_p)]
            cost = sum(c*max(0,cumulative[b]-cumulative[a]) for a,b,c in arcs)
            progress += sum((v-z)**2//w for v,z,w in zip(x,original,weights) if w)
            info.update(dual_height=cumulative[t],cut_sum=cost,certified_progress=progress)
            if cost < 2*K*cumulative[t]:
                cut = violating_cut(n,arcs,cumulative,2*K,s,t)
                info.update(status='cut')
                return 'cut',cut
        info.update(score=score,grid=grid,distance=len(rows), strong=len(masses),
                    widths=tuple(masses))
        if witness is not None:
            after = energy(x,witness,weights,grid)
            assert before-after >= Rat(score,grid*grid)
    return 'open',[a//grid for a in x]
