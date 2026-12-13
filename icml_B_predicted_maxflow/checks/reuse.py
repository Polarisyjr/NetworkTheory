"""M55 reuse original budgets over all residual scales, with a cut certificate."""
from collections import deque

from deficit import div, round_deficit
from layers import fit


def lift(arcs, flow, templates, scale):
    """Do not truncate. Only the signed difference of the two copies matters."""
    expanded = []
    for (a,b,u), x in zip(arcs,flow):
        expanded.extend(((a,b,(u-x)*scale), (b,a,x*scale)))
    budgets = []
    for template in templates:
        h = []
        for z,x in zip(template,flow):
            h.extend((scale*max(0,z-x), scale*max(0,x-z)))
        budgets.append(h)
    return expanded, budgets


def short_finish(n, arcs, s, t, x, value):
    """At most three unit paths plus a final cut check; None means retry."""
    for attempt in range(4):
        adj = [[] for _ in range(n)]
        for i, ((a,b,u),f) in enumerate(zip(arcs,x)):
            if f < u:
                adj[a].append((b,i,1))
            if f:
                adj[b].append((a,i,-1))
        pred = {s: None}
        todo = deque([s])
        while todo:
            a = todo.popleft()
            for b,i,sign in adj[a]:
                if b not in pred:
                    pred[b] = (a,i,sign)
                    todo.append(b)
        if t not in pred:
            side = set(pred)
            if not (value == sum(u for a,b,u in arcs if a in side and b not in side)
                    and all(isinstance(z,int) and 0 <= z <= u for (_,_,u),z in zip(arcs,x))
                    and div(n,arcs,x) == [value*((v == s)-(v == t)) for v in range(n)]):
                raise ArithmeticError('Flow/cut verification failed')
            return value,x,side
        if attempt < 3:
            v = t
            while v != s:
                v,i,sign = pred[v]
                x[i] += sign
            value += 1
    return None


def exact(n, arcs, s, t, templates=None, *, trace=None):
    """Return certified maximum flow. Unknown exception count is doubled.
    By default use the single vector of capacities and its segment to zero.
    """
    assert s != t and 0 <= s < n and 0 <= t < n
    assert all(isinstance(u,int) and u >= 0 for a,b,u in arcs)
    cap = [u for _,_,u in arcs]
    if templates is None:
        templates = [cap]
    assert len(templates) and all(len(h)==len(arcs) for h in templates)
    assert all(isinstance(z,int) and 0 <= z <= u for h in templates for z,u in zip(h,cap))
    templates = [[0]*len(arcs), *templates]
    upper = min(sum(u for a,b,u in arcs if a == s), sum(u for a,b,u in arcs if b == t))
    Q = 1 << (16*(n+2*len(arcs))-1).bit_length()
    budget = 0
    while True:
        value, x = 0, [0]*len(arcs)
        B = 1 << max(0,upper.bit_length()-1)
        if trace is not None:
            trace.append(dict(budget=budget))
        failed = False
        while B >= 4:
            for _ in range(8):
                if upper-value < B:
                    break
                expanded, budgets = lift(arcs,x,templates,Q)
                status, answer = fit(n,expanded,s,t,Q*B//2,budgets,budget,trace=trace)
                if status != 'flow':
                    break
                y = answer.flow
                value += B//4
                nums = [Q*f + y[2*i]-y[2*i+1] for i,f in enumerate(x)]
                demand = [value*((v == s)-(v == t)) for v in range(n)]
                assert div(n,arcs,nums) == [Q*z for z in demand]
                x = round_deficit(n,arcs,nums,Q,demand)
            else:
                # If budget suffices, gap on entry was strictly less than 2B.
                failed = True
                break
            B //= 2
        if not failed:
            checked = short_finish(n,arcs,s,t,x,value)
            if checked is not None:
                return checked
        if budget >= n:
            raise ArithmeticError('Unexpected failure after full-distance fallback')
        budget = min(n, max(1,2*budget))
