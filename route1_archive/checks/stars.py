"""M61. Parallel internal divergence corrections on a fixed grid."""
from deficit import div


def star_step(n, arcs, s, t, x, weights, grid, *, threshold=6):
    """Use internal vertices with |div| >= incident capacity / threshold.

    Numerators use denominator grid, including the returned potential.
    A negative divergence at a vertex raises all of its outgoing budgets.
    """
    r = [-z for z in div(n,arcs,x)]
    mass, degree = [0]*n, [0]*n
    for (a,b,u),w in zip(arcs,weights):
        if a != b:
            mass[a] += u
            mass[b] += u
            degree[a] += w
            degree[b] += w
    active = [v not in (s,t) and z != 0 and threshold*abs(z) >= grid*mass[v]
              for v,z in enumerate(r)]
    for (a,b,_),w in zip(arcs,weights):
        if a != b and active[a] and active[b]:
            degree[a] += w
            degree[b] += w
    p = [-(1 if z > 0 else -1)*(3*abs(z)//(2*d)) if use else 0
         for z,d,use in zip(r,degree,active)]
    charge = sum(d*v*v for d,v in zip(degree,p))
    gain = -2*sum(z*v for z,v in zip(r,p))
    out = []
    for (a,b,u),w,z in zip(arcs,weights,x):
        delta = p[b]-p[a]
        out.append(min(grid*u,max(0,z+w*delta)))
        gain -= w*delta**2
    assert 3*gain >= charge
    return out, gain, p
