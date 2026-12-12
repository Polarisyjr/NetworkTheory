"""M171-173. Read a cut from original left potentials only, in integer ticks."""


def side(p, s, t, width):
    """No access to any edges, transport tree, or auxiliary labels."""
    n = len(p)
    assert n>=2 and 0<=s<n and 0<=t<n and s!=t and width>0
    used = bytearray(n)
    for z in p:
        diff = p[s]-z
        if 0 < diff <= n*width:
            used[(diff-1)//width] = 1
    level = p[s]-used.index(0)*width
    if p[t]>=level:
        return {s}
    return {i for i,z in enumerate(p) if z>=level}
