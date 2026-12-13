"""Read an early cut from a genuine M102 run with zero cost jitter."""
from random import Random
from deficit import mass
from read_cut import side
from shift_dual import exhaustive, bounds
from tight_tree import prepare


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(173)
    arcs = [(0,1,4),(1,2,2)]
    b,d,c = prepare(3,arcs,0,2,rng,False)
    m = len(c)
    R = 8*(1<<(m-1).bit_length())
    A = 1+R*(len(d)-1)*mass(d)
    old = 1+8*m*(len(d)-1)*mass(d)
    E = [(u,v,A*(w//old)) for u,v,w in c]
    # The diagnostic stops when lambda * raw_gap >= 512*b*m.
    p,Q,steps,first,last = exhaustive(d,E,raw_gap=4*R)
    assert (Q<<last)*R>=128*bounds(d,E)*m*Q
    S = side(p[:3],0,2,2*R*Q)
    assert S=={0,1}
    value = sum(w for u,v,w in arcs if u in S and v not in S)
    assert value==2
    print('zero jitter, exponents, steps, side, capacity',first,last,steps,sorted(S),value)
