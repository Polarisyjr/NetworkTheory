"""Single-threshold reduction. The reference oracle rescans with Dijkstra."""
from walk_trees import shortest
from walk_labels import Lazy
from walk_pack import power
from deficit import div


def threshold(n,arcs,s,t,ratio=2,audit=False):
    # This oracle returns simple paths, hence the multiplier r is exactly one.
    assert ratio>=1 and s!=t
    bits = (2*ratio*sum(c for a,b,c in arcs)).bit_length()
    net = Lazy(arcs,0,n.bit_length()+1,audit,bits=bits)
    calls = 0
    while True:
        calls += 1
        d,prev = shortest(n,arcs,s,net.prices)
        if d[t] is None or d[t]*ratio>=net.H:
            break
        nodes = []
        v = t
        while v!=s:
            v,i = prev[v]
            nodes.append(i)
        g = net.join('sum',nodes[::-1])
        while not net.push(g,d[t]):
            pass
    assert calls<=1+len(arcs)*(bits+2)
    y = net.replay()[:len(arcs)]
    z = power(bits+2)
    assert all(0<=v<=c*z for (_,_,c),v in zip(arcs,y))
    assert div(n,arcs,y)==[net.value*((i==s)-(i==t)) for i in range(n)]
    if audit:
        potential = sum(c*p for (_,_,c),p in zip(arcs,net.prices))
        assert potential<=sum(c for _,_,c in arcs)+4*net.H*net.value
    return y,net.value,z,calls
