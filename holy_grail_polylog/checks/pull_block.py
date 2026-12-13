"""A blocking flow in reverse, asking for incoming arcs only as needed."""
from collections import defaultdict
from blocking import Node


def pull(s,t,limit,next_arc):
    """next_arc(v) returns a fresh (edge ID, tail, capacity) or None."""
    assert s!=t and limit>0
    nodes = {}
    def get(v):
        if v not in nodes:
            nodes[v] = Node(v)
        return nodes[v]

    selected = {}
    children = defaultdict(set)
    dead = set()
    capacity,rem = {},{}
    value = 0

    def detach(v):
        i,b = selected.pop(v.i)
        children[b].remove(v.i)
        rem[i] = v.cut()

    def push(v,bound):
        v.access()
        q = min(bound,v.minimum)
        assert q>0
        v.sub(q)
        while v.minimum==0:
            z = v
            while True:
                z.push()
                if z.l and z.l.minimum==0:
                    z = z.l
                elif z.val==0:
                    break
                else:
                    z = z.r
            detach(z)
            v.access()
        return q

    while value<limit and t not in dead:
        v = get(t).root()
        a = v.i
        if a==s:
            value += push(get(t),limit-value)
            continue
        while True:
            arc = next_arc(a)
            if arc is None:
                dead.add(a)
                for b in list(children[a]):
                    detach(get(b))
                break
            i,b,c = arc
            assert c>0 and i not in capacity
            capacity[i] = rem[i] = c
            if b in dead:
                continue
            if get(b).root() is v:
                rem[i] -= push(get(b),c)
                # A cycle can cut links on the path from t. Recompute its root.
                if not rem[i]:
                    break
            # A positive remainder after a cycle push means the cycle broke.
            assert get(b).root() is not v
            selected[a] = i,b
            children[b].add(a)
            v.link(get(b),rem[i])
            break
    for a in list(selected):
        detach(get(a))
    return value,{i:c-rem[i] for i,c in capacity.items()},dead
