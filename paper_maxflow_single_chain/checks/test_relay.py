from random import Random
from fractions import Fraction as F
from relay import Relay


def missed(cover):
    r = Relay(1,1,[1,2])
    x = (1,0)
    r.add(x)
    for i in range(8):
        u = (0,i)
        r.add(u)
        r.join(u,x,1)
        r.feed(u,F(3,4))
        r.cut(u,x,cover)
        r.retire(u)
    return r.sent[x]


def changes(rng):
    r = Relay(256,2,[1,2,3,4,5,6,7])
    width = 8
    for i in range(len(r.loss)):
        for j in range(width):
            v = (i,j)
            r.add(v)
            if i:
                for k in (0,1):
                    r.join((i-1,(j+k)%width),v,F(1,2))
    frontier = {u:[(0,0)] for u in r.arcs}
    ideal = dict.fromkeys(r.arcs,0)
    windows = alerts = 0
    for t in range(1300):
        if rng.randrange(2):
            i = rng.randrange(len(r.loss)-1)
            a,b = [(i,k) for k in rng.sample(range(width),2)]
            x,y = [rng.choice(list(r.arcs[u])) for u in (a,b)]
            if y not in r.arcs[a] and x not in r.arcs[b]:
                r.cut(a,x)
                r.cut(b,y)
                r.join(a,y,F(1,2))
                r.join(b,x,F(1,2))
        source = (0,rng.randrange(width))
        step = rng.randrange(1,450)
        flow = r.exact({source:step})
        r.feed(source,step)
        r.audit()
        for u in r.arcs:
            ideal[u] += flow[u]
            diff = ideal[u]-r.sent[u]
            min_diff,seen = frontier[u][0]
            # Check all starting positions by the running minimum of ideal - sent.
            assert diff-min_diff <= r.loss[u[0]]*r.theta
            windows += seen+1
            frontier[u][0] = (min(diff,min_diff),seen+1)
        alerts += len(r.alerts)
        r.alerts.clear()
    print('time intervals, wires removed, pushes, alerts',windows,r.removed,r.pushed,alerts)
    assert alerts and r.removed


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    assert missed(False)==0 and missed(True)==8
    print('ideal 6, received without and with retirement credit',missed(False),missed(True))
    changes(Random(98))
