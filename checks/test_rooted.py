from rooted import Rooted
from random import Random


def test(rng):
    sides = marks = peak = 0
    for t in range(120):
        n = rng.randint(5,70)
        edges = [(i,rng.randrange(i) if t%3 else i-1) for i in range(1,n)]
        a = edges+[tuple(rng.sample(range(n),2)) for _ in range(n)]
        F = Rooted(n,edges,[(x,y,rng.randint(1,40)) for x,y in a])
        while True:
            z = [rng.randint(-100,100) for _ in range(n)]
            sides += F.audit(z)
            if len(F.roots)==n:
                break
            x = rng.choice(sorted(set(range(n))-F.roots))
            y = rng.randrange(n)
            F.mark(x)
            F.mark(y)
            marks += 2
            if rng.randrange(2):
                F.G[len(F.initial)+marks] = x,y,rng.randint(1,500)
            elif F.G:
                e = rng.choice(sorted(F.G))
                u,v,w = F.G.pop(e)
                F.mark(u)
                F.mark(v)
                marks += 2
        peak = max(peak,max(map(len,F.old)))
    print('120 tree histories, root requests, sides, peak owners',marks,sides,peak)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    test(Random(103))
