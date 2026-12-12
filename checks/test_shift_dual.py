from random import Random
from shift_dual import exhaustive
from test_tight_tree import slow,prepare,extract


def test(rng):
    moves = 0
    for i in range(28):
        n = rng.randrange(2,5)
        c = [(x,y,rng.randint(1,12)) for x in range(n) for y in range(n) if x!=y]
        d = [rng.randint(-10,10) for _ in range(n-1)]
        d.append(-sum(d))
        ref = slow(d,c) if any(d) else [0]*n
        z,k = exhaustive(d,c)
        assert sum(x*(v-u) for x,v,u in zip(d,ref,z))==0
        moves += k
    print('exact transshipment values, dual steps',28,moves)
    a = [(0,1,3)]
    b,d,c = prepare(2,a,0,1,rng)
    y,k = exhaustive(d,c)
    out = extract(2,a,0,1,b,d,c,y)
    assert out==(3,[3],{0})
    print('one arc, steps, exact max flow',k,out[0])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    test(Random(102))
