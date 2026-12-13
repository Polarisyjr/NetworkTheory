from random import Random
from treecheck import TreeCheck
from test_local import samples,spanning,Potential
from reuse_hot import solve,Epochs


def check(n,arcs,demand,J,beta,rng,reps):
    C = TreeCheck(n,arcs,demand,J,beta)
    width = [w for _,_,w in arcs]
    passes = 0
    for _ in range(reps):
        e = rng.randrange(len(arcs))
        x,y,_ = arcs[e]
        change = rng.randint(1,100)-width[e]
        oriented = rng.choice([-change,change])
        demand[x] -= oriented
        demand[y] += oriented
        width[e] += change
        C.update(e,change,oriented)
        value = demand.copy()
        ok = True
        for u in reversed(C.order):
            p = C.parent[u]
            if p==u:
                ok = ok and value[u]==0
                continue
            i = C.pos[u]
            z,w = J*value[u],beta*width[C.edge[u]]
            assert C.plus.get(i)==z-w
            assert C.minus.get(i)==-z-w
            ok = ok and abs(z)<=w
            value[p] += value[u]
        assert ok==C.passed()
        passes += int(ok)
    return passes


def examples(rng):
    passes = 0
    for _ in range(120):
        n = rng.randint(2,45)
        arcs = [(i,rng.randrange(i),100) for i in range(1,n)]
        arcs += [(rng.randrange(n),rng.randrange(n),rng.randint(1,10)) for _ in range(n)]
        passes += check(n,arcs,[0]*n,3,rng.choice([1,16,256]),rng,60)
    assert 0<passes<7200
    print('exact tree recomputations, passes',7200,passes)
    assert check(4,[(0,1,5),(2,3,7)],[1,0,-1,0],1,999,rng,40)==0
    # A path with a chord which loses nearly all its capacity.
    C = TreeCheck(3,[(0,1,10000),(1,2,10000),(0,2,20)],[0,0,0],128,1)
    C.update(2,-19,-19)
    assert C.passed()
    C.update(2,1000,1000)
    assert not C.passed()


def coupled():
    rng = Random(77)
    ok = 0
    for _ in range(70):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-12,12)*P.T//512 for _ in range(n)]
        w = Epochs()
        assert solve(P,spanning(n,a,P.current()),w,audit=True,tree_beta=4)
        ok += w.tree_pass
    assert ok
    print('70 trajectory checks, forest exits',ok)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    examples(Random(83))
    coupled()
