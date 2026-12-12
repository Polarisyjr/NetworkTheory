from groups import Groups,GroupTrace
from hot import project
from quotient import Boxes
from local import adaptive
from test_local import samples,Random,Potential,spanning,leaves


def separated(k):
    # k independent residual pairs. A light bridge into each pair gives a
    # connected original graph but imposes no coupling between groups.
    n = 2*k
    a = [(2*i,2*i+1,20) for i in range(k)]+[(2*i+1,2*i+2,1) for i in range(k-1)]
    C = leaves(n,a,None)
    start = [1]*len(a)
    old = [1]+[2]*(n-2)+[1]
    h = start[:]
    b = [1,-1]*k
    log = GroupTrace()
    G = Groups(C,h,old,b,8,log,None)
    for e in range(k):
        G.change(e,19)
        h[e] = 20
    for j in range(n):
        G.mark(j)
    B = Boxes(C,a,h,1<<30,8)
    assert G.next(B,spanning,None) is None
    G.audit(h)
    assert log.peak==2 and log.max_seeds==n and log.square_cost==4*k
    for s in range(1,k):
        e = k+s-1
        # Briefly join two checked components, then split them.
        for delta in [5,-5]:
            G.change(e,delta)
            B.refresh(e,h[e],h[e]+delta)
            h[e] += delta
            for j,_ in C.inc[e]:
                G.mark(j)
            assert G.next(B,spanning,None) is None
            G.audit(h)
    assert log.peak==4 and log.released==8*(k-1)
    print('seeds, initial square cost, total after merging and splitting',n,4*k,log.square_cost)


def changing():
    rng = Random(77)
    moves = joint = 0
    for _ in range(100):
        n,a = samples(rng)
        P = Potential(n,a,0,n-1,256,4)
        P.p = [rng.randint(-12,12)*P.T//512 for _ in range(n)]
        w = GroupTrace()
        assert project(P,spanning(n,a,P.current()),w,audit=True,groups=True)
        moves += w.steps
        joint += w.joint_moves
    assert joint
    print('100 input potentials, moves and joint moves',moves,joint)
    assert adaptive(2,[(0,1,128)],0,1,64,quotient='groups',depth=4,check_quality=True)[0]=='weak'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    separated(128)
    changing()
