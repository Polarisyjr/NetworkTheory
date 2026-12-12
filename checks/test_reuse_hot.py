"""M78. Compare two-tier timer delivery with direct updates on the same boxes."""
from random import Random
from cut_sweep import leaves,spanning
from harmonic import Potential
from hot import project,Trace
from local import adaptive
from quotient import Boxes
from replay_tree import Reusable
from reuse_hot import Epochs,solve
from test_local import samples


def timers(rng,reps):
    resets = direct = wakes = 0
    for _ in range(reps):
        n,a = samples(rng)
        h = [rng.randint(1,500) for _ in a]
        C = spanning(n,a,h)
        T = 1<<19
        B = Boxes(C,a,h,T,3)
        ref = Boxes(C,a,h,T,3)
        p = [0]*(len(C.parent)-1)
        for _ in range(4):
            hot = set(rng.sample(range(n),rng.randint(1,n)))
            Q = Reusable(B,hot,p,3,spanning,None)
            for _ in range(60):
                amount = rng.randrange(1,50000)
                if rng.randrange(5):
                    j = rng.choice([i for i,z in enumerate(Q.width) if z])
                    due,rearm = Q.apply(j,amount)
                    keys = [key for key,(idx,_) in Q.owner.items()
                            if any(k==j for k,_ in Q.tree.inc[idx])]
                else:
                    keys = list(B.boundary({rng.randrange(n):1}))
                    due,rearm = Q.direct(keys,amount)
                    direct += 1
                assert ref.advance(keys,amount)==due
                for e in due:
                    v = rng.randrange(1,500)
                    Q.replace(e,h[e],v,rearm)
                    ref.refresh(e,h[e],v)
                    h[e] = v
                for key in rearm:
                    Q.arm(key)
            Q.close(p)
            assert B.clocks==ref.clocks and B.mass==ref.mass and B.sq==ref.sq
            resets += 1
            wakes += Q.wakeups
    print('retirements, direct moves, second-tier alarms',resets,direct,wakes)


def examples():
    a = [(0,1,512),(1,2,512),(2,3,512),(3,4,512),(3,1,81),(3,4,82),
         (3,0,188),(4,2,357),(0,2,363),(3,4,146),(4,2,333)]
    def trial(algo,stats):
        P = Potential(5,a,0,4,256,4)
        P.p = [z*P.T//512 for z in [-12,1,6,9,12]]
        h = algo(P,spanning(5,a,P.current()),stats,audit=True)
        assert h is not None
        return h,P.p
    base,work = Trace(),Epochs()
    assert trial(project,base)==trial(solve,work)
    assert work.square_cost<base.square_cost
    print('same final potential, square charges before and after',base.square_cost,work.square_cost)
    a = [(0,1,512),(1,2,512),(2,3,512),(3,4,512),(4,5,512),
         (3,0,25),(4,2,315),(1,0,102),(2,5,333),(4,3,328)]
    P = Potential(6,a,0,5,256,4)
    P.p = [z*P.T//512 for z in [-62,29,41,14,56,-1]]
    work = Epochs()
    assert solve(P,leaves(6,a,None),work,audit=True)
    assert work.builds==2 and work.joint_moves==5
    print('changing support, builds, joint moves',work.builds,work.joint_moves)
    g = [(0,1,1024),(1,2,1024)]+[(1,0,256)]*32+[(2,0,1024)]*16
    assert adaptive(3,g,0,2,512,quotient='reuse',builder=leaves)[0]=='weak'


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    timers(Random(78),80)
    examples()
