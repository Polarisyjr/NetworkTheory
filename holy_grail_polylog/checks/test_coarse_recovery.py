"""Slow exact dual for constructing controlled coarse inputs only."""
from collections import Counter
from random import Random
from coarse_recovery import attempt
from test_tight_tree import slow


def coarse(d,c,L):
    z = slow(d,c)
    # Shrink toward zero with loss at most L/4 in the dual objective.
    Q = 4*max(L,sum(x*y for x,y in zip(d,z)))
    return [x*(Q-L) for x in z],Q


def run():
    stats = Counter()
    rng = Random(288)

    def child(n,a):
        stats['children'] += 1
        stats['child_arcs'] += len(a)
        for _ in range(32):
            answer = attempt(n,a,rng,coarse,child)
            if answer is not None:
                return answer
        raise AssertionError('child retries exhausted')

    for n in range(2,9):
        for _ in range(60):
            a = [(rng.randrange(n),rng.randrange(n),rng.randrange(8))
                 for _ in range(rng.randrange(n,4*n))]
            ans = attempt(n,a,rng,coarse,child)
            if ans is None:
                stats['retry'] += 1
                ans = child(n,a)
            opt = min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                      for i in range(1,1<<(n-1),2))
            assert ans[0]==opt
            stats['checked'] += 1

    class Tie:
        def __init__(self,k):
            self.left = 2*k

        def randint(self,lo,hi):
            self.left -= 1
            return lo if self.left>=0 else rng.randint(lo,hi)

    # Force a small cyclic kernel with three freely interchangeable routes.
    # The other component increases the parent size without increasing rank.
    for k in (3,4,5):
        a = [(0,1,4)]*k+[(1,4,1)]+[(2,3,1)]*(130*k)
        before = stats['children']
        ans = attempt(5,a,Tie(k),coarse,child)
        assert ans and ans[0]==1 and sum(ans[1][:k])==1 and ans[1][k]==1
        assert stats['children']>before
        stats['forced'] += 1
        # With no size padding the same tied paths must be rejected.
        assert attempt(5,a[:k+1],Tie(k),coarse,child) is None
        stats['guard'] += 1
    print('coarse recovery',sorted(stats.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
