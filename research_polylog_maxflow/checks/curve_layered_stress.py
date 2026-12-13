"""Optional explicit six-layer instance with distinct endpoint variables."""
from random import Random
from curve_layered import degrees,solve
from test_curve_prefix_pack import verify

if __name__=='__main__':
    n = 100000
    row = degrees(n)
    assert len(row)==6
    rng = Random(20261213)
    pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*sum(row))]
    C,P,stats = solve(n,pairs,row)
    assert verify(pairs,C,len(row))=={i for path in P for i in path}
    print('labels degrees mean_count visits unique selected covered simple')
    print(n,row,*stats,len(C))
