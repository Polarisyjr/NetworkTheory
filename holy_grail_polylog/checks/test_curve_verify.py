"""Fixed-seed matrix-free acceptance and four distinct failure modes."""
from curve_grid import cube
from curve_skew import tree_columns
from curve_verify import apply,verify


def run(seed):
    n,edges = cube(3,seed,True)
    parent = list(range(n))
    T = set()
    def root(i):
        while i!=parent[i]:
            i = parent[i]
        return i
    for e,(u,v,w) in enumerate(edges):
        x,y = root(u),root(v)
        if x!=y:
            T.add(e)
            parent[x] = y
    cols = tree_columns(n,edges,T)
    table = [(int(i in T),x,x) for i,x in enumerate(cols)]
    # V V^T = I - skew^2. L is a deterministic upper bound.
    m = len(edges)
    L = 2*max(apply(table,[1]*m,absolute=True))
    def test(records,bound=L):
        return verify(n,edges,records,bound,1,D0=4,seed=seed,reps=4)
    drop = table[:-1]
    k = next(i for i in sorted(T) if len(cols[i])>1)
    bad = list(table)
    bad[k] = (1,{k:1},cols[k])
    skew = list(table)
    skew[k] = (1,cols[k],{k:1})
    outcomes = [test(table),test(bad),test(table,2),test(skew),test(drop)]
    assert outcomes==['pass','linear','mass','skew','coverage'],outcomes
    print('seed edges L checks',seed,m,L,*outcomes)


if __name__=='__main__':
    run(126)
    run(130)
