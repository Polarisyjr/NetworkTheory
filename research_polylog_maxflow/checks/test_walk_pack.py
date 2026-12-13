"""Exact arithmetic. Flow/cut and circuit tests for the inventory argument."""
from itertools import product
from random import Random
from deficit import div, round_deficit
from walk_pack import Circuit, Batch, bounded_walks


def cut(n, arcs):
    return min(sum(c for a,b,c in arcs if side[a] and not side[b])
               for middle in product(range(2),repeat=n-2) for side in [(1,*middle,0)])


def check_flow(n, arcs, flow, value, den=1):
    assert all(0 <= x <= den*c for x,(_,_,c) in zip(flow,arcs))
    assert div(n,arcs,flow) == [value]+[0]*(n-2)+[-value]


def exact(n, arcs):
    x = [0]*len(arcs)
    val = rounds = 0
    while True:
        residual, ids = [], []
        for i,(a,b,c) in enumerate(arcs):
            if x[i]<c:
                residual.append((a,b,c-x[i]))
                ids.append((i,1))
            if x[i]:
                residual.append((b,a,x[i]))
                ids.append((i,-1))
        net,r = bounded_walks(residual,0,n-1,n-1)
        if r is None:
            assert val == cut(n,arcs)
            return val,rounds
        pack = Batch(net,r,True)
        flow,f,den = pack.run()
        check_flow(n,residual,flow,f,den)
        assert 32*f >= den*cut(n,residual)>0
        target = (f+den-1)//den
        demand = [target]+[0]*(n-2)+[-target]
        # Deficit < 1 because the fractional flow is already conservative.
        z = round_deficit(n,residual,flow,den,demand)
        check_flow(n,residual,z,target)
        for v,(i,sgn) in zip(z,ids):
            x[i] += v*sgn
        val += target
        check_flow(n,arcs,x,val)
        rounds += 1


def shared():
    # An exponential family. Each step makes a binary choice, with some gates
    # reused in different branches. Price increases can reach multiple parents.
    h = 12
    arcs = [(i,i+1,w) for i in range(h) for w in (3,5)]
    c = Circuit(arcs)
    groups = [c.gate('min',2*i,2*i+1) for i in range(h)]
    r = c.join('sum',groups)
    extra = c.join('sum',[*groups[:4],8,*groups[5:]])
    out = c.gate('min',r,extra)
    b = Batch(c,out,True)
    flow,f,den = b.run()
    check_flow(h+1,arcs,flow,f,den)
    assert 32*f>=8*den
    print('parallel choices',2**h,'gates',len(c.kind),'calls',b.calls,'ratio per mille',1000*f//(8*den))


def revisit():
    # Two slots of one gate use a common real arc. The second child can
    # change price while the first is recursively buying more inventory.
    c = Circuit([(0,1,5),(1,0,5),(1,2,3)])
    out = c.join('sum',[0,1,0,2])
    b = Batch(c,out,True)
    flow,f,den = b.run()
    assert flow == [2*f,f,f] and 5*den<=64*f and b.conflicts>0
    print('repeated edge, sibling repricings',b.conflicts,'calls',b.calls)
    # Self-composition compresses many copies of the same closed walk.
    c = Circuit([(0,1,2),(1,0,2),(0,2,9)])
    loop = c.gate('sum',0,1)
    for _ in range(6):
        loop = c.gate('sum',loop,loop)
    b = Batch(c,c.gate('sum',loop,2),True)
    flow,f,den = b.run()
    assert flow == [64*f,64*f,f] and 32*64*f>=2*den
    print('nested repetition',64,'calls',b.calls)


if __name__ == '__main__':
    shared()
    revisit()
    rng = Random(22447)
    graphs = [(4,[(0,1,2),(0,2,1),(1,2,1),(2,3,2),(1,3,1)]),
              (3,[(0,1,17),(2,1,5)]),
              (4,[(0,1,2**22),(1,3,2**21),(0,2,1),(2,3,2)])]
    for n in (3,4,5):
        for _ in range(4):
            arcs = [(a,b,rng.randrange(1,11)) for a in range(n)
                    for b in range(n) if a!=b and rng.random()<.29]
            arcs += [(0,1,3),(1,n-1,4)]
            graphs.append((n,arcs))
    answers = [exact(n,arcs) for n,arcs in graphs]
    print('exact against all cuts',len(answers),'total batches',sum(r for _,r in answers),
          'max batches',max(r for _,r in answers))
