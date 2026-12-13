"""Independent checks of edit histories, delayed delivery and terminal cuts."""
from random import Random
from walk_pack import Circuit
from walk_labels import Lazy,Layered,exact,fraction,shortest
from walk_forest import Forest
from test_walk_pack import cut,check_flow


def edits():
    rng = Random(9091)
    n = 96
    arcs = [(i,j,1) for i in range(n) for j in range(n) if i!=j]
    idx = {(a,b):i for i,(a,b,_) in enumerate(arcs)}
    net = Circuit(arcs)
    forest = Forest(net,n)
    p = [None]*n
    saved = []

    def expand(g):
        if g is None:
            return []
        if not net.child[g]:
            return [g]
        a,b = net.child[g]
        return expand(a)+expand(b)

    def path(x):
        nodes = [x]
        while p[x]!=None:
            x = p[x]
            nodes.append(x)
        return nodes

    for i in range(1,n):
        p[i] = i-1
        forest.move(i,i-1,idx[i,i-1])
    for _ in range(3000):
        x,v = rng.randrange(n),rng.randrange(n)
        nodes = path(x)
        g = forest.path(x)
        saved.append((g,[idx[i,j] for i,j in zip(nodes,nodes[1:])]))
        y = rng.randrange(n)
        if v in path(y) or rng.randrange(7)==0:
            y = None
        p[v] = y
        forest.move(v,y,idx.get((v,y)))
    for g,w in saved:
        assert expand(g)==w
    print("immutable histories",len(saved),"max depth",max(net.depth))


def lag():
    # Many small requests share a large-capacity prefix. At least one leaf
    # price must actually lag a true price; zero-lag tests are insufficient.
    k = 12001
    # Build a two-edge prefix so the shared notification can be delayed.
    net = Lazy([(0,1,k),(1,2,k)]+[(2,3,1)]*k,1,2)
    prefix = net.gate('sum',0,1)
    for i in range(k):
        g = net.gate('sum',prefix,i+2)
        net.push(g,3)
        net.push(g,3)
    y = net.replay()
    real = net.inspect(y)
    assert net.seen[0]<y[0] and net.prices[0]<real[0] and y[0]==net.den*k
    print("lagged prefix",y[0],net.seen[0],real[0],net.prices[0])


def random_small():
    rng = Random(913)
    count = 0
    for n in range(3,8):
        for h in (1,2,4):
            arcs = [(a,b,rng.randrange(1,10)) for a in range(n) for b in range(n)
                    if a!=b and rng.random()<.34]
            arcs += [(0,1,2),(1,n-1,4)]
            opt = cut(n,arcs)
            y,f,z,_ = fraction(n,arcs,0,n-1,h,True)
            check_flow(n,arcs,y,f,z)
            assert 64*f>=z*opt
            assert exact(n,arcs,0,n-1,h)[0]==opt
            count += 1
    print("fraction and integer vs exhaustive cuts",count)


def state_check():
    # Compare to freshly computed shortest paths under the exact rounded toll.
    rng = Random(155)
    cases = 0
    for h in (1,3,7,16):
        n = 10
        arcs = [(i,i+1,1) for i in range(n-1)]
        arcs += [(i,j,1) for i in range(n) for j in range(n) if i!=j and rng.randrange(5)==0]
        net = Lazy(arcs,h,32)
        d,_ = shortest(n,arcs,0,net.prices)
        a = d[-1]
        graph = Layered(net,d,0,n-1,h)
        for _ in range(100):
            prices = [max(0,((net.prices[e]-2*(d[v]-d[u]))*h+a-1)//a)
                      for e,(u,v,_) in enumerate(arcs)]
            # Arcs entering the source or exiting the sink are absent.
            keep = [i for i,(u,v,_) in enumerate(arcs) if v!=0 and u!=n-1]
            dist,_ = shortest(n,[arcs[i] for i in keep],n-1,[prices[i] for i in keep],True)
            for x in range(n*(h+1)):
                assert graph.live[x] == (dist[x%n]!=None and x//n+dist[x%n]<=h)
            e = rng.randrange(len(arcs))
            net.prices[e] *= 2
            graph.update([e])
            cases += 1
    print("layer snapshots",cases)


def grid(h,seed):
    n = h**3
    rng = Random(seed)
    arcs = [(i,i+d,1) for d in (1,h,h*h) for i in range(n)
            if (i//d)%h<h-1 and (not seed or rng.randrange(4))]
    arcs += [(n,i,1) for i in range(h*h)]+[(i,n+1,1) for i in range(n-h*h,n)]
    v,x,_,records = exact(n+2,arcs,n,n+1)
    if not seed:
        assert v==h*h
    print("grid side,seed,flow,batches,phases,slow",h,seed,v,len(records),
          sum(r[0] for r in records),sum(r[1] for r in records))


def cascade(k,h):
    width = h+5
    high = 512*k*(k*width).bit_length()
    end = width*(k-1)
    bus = end+1
    start = bus+k
    t = start+k*(h+2)
    arcs = [(i,i+1,high) for i in range(end)]
    gates = []
    for i in range(k):
        a = start+i*(h+2)
        z = a+h+1
        gates.append(len(arcs))
        arcs.append((width*i,a,1))
        arcs.extend((v,v+1,high) for v in range(a,z))
        arcs.append((z,t,high))
        if i>0:
            arcs.extend((bus+i,v,high) for v in range(a,z+1))
        if i+1<k:
            arcs.append((z,bus+i+1,high))
            if i:
                arcs.append((bus+i,bus+i+1,high))
    y,f,z,info = fraction(t+1,arcs,0,t,h)
    check_flow(t+1,arcs,y,f,z)
    assert info[0]>=k and 64*f>=z*k and all(y[g] for g in gates)
    print("cascade k,h,arcs,phases,slow",k,h,len(arcs),*info[:2])


if __name__=='__main__':
    edits()
    state_check()
    random_small()
    lag()
    for k in (4,16,128):
        arcs = [(i,i+1,1) for i in range(3) for _ in range(k)]
        y,f,z,stats = fraction(4,arcs,0,3)
        check_flow(4,arcs,y,f,z)
        assert 64*f>=z*k
        print("bundle width,phases,slow",k,*stats[:2])
    for side in (3,4,6):
        for seed in (0,3):
            grid(side,seed)
    for k in (4,8,16):
        cascade(k,2)
