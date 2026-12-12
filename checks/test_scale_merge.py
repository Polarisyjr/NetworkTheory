"""Capacity phases, port trimming, bidirectional borders and distance windows."""
from collections import Counter
from random import Random
from blocking import block
from port_repair import subtransport
from scale_merge import solve
from test_cut_obstruction import regular
from test_cut_factors import cuts
from deficit import div


def shared(k,short=False,hubs=False):
    # First half contains k private routes with distinct lengths.
    # All paths across the common corridor compete for its unit capacity.
    left = []
    source = 0
    cur = 1
    for i in range(k):
        amount = 2*k+i if short else i+2
        left.append(list(range(cur,cur+amount)))
        cur += amount
    if hubs:
        join,leave = cur,cur+1
        cur += 2
    h = cur
    c = list(range(cur,cur+k))
    cur += k
    b = list(range(2*h-1-k,2*h-1))
    end = 2*h-1
    trunk_size = 3*k if short else b[0]-cur
    trunk = list(range(cur,cur+trunk_size))
    assert trunk and trunk[-1]<b[0]
    edges = []
    def path(arr):
        edges.extend((u,v,1) for u,v in zip(arr,arr[1:]))
    # Use all right vertices. Replicate the penultimate trunk layer.
    path(trunk[:-1])
    for v in range(trunk[-1],b[0]):
        path([trunk[-2],v])
        path([v,b[0]])
    for i,row in enumerate(left):
        if hubs:
            path([source,row[0],join])
            path([join]+row[1:]+[leave,b[i],end])
        else:
            path([source]+row+[b[i],end])
        path([row[0],c[i],trunk[0]])
        if i:
            path([trunk[-1],b[i]])
    if hubs:
        order = [0]+[row[0] for row in left]+[join]
        order += [v for row in left for v in row[1:]]+[leave]+list(range(h,end+1))
        ids = {u:i for i,u in enumerate(order)}
        edges = [(ids[u],ids[v],z) for u,v,z in edges]
    assert all(u<v for u,v,w in edges)
    return end+1,edges


def demo(k,short,bands,mutual=False,hubs=False):
    n,g = shared(k,short,hubs)
    log = []
    info = Counter()
    F,x,S = solve(n,g,probe=2,bands=bands,mutual=mutual,stats=info,trace=lambda *r:log.append(r))
    assert F==k
    depth,_,_,bit,start,inc,gap,first,parts,value = log[-1]
    assert depth==bit==start==0 and gap==k and inc==k and value==k
    assert len(first)==2
    if mutual and short and not hubs:
        assert info['lengths']==k-2 and info['max_piece']==1
        return k,len(g),info['lengths'],info['kernel']
    assert sum(len(z) for _,_,z in parts)==k-2
    if bands and not short:
        assert len(parts)==k-2 and info['max_piece']==1
    else:
        assert len(parts)==1 and info['max_piece']==k-2
    return k,len(g),info['max_piece'],info['kernel']


def fan(k):
    # A unit DAG with k internally disjoint paths and no degree-two vertices.
    a,p,q,b = [list(range(1+i*k,1+(i+1)*k)) for i in range(4)]
    free = 4*k+1
    edges = [(0,v,1) for v in a]
    def connect(left,right):
        edges.extend((u,v,1) for u in left for v in right)
    connect(a,p)
    for i in range(k):
        length = 2*k+i
        prev = [p[i]]
        for j in range(1,length):
            width = 1 if j in (1,length-1) else 2
            layer = list(range(free,free+width))
            free += width
            connect(prev,layer)
            prev = layer
        connect(prev,[q[i]])
    connect(q,b)
    connect(b,[free])
    deg = Counter(v for u,w,_ in edges for v in (u,w))
    assert len(deg)==free+1 and min(deg.values())>=3
    return free+1,edges,p,q


def disorder(k,rng,tries=6):
    n,g,p,q = fan(k)
    works,peaks = [],[]
    for _ in range(tries):
        order = rng.sample(range(1,n-1),n-2)
        rng.shuffle(g)
        assert block(n,g,0,n-1,k+1)[0]==k
        L = set(order[:n//2-1])
        good = set(p)-L and L.intersection(q)
        info,log = Counter(),[]
        assert solve(n,g,order=order,stats=info,trace=lambda *r:log.append(r))[0]==k
        if good:
            depth,_,_,bit,start,inc,gap,first,parts,value = log[-1]
            assert depth==bit==start==0 and inc==gap==value==k
            assert len(log)==3 and len(first)==8 and len(parts)==1
            size,arcs,phases = parts[0]
            assert len(phases)==k-8 and all(f==1 for d,f in phases)
            assert arcs>=sum(2*k+i for i in range(8,k))
            assert info['kernel']==(size+arcs)*(k-8)
            works.append(info['kernel'])
            peaks.append(info['max_piece'])
    return k,len(g),len(works),max(peaks),min(works)


def trimming(rng,stats):
    for _ in range(300):
        n = rng.randrange(2,15)
        edges = [(rng.randrange(n),rng.randrange(n),rng.randrange(6))
                 for i in range(5*n)]
        x = [c for u,v,c in edges]
        b = div(n,edges,x)
        extra = [rng.randrange(3) for v in b]
        supply = [max(0,z)+e for z,e in zip(b,extra)]
        demand = [max(0,-z)+e for z,e in zip(b,extra)]
        take = [rng.randint(0,w) for w in supply]
        give = [rng.randint(0,w) for w in demand]
        y,a,c = subtransport(n,edges,x,supply,demand,take,give)
        assert all(0<=z<=f for z,f in zip(y,x))
        assert all(0<=z<=f for z,f in zip(a,take))
        assert all(0<=z<=f for z,f in zip(c,give))
        assert sum(a)==sum(c)>=sum(take)+sum(give)-sum(supply)
        stats['trim']+=1


def random_graphs(rng,stats):
    for n in range(2,10):
        for iteration in range(90):
            edges = [(rng.randrange(n),rng.randrange(n),rng.getrandbits(4))
                     for i in range(rng.randrange(5*n))]
            s,t = rng.sample(range(n),2)
            order = rng.sample([i for i in range(n) if i not in (s,t)],n-2)
            info = Counter()
            F,x,S = solve(n,edges,s,t,order=order,probe=iteration%3,stats=info)
            assert F==cuts(n,edges,s,t)
            stats['cuts']+=1
            for key in ('seeded','predicted','merges'):
                stats[key]+=info[key]

    # The only useful route crosses the partition left-right-left-right.
    edges = [(0,1,7),(1,3,7),(3,2,7),(2,4,7),(4,5,7)]
    log = []
    assert solve(6,edges,probe=0,trace=lambda *row:log.append(row))[0]==7
    assert log[-1][6]==7 and log[-1][8]
    # High terminal support, but unequal arc ordering and large integer weights.
    g = [(i,i+1,(1<<125)+i) for i in range(35)]
    assert solve(36,g,probe=1)[0]==1<<125


def levels():
    info = []
    for q in (9,13,16):
        n,a,girth = regular(q)
        g = [(u,v,(1<<14)-c) for u,v,c in a]
        stats = Counter()
        ans = solve(n,g,stats=stats)
        assert stats['nodes']==1 and stats['max']<=8
        info.append((len(a),ans[0],stats['max']))
    return info


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(309)
    stats = Counter()
    trimming(rng,stats)
    random_graphs(rng,stats)
    print('scale merge',sorted(stats.items()))
    print('regular arcs, value, peak phases',levels())
    for short,bands in ((False,False),(False,True),(True,True)):
        print('short, bands, routes, arcs, peak, work',short,bands,
              [demo(k,short,bands) for k in (8,16,32)])
    print('mutual routes, arcs, lengths in one phase, work',
          [demo(k,True,True,True) for k in (8,16,32)])
    print('hubs routes, arcs, peak, work',
          [demo(k,True,True,True,True) for k in (8,16,32)])
    print('fan routes, arcs, good splits, peak, min work',
          [disorder(k,rng) for k in (12,16,24,32)])
