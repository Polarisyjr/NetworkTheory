"""A unit-grid family. The long directed path is forced by the two-unit target."""
from fractions import Fraction as Q

from deficit import div
from flow_order import bfs
from flow_order_share import share
from flow_order_cost import price_step, dual2


def bridge(depth):
    assert depth>=1
    s,t = (-4,0,0),(4,2,0)
    l,u,v,r = (-2,0,0),(0,0,0),(0,2,0),(2,2,0)
    a,b = (2,0,0),(-2,2,0)
    labels = {s:0,t:1}
    arcs,paths = [],{}
    def path(name,*nodes):
        seq = [labels.setdefault(nodes[0],len(labels))]
        for start,end in zip(nodes,nodes[1:]):
            assert sum(x!=y for x,y in zip(start,end))==1
            delta = tuple(int(y>x)-int(x>y) for x,y in zip(start,end))
            w = start
            while w!=end:
                w = tuple(x+y for x,y in zip(w,delta))
                seq.append(labels.setdefault(w,len(labels)))
        assert len(set(seq))==len(seq)
        paths[name] = seq
        arcs.extend((i,j,1) for i,j in zip(seq,seq[1:]))
    for name,left,right in [('sl',s,l),('lu',l,u),('uv',u,v),('vr',v,r),
                            ('rt',r,t),('au',a,u),('vb',v,b),('bl',b,l),('ra',r,a)]:
        path(name,left,right)
    path('sa',s,(-4,0,-3),(2,0,-3),a)
    path('bt',b,(-2,2,-3),(4,2,-3),t)
    path('ab',a,(2,0,depth),(-2,0,depth),(-2,2,depth),b)
    assert len(arcs)==48+2*depth
    assert len(labels)==len(arcs)-4
    return len(labels),arcs,paths


def interpolate(paths,depth):
    # Potentials s=1, t=-1. Ordinary short links have length two.
    H = depth+3
    a = Q(-14,3)/ (68+Q(44,6)+Q(88,H))
    l = (4-3*a)/11
    u = (l+a)/4
    p = dict(s=1,t=-1,l=l,r=-l,u=u,v=-u,a=a,b=-a)
    out = {}
    for name,seq in paths.items():
        left,right = map(p.get,name)
        for j,i in enumerate(seq):
            val = Q(left*(len(seq)-1-j)+right*j,len(seq)-1)
            assert out.setdefault(i,val)==val
    return [out[i] for i in range(len(out))]


def units(paths,arcs,names):
    table = {(a,b):i for i,(a,b,_) in enumerate(arcs)}
    f = [0]*len(arcs)
    for name in names:
        seq = paths[name]
        for a,b in zip(seq,seq[1:]):
            f[table[a,b]] += 1
    assert max(f)==1
    return f


def shortest(n,e):
    # No internal vertex names are used to select the probe.
    adj = [[] for _ in range(n)]
    for i,(a,v,_) in enumerate(e):
        adj[a].append((v,i))
    prev = {0:None}
    todo = [0]
    for a in todo:
        for v,i in adj[a]:
            if v not in prev:
                prev[v] = a,i
                todo.append(v)
    z = [0]*len(e)
    a = 1
    while a:
        a,i = prev[a]
        z[i] = 1
    return z


def check(depth):
    n,e,paths = bridge(depth)
    demand = [2,-2]+[0]*(n-2)
    short = 'sl lu uv vr rt'.split()
    real = units(paths,e,short+['sa','ab','bt'])
    x = shortest(n,e)
    assert x==units(paths,e,short)
    fake = units(paths,e,short+['sa','bt'])
    assert div(n,e,real)==demand and sum(real)==34+2*(depth+3)
    for seq in [short,['sa','ab','bt'],['sa','au','uv','vb','bt'],
                ['sa','ab','bl','lu','uv','vr','rt'],
                ['sl','lu','uv','vr','ra','ab','bt']]:
        walk = [0]
        for name in seq:
            assert paths[name][0]==walk[-1]
            walk.extend(paths[name][1:])
        assert walk[-1]==1 and len(set(walk))==len(walk)
    p = interpolate(paths,depth)
    load = div(n,e,[p[i]-p[j] for i,j,c in e])
    assert not any(load[2:]) and load[0]>0
    zero = [0]*len(e)
    scores = []
    den = 1<<8
    for i,lev in enumerate([bfs(n,e,demand,zero),bfs(n,e,demand,zero,True),
                            [-t for t in p],bfs(n,e,demand,x)]):
        a,b = paths['ab'][0],paths['ab'][-1]
        if i<3:
            assert lev[b]<lev[a]
            bylevel = {}
            for t,d,u in zip(lev,demand,div(n,e,fake)):
                bylevel[t] = bylevel.get(t,0)+u-d
            z = 0
            for t in sorted(bylevel):
                z += bylevel[t]
                assert z>=0
        else:
            assert all(lev[j]==lev[a]+k for k,j in enumerate(paths['ab']))
        arcs = [(v,w,den) for v,w,_ in e]
        d = [t*den for t in demand]
        cut,q,y,lb = price_step(n,arcs,d,zero,[0]*n,lev)
        assert cut is None
        v,_ = dual2(arcs,d,zero,q)
        assert 0<=2*lb<=v
        assert v<=sum(real)*den**2
        if i<3:
            assert v<=sum(fake)*den**2
        else:
            h = 2*(depth+3)
            diff = [0]*(n+1)
            for r,t,_ in e:
                if lev[r]<lev[t]:
                    diff[lev[r]] += 1
                    diff[lev[t]] -= 1
            count = 0
            for j,k in enumerate(diff):
                count += k
                if 17<=j<12+h:
                    assert count==2
            assert 6*v >= (h-5)*den**2-len(e)
        scores.append(round(v/(sum(real)*den**2),6))
    for skip in (True,False):
        cut,q,score = share(n,e,demand,zero,[0]*n,lev,skip=skip)
        v,_ = dual2(e,demand,zero,q)
        assert cut is None and h-5<=score<=v<=sum(real)
        if skip:
            assert score==h+Q(39,2) and v==score+2
        scores.append(round(float(v/sum(real)),6))
    print('depth m twice_G ratios(fwd rev electric probe probe_skip probe_share)',depth,
          len(e),sum(real),*scores)


if __name__=='__main__':
    for k in [8,32,128,512,2048]:
        check(k)
