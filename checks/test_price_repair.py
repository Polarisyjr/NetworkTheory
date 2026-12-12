"""Independent comparisons against all capacities and all cuts."""
from collections import Counter
from itertools import product
from random import Random
from deficit import div,mass
from price_repair import minimum_defect,repair
from tight_tree import verify_transport


def small(n,g):
    # Only for the compressed instance.
    x = [0]*len(g)
    value = 0
    while True:
        order = [0]
        pred = {0:None}
        for v in order:
            for i,(u,w,c) in enumerate(g):
                if v==u and x[i]<c and w not in pred:
                    pred[w] = v,i,1
                    order.append(w)
                if v==w and x[i] and u not in pred:
                    pred[u] = v,i,-1
                    order.append(u)
        if n-1 not in pred:
            return value,x,set(pred)
        v = n-1
        path = []
        while v:
            v,i,z = pred[v]
            path.append((i,z))
        step = min(g[i][2]-x[i] if z>0 else x[i] for i,z in path)
        value += step
        for i,z in path:
            x[i] += z*step


def rank(n,a):
    par = list(range(n))
    def root(i):
        while par[i]!=i:
            i = par[i]
        return i
    nu = 0
    for u,v,w in a:
        if not w:
            continue
        u,v = root(u),root(v)
        if u==v:
            nu+=1
        par[u] = v
    return nu


def kernels():
    rng = Random(290)
    stats = Counter()
    for n in range(2,10):
        for _ in range(300):
            g = [(rng.randrange(n),rng.randrange(n),rng.randrange(4))
                 for i in range(rng.randrange(9))]
            d = [rng.randrange(-6,7) for _ in range(n-1)]
            d.append(-sum(d))
            def child(n,a):
                stats['calls'] += 1
                return small(n,a)
            x,k = minimum_defect(d,g,child)
            assert k<=5*rank(n,g)
            def loss(f):
                return mass([a-b for a,b in zip(d,div(n,g,f))])
            assert loss(x)==min(loss(f) for f in product(*(range(w+1) for _,_,w in g)))
            stats['checked']+=1
            stats['positive']+=loss(x)>0
            stats['cores']+=k>0
    assert stats['calls']>0
    print('minimum defect',sorted(stats.items()))


def trials():
    rng = Random(291)
    stats = Counter()
    for n in range(2,8):
        for _ in range(220):
            a = [(rng.randrange(n),rng.randrange(n),rng.randrange(3))
                 for i in range(rng.randint(1,8))]
            q = len(a)+1
            g = a+[(n-1,0,sum(w for _,_,w in a))]
            L = rng.randint(1,15)
            R = L<<rng.choice((1,3,8,256))
            c = [rng.randint(1,R) for e in g]
            c[-1] -= 2*q*R
            B = -c[-1]
            T = rng.randint(1,19)
            y = [B*T]+[rng.randint(0,B*T) for i in range(n-2)]+[0]
            x,log = repair(n,g,c,L,y,T,small)
            z = [T*w-y[u]+y[v] for (u,v,_),w in zip(g,c)]
            h = [(1 if w>=0 else -1)*(abs(w)//(T*L)) for w in z]
            opts = []
            for f in product(*(range(w+1) for _,_,w in a)):
                d = div(n,a,f)
                if d[0]<0 or any(d[1:-1]):
                    continue
                full = f+(d[0],)
                opts.append((sum(w*z for w,z in zip(c,full)),sum(w*z for w,z in zip(h,full))))
            gap = min(v[0] for v in opts)*T-sum(w*min(0,s) for (_,_,w),s in zip(g,z))
            assert sum(w*z for w,z in zip(h,x))==min(v[1] for v in opts)
            assert sum(d*l for d,l,_,_ in log)*L*T<=gap
            other,batched = repair(n,g,c,L,y,T,small,batch=True)
            assert sum(w*z for w,z in zip(h,other))==min(v[1] for v in opts)
            assert other[-1]==x[-1] and not any(div(n,g,other))
            final,trees = repair(n,g,c,L,y,T,small,batch=True,tree=True)
            assert sum(w*z for w,z in zip(h,final))==min(v[1] for v in opts)
            assert final[-1]==x[-1] and not any(div(n,g,final))
            swept,trace = repair(n,g,c,L,y,T,small,batch=True,sweep=True)
            assert sum(w*z for w,z in zip(h,swept))==min(v[1] for v in opts)
            assert swept[-1]==x[-1] and not any(div(n,g,swept))
            hard,stable = repair(n,g,c,L,y,T,small,batch=True,hard=True)
            assert sum(w*z for w,z in zip(h,hard))==min(v[1] for v in opts)
            assert hard[-1]==x[-1] and not any(div(n,g,hard))
            new,multi = repair(n,g,c,L,y,T,small,batch=True,hard='scales')
            assert sum(w*z for w,z in zip(h,new))==min(v[1] for v in opts)
            assert new[-1]==x[-1] and not any(div(n,g,new))
            pooled,active = repair(n,g,c,L,y,T,small,batch=True,hard='pooled')
            assert sum(w*z for w,z in zip(h,pooled))==min(v[1] for v in opts)
            assert pooled[-1]==x[-1] and not any(div(n,g,pooled))
            series,waves = repair(n,g,c,L,y,T,small,batch=True,hard='series')
            assert sum(w*z for w,z in zip(h,series))==min(v[1] for v in opts)
            assert series[-1]==x[-1] and not any(div(n,g,series))
            stats['series_jumps']+=len(waves)-1
            stats['series_slower']+=len(waves)>len(log)
            stats['pooled_jumps']+=len(active)-1
            stats['pooled_slower']+=len(active)>len(log)
            stats['scales_jumps']+=len(multi)-1
            stats['scales_slower']+=len(multi)>len(log)
            stats['hard_jumps']+=len(stable)-1
            stats['hard_slower']+=len(stable)>len(log)
            stats['sweep_jumps']+=len(trace)-1
            stats['sweep_slower']+=len(trace)>len(log)
            stats['tree_jumps']+=len(trees)-1
            stats['tree_slower']+=len(trees)>len(log)
            stats['batch_jumps']+=len(batched)-1
            stats['faster']+=len(batched)<len(log)
            stats['slower']+=len(batched)>len(log)
            folded = [z for f in x for z in (f,0)]
            assert verify_transport(n,a,0,n-1,folded) is not None
            assert x[-1]==min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                              for i in range(1,1<<(n-1),2))
            stats['checked']+=1
            stats['jumps']+=len(log)-1
            stats['multiple']+=len(log)>2
            stats['max'] = max(stats['max'],len(log)-1)
    print('price jumps',sorted(stats.items()))


def common(k,rng,heavy=False):
    # k units cross a shared first arc. Branch i has i positive costs.
    n = 3+k*(k-1)//2
    g = [(0,1,k)]
    q = 2+k*(k+1)//2
    L = 1<<(q-1).bit_length()
    R = L<<256
    c = [R]
    totals = []
    j = 2
    for i in range(1,k+1):
        order = [1]+list(range(j,j+i-1))+[n-1]
        j += i-1
        g.extend((u,v,1) for u,v in zip(order,order[1:]))
        if heavy and i>1:
            g[-1] = (order[-2],order[-1],k)
        prices = [L if rng is None else rng.randint(1,R) for _ in range(i)]
        c.extend(prices)
        totals.append(sum(z//L for z in prices))
    assert j==n-1 and len(g)==q-1
    g.append((n-1,0,sum(w for _,_,w in g)))
    B = (2*q-1)*R
    c.append(-B)
    y = [B]+[0]*(n-1)
    x,log = repair(n,g,c,L,y,1,small)
    assert x[0]==x[-1]==k and all(w==1 for w in x[1:-1])
    now = 0
    for d,step,_,_ in log:
        assert d==sum(w>now for w in totals)
        later = [w for w in totals if w>now]
        if later:
            assert now+step==min(later)
        now+=step
    assert len(log)-1==len(set(totals)-{0})
    other,batched = repair(n,g,c,L,y,1,small,batch=True)
    assert x==other
    if not heavy:
        assert len(batched)==2
    final,trees = repair(n,g,c,L,y,1,small,batch=True,tree=True)
    assert x==final and len(trees)==2
    swept,trace = repair(n,g,c,L,y,1,small,batch=True,sweep=True)
    assert x==swept and len(trace)==2
    hard,stable = repair(n,g,c,L,y,1,small,batch=True,hard=True)
    assert x==hard and len(stable)==2
    return q,len(log)-1,sum(d*l for d,l,_,_ in log),len(batched)-1,len(trees)-1


def merged(k,sep=0):
    g = [(0,1,2*k-1)]
    prices = [0]
    j=2
    for i in range(1,k+1):
        w = j
        j+=1
        for b in range(2):
            order = [1]+list(range(j,j+i-1))+[w]
            j+=i-1
            g.extend((u,v,1) for u,v in zip(order,order[1:]))
            prices.extend([1]*(i-1)+[1+sep*b])
        g.append((w,-1,1 if i==k else 2*k))
        prices.append(1)
    n=j+1
    g = [(u,v if v>=0 else j,a) for u,v,a in g]
    q=len(g)+1
    L=1<<(q-1).bit_length()
    R=L<<256
    R *= k+1
    c=[max(1,L*w) for w in prices]
    c[0]=R
    g.append((j,0,sum(w for _,_,w in g)))
    B=(2*q-1)*R
    c.append(-B)
    y=[B]+[0]*(n-1)
    x,log=repair(n,g,c,L,y,1,small,batch=True,tree=True)
    assert x[-1]==2*k-1
    swept,trace=repair(n,g,c,L,y,1,small,batch=True,sweep=True)
    assert swept[-1]==2*k-1
    hard,stable=repair(n,g,c,L,y,1,small,batch=True,hard=True)
    assert hard[-1]==2*k-1
    return q,len(log)-1,len(trace)-1,len(stable)-1


def trap_data(k,r=1,capacity=None,split=False):
    if capacity is None:
        capacity = 2*k
    g = [(0,1,2*k)]
    prices = [0]
    j=2
    for i in range(1,k+1):
        for typ in range(2):
            w=j
            j+=1
            order = [1]+list(range(j,j+2*i-1))+[w]
            j+=2*i-1
            g.extend((u,v,1) for u,v in zip(order,order[1:]))
            prices.extend([1]*(2*i))
            if not typ:
                g.append((1,w,capacity))
                prices.append(2*i+r)
            g.append((w,-1,1 if typ==0 else 2*k))
            prices.append(1)
    if split=='lanes':
        rows,weights = [],[]
        for (u,v,c),z in zip(g,prices):
            if c==1 or u==0:
                rows.append((u,v,c))
                weights.append(z)
            else:
                for _ in range(c):
                    rows.extend([(u,j,1),(j,v,1)])
                    weights.extend([z-1,1])
                    j+=1
        g,prices = rows,weights
    elif split:
        prices = [z for z,(_,_,w) in zip(prices,g) for _ in range(w)]
        g = [(u,v,1) for u,v,w in g for _ in range(w)]
    n=j+1
    g = [(u,v if v>=0 else j,a) for u,v,a in g]
    q=len(g)+1
    L=1<<(q-1).bit_length()
    R=L<<256
    R *= k+1
    c=[max(1,L*w) for w in prices]
    c[0]=R
    g.append((j,0,sum(w for _,_,w in g)))
    B=(2*q-1)*R
    c.append(-B)
    y=[B]+[0]*(n-1)
    return n,g,c,L,y


def traps(k,r=1,capacity=None,split=False):
    n,g,c,L,y = trap_data(k,r,capacity,split)
    x,log=repair(n,g,c,L,y,1,small,batch=True,sweep=True)
    assert x[-1]==2*k
    final,stable = repair(n,g,c,L,y,1,small,batch=True,hard=True)
    assert final[-1]==2*k
    clock,alt = repair(n,g,c,L,y,1,small,batch=True,hard='clock')
    new,multi = repair(n,g,c,L,y,1,small,batch=True,hard='scales')
    assert clock[-1]==new[-1]==2*k
    pooled,active = repair(n,g,c,L,y,1,small,batch=True,hard='pooled')
    assert pooled[-1]==2*k
    series,waves = repair(n,g,c,L,y,1,small,batch=True,hard='series')
    assert series[-1]==2*k
    return len(g),len(log)-1,len(stable)-1,len(alt)-1,len(multi)-1,len(active)-1,len(waves)-1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    kernels()
    trials()
    print('common q, jumps, gap, batch, tree', [common(k,None) for k in (2,8,16,32,64)])
    rng = Random(292)
    print('heavy q, jumps, gap, batch, tree', [common(k,None,True) for k in (2,8,16,32,64)])
    print('random common q, jumps, batch, tree', [tuple(v for i,v in enumerate(common(k,rng)) if i!=2) for k in (2,8,16,32,64)])
    print('merged q, tree, sweep, hard', [merged(k) for k in (2,4,8,16,32)])
    print('offset q, tree, sweep, hard', [merged(k,1) for k in (2,4,8,16,32)])
    print('shortcut q, sweep, hard, clock, scales, pooled, series', [traps(k) for k in (2,4,8,16,32)])
    print('half q, sweep, hard, clock, scales, pooled, series', [traps(k,capacity=k) for k in (2,4,8,16,32)])
    print('split q, sweep, hard, clock, scales, pooled, series', [traps(k,split=True) for k in (2,4,8,16)])
    print('lanes q, sweep, hard, clock, scales, pooled, series', [traps(k,split='lanes') for k in (2,4,8,16)])
