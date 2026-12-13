"""Series and parallel elimination, reconstruction, and widened guards."""
from random import Random
from collections import Counter
from multi_price import bounded,certify,prepare,series_radius
from price_series import combine,parts,runs,add_run,height,elimination,series_block
from price_repair import repair
from recursive_price import run
from test_price_repair import small
from test_price_guards import build


def verify(t):
    if t:
        l,p,w,r = parts(t)
        assert abs(height(l)-height(r))<=1 and w>0
        assert t.height==1+max(height(l),height(r))
        verify(l)
        verify(r)


def curves(rng,stats):
    for _ in range(350):
        a = b = None
        A,B = [],[]
        for i in range(rng.randrange(120)):
            p,w = rng.randrange(50),rng.randint(1,10)
            if rng.randrange(2):
                a = add_run(a,p,w)
                A += [p]*w
            else:
                b = add_run(b,p,w)
                B += [p]*w
        for s in (True,False):
            c = combine(a,b,s)
            verify(c)
            ref = [x+y for x,y in zip(sorted(A),sorted(B))] if s else sorted(A+B)
            assert [p for p,w in runs(c) for i in range(w)]==ref
            stats['curves'] += 1


def networks(rng,stats):
    for iteration in range(1500):
        n = rng.randint(1,26)
        S,T = n,n+1
        pairs = [(S,T)]
        for i in range(n):
            a,b = rng.choice(pairs)
            pairs.extend(((a,i),(i,b)))
        g = []
        for a,b in pairs:
            for _ in range(rng.randint(0,3)):
                u,v = (a,b) if a==S or b==T or rng.randrange(2) else (b,a)
                g.append((u,v,1+rng.getrandbits(120 if iteration%2 else 3),rng.randrange(5)))
        order = elimination(S,T,g)
        assert order is not None
        R = rng.randint(1,14)
        y,f = series_block(S,T,g,R,order)
        certify(n,g,R,[y.get(i,0) for i in range(n+2)],f)
        stats['networks'] += 1

    for n in range(2,9):
        for iteration in range(40):
            g = [(n,u,rng.randint(1,5),0) for u in range(n) if u==0 or not rng.randrange(4)]
            g += [(u,n+1,rng.randint(1,5),0) for u in range(n) if u==n-1 or not rng.randrange(4)]
            g += [(*rng.sample(range(n),2),rng.randint(1,5),2*rng.randint(1,12))
                  for _ in range(2*n)]
            prep = prepare(n,g,25,1)
            R = series_radius(n,g,prep,1,25)
            assert bounded(n,g,R,1,prep,True) is not None
            stats['larger'] += int(R>prep[-1])
            a = [(u,v,c) for u,v,c,w in g if u<n and v<n]
            opt = min(sum(w for u,v,w in a if i>>u&1 and not i>>v&1)
                      for i in range(1,1<<(n-1),2))
            result = run(n,a,rng,12,2,multi=1,sp=True)
            assert result is not None and result[0]==opt
            stats['cuts'] += 1


def trial(k,width,seed):
    n,g,c,guards,hub,remote,Z,h = build(k,seed,width)
    stop = (k-2)*h
    y = [-c[-1]]+[0]*(n-1)
    trace = []
    spacing = 5
    def audit(p,x,b):
        H = p[hub]
        if trace and trace[-1]<stop:
            assert H-trace[-1]<=spacing*h
        trace.append(H)
        if H<stop:
            assert p[0]==p[remote]==p[-1]==0
            assert b[hub]>0 and b[-1]<0 and x[-1]==Z
            for threshold,first,last in guards:
                if H<threshold:
                    assert not any(p[first:last+1])

    x,log = repair(n,g,c,1,y,1,small,batch=True,hard='series',multi=width-1,
                   audit=audit,limit=(k-2+4)//5)
    assert len(log)>=(k-2+4)//5 and (x is None or x[-1]==(width+1)*k)
    improved = []
    def record(p,x,b):
        improved.append(p[hub])
    x,log = repair(n,g,c,1,y,1,small,batch=True,hard='series',multi=width-1,
                   sp=True,audit=record)
    assert x[-1]==(width+1)*k and improved[1]>=k*h
    old = max((b-a+h-1)//h for a,b in zip(trace,trace[1:]))
    jumps = len(log)-1
    n,g,c,guards,hub,remote,Z,h = build(k,seed,width,cross=True)
    y = [-c[-1]]+[0]*(n-1)
    trace = []
    spacing = 6
    x,log = repair(n,g,c,1,y,1,small,batch=True,hard='series',multi=width-1,
                   sp=True,audit=audit,limit=(k-2+5)//6)
    assert len(log)>=(k-2+5)//6 and (x is None or x[-1]==(width+1)*k)
    crossed = max((b-a+h-1)//h for a,b in zip(trace,trace[1:]))
    return k,width,old,improved[1]//h,jumps,crossed


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(305)
    stats = Counter()
    curves(rng,stats)
    networks(rng,stats)
    assert stats['larger']>0
    print('price series',sorted(stats.items()))
    print('windows, width, old advance, new first, new jumps, crossed advance',
          [trial(k,width,303) for k,width in ((4,2),(8,4),(16,3))])
